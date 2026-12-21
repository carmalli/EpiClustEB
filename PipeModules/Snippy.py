"""
PipeModules/MapCalling.py

Modulo del pipeline que:
  1) Lee la tabla de muestras (--st_tab): columnas obligatorias Sample, ST, Dir
  2) Cruza cada muestra con las referencias disponibles en refs_dir
  3) Crea una carpeta ST{N}_epi por cada ST con referencia disponible. El ST puede tener
     el formato que da el kleborate cuando no encuentra uno de los alelos (ST307-1LV)
  4) Copia (o enlaza) los fastq de cada muestra y la referencia dentro
     de la carpeta del ST correspondiente
  5) Lanza Snippy por muestra (produce PREFIX.vcf filtrado y PREFIX.raw.vcf)
  6) Lanza Qualimap bamqc + bedtools genomecov por muestra para calculo de cobertura global y por contig.

Salida por muestra en ST{N}_epi/PREFIX/:
  PREFIX.vcf                 <- SNPs filtrados (minfrac >= 0.9, default Snippy)
  PREFIX.raw.vcf             <- todas las variantes antes del filtro (Snippy raw)
  PREFIX.bam                 <- BAM del mapeo
  PREFIX_qualimap/           <- report HTML de qualimap bamqc
  PREFIX.coverage            <- histograma completo bedtools genomecov
  PREFIX.meancov.tsv         <- resumen global del genoma (media, mediana, %10X, %30X)
  PREFIX.contig_coverage.tsv <- desglose de cobertura por contig (longitud, media, mediana, %10X, %30X)
"""

import os
import sys
import glob
import shutil
import pandas as pd
from subprocess import run
from concurrent.futures import ProcessPoolExecutor, as_completed

# ---------------------------------------------------------------------------
# Localizacion de referencias
# ---------------------------------------------------------------------------

def GetSTRefs(refs_dir):
    '''Recorre refs_dir y devuelve un diccionario {ST: [lista de fastas]}.
    Patron esperado: ST<N>_ref*_assembly_fixstart.fasta
    '''
    st_refs = {}
    fastas = glob.glob(os.path.join(refs_dir, "ST*_*assembly_fixstart.fasta"))
    for fasta in sorted(fastas):
        basename = os.path.basename(fasta)
        try:
            st = basename.split("_")[0].replace("ST", "").strip()
            if "-" in st:
                st = st.split("-")[0]
            int(st)
        except ValueError:
            sys.stderr.write(
                "WARNING: no se pudo extraer ST de '{}', ignorando\n".format(basename))
            continue
        st_refs.setdefault(st, []).append(fasta)
    return st_refs


def ChooseRef(st, st_refs, refmap):
    '''Elige la referencia para un ST dado.'''
    candidates = st_refs[st]
    if len(candidates) == 1:
        return candidates[0]

    if refmap and st in refmap:
        forced = os.path.join(os.path.dirname(candidates[0]), refmap[st])
        if forced in candidates:
            return forced
        sys.stderr.write(
            "WARNING: refmap indica '{}' para ST{} pero no se encontro; "
            "usando '{}' por defecto\n".format(
                refmap[st], st, os.path.basename(candidates[0])))

    sys.stderr.write(
        "WARNING: ST{} tiene {} referencias ({}); usando '{}'. "
        "Usa --refmap para forzar otra.\n".format(
            st, len(candidates),
            ", ".join(os.path.basename(c) for c in candidates),
            os.path.basename(candidates[0])))
    return candidates[0]


# ---------------------------------------------------------------------------
# Lectura de la tabla de muestras
# ---------------------------------------------------------------------------

def ReadSTTable(st_tab_path):
    '''Lee la tabla de muestras (TSV, CSV, etc.). Columnas obligatorias: Sample, ST, Dir.'''
    try:
        df = pd.read_csv(st_tab_path, sep=None, engine="python", comment="#", dtype=str)
    except Exception as e:
        sys.exit("ERROR: no se pudo leer la tabla '{}': {}\n".format(st_tab_path, e))

    df.columns = [c.strip().upper() for c in df.columns]

    for col in ("SAMPLE", "ST", "DIR"):
        if col not in df.columns:
            sys.exit(
                "ERROR: la tabla '{}' no tiene la columna '{}'. "
                "Columnas encontradas: {}\n".format(st_tab_path, col, list(df.columns)))

    df["SAMPLE"] = (df["SAMPLE"]
                    .str.strip()
                    .str.replace(r"\.assembly\.fasta$", "", regex=True)
                    .str.replace(r"\.fasta$", "", regex=True)
                    .str.replace(r"\.fastq\.gz$", "", regex=True))
                    
    df["ST"] = df["ST"].str.strip().str.extract(r'(\d+)', expand=False).fillna("")
    df["DIR"] = df["DIR"].str.strip()

    missing_dirs = df[~df["DIR"].apply(os.path.isdir)]
    if not missing_dirs.empty:
        sys.stderr.write("WARNING: los siguientes directorios no existen y se omitiran:\n")
        for _, row in missing_dirs.iterrows():
            sys.stderr.write("  {} -> {}\n".format(row["SAMPLE"], row["DIR"]))
        df = df[df["DIR"].apply(os.path.isdir)].copy()

    unknown = df["ST"].str.upper().isin(["ND", "NA", "-", "", "NONE", "NAN", "?"])
    if unknown.any():
        sys.stderr.write(
            "INFO: {} muestra(s) con ST no determinado, se omiten:\n  {}\n".format(
                unknown.sum(), ", ".join(df.loc[unknown, "SAMPLE"].tolist())))
        df = df[~unknown].copy()

    return df.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Localizacion de fastq limpios
# ---------------------------------------------------------------------------

def FindCleanFastq(sampledir, prefix):
    '''Busca los fastq limpios dentro de sampledir.'''
    r1 = glob.glob(os.path.join(sampledir, "{}.P1.clean.fastq.gz".format(prefix)))
    r2 = glob.glob(os.path.join(sampledir, "{}.P2.clean.fastq.gz".format(prefix)))
    amrfinder = glob.glob(os.path.join(sampledir, "{}_resistance_profile.tsv".format(prefix)))
    plasmids = glob.glob(os.path.join(sampledir, "{}.plasmids_report.tsv".format(prefix)))
    
    if r1 and r2:
        amr_res = [amrfinder[0]] if amrfinder else []
        plas_res = [plasmids[0]] if plasmids else []
        return [r1[0], r2[0]] + amr_res + plas_res

    se = glob.glob(os.path.join(sampledir, "{}.clean.fastq.gz".format(prefix)))
    if se:
        amr_res = [amrfinder[0]] if amrfinder else []
        plas_res = [plasmids[0]] if plasmids else []
        return [se[0]] + amr_res + plas_res

    return None


# ---------------------------------------------------------------------------
# Organizacion de directorios por ST
# ---------------------------------------------------------------------------

def STFolderName(st):
    return "ST{}_epi".format(st)


def OrganizeDir(args, st_refs, df_st):
    '''Crea las carpetas ST{N}_epi y organiza los enlaces o copias de archivos.'''
    refmap = {}
    if hasattr(args, "refmap") and args.refmap:
        for line in open(args.refmap):
            line = line.strip()
            if line and not line.startswith("#"):
                parts = line.split("\t")
                if len(parts) == 2:
                    refmap[parts[0]] = parts[1]

    os.makedirs(args.outdir, exist_ok=True)

    groups           = {}
    skipped_no_ref   = []
    skipped_no_fastq = []

    for _, row in df_st.iterrows():
        prefix    = row["SAMPLE"]
        st        = row["ST"]
        sampledir = row["DIR"]

        if st not in st_refs:
            skipped_no_ref.append(prefix)
            continue

        fastqs = FindCleanFastq(sampledir, prefix)
        if fastqs is None:
            sys.stderr.write(
                "WARNING: no se encontraron fastq limpios para '{}' en '{}'\n".format(
                    prefix, sampledir))
            skipped_no_fastq.append(prefix)
            continue

        st_dir = os.path.join(args.outdir, STFolderName(st))
        os.makedirs(st_dir, exist_ok=True)

        sample_subdir = os.path.join(st_dir, prefix)
        os.makedirs(sample_subdir, exist_ok=True)

        for fq in fastqs:
            dest = os.path.join(sample_subdir, os.path.basename(fq))
            if not os.path.exists(dest):
                if getattr(args, "copy_files", False):
                    shutil.copy2(fq, dest)
                else:
                    os.symlink(os.path.abspath(fq), dest)
        
        only_fastqs = [f for f in fastqs if f.endswith(".gz")]
        
        groups.setdefault(st, {
            "reference": None,
            "st_dir":    st_dir,
            "samples":   []
        })
        groups[st]["samples"].append((prefix, sample_subdir, only_fastqs))

        if groups[st]["reference"] is None:
            ref_fasta = ChooseRef(st, st_refs, refmap)
            ref_dest  = os.path.join(st_dir, os.path.basename(ref_fasta))
            if not os.path.isfile(ref_dest):
                shutil.copy2(ref_fasta, ref_dest)
            groups[st]["reference"] = ref_dest

            with open(os.path.join(st_dir, "reference_info.tsv"), "w") as fh:
                fh.write("ST\t{}\n".format(st))
                fh.write("reference_fasta\t{}\n".format(os.path.abspath(ref_dest)))

    if skipped_no_ref:
        sys.stderr.write(
            "INFO: {} muestra(s) sin referencia disponible para su ST:\n  {}\n".format(
                len(skipped_no_ref), ", ".join(skipped_no_ref)))
    if skipped_no_fastq:
        sys.stderr.write(
            "INFO: {} muestra(s) sin fastq limpios encontrados:\n  {}\n".format(
                len(skipped_no_fastq), ", ".join(skipped_no_fastq)))

    return groups


# ---------------------------------------------------------------------------
# Snippy y Controladores de Ejecución
# ---------------------------------------------------------------------------

def BuildSnippyCMD(args, prefix, fastqs, reference, outdir, force_it=False):
    from PipeModules.Repository import Programs
    programs = Programs()
    snippy   = programs["snippy"]

    CMD = [snippy,
           "--outdir",  outdir,
           "--ref",     reference,
           "--prefix",  prefix,
           "--cpus",    str(args.threads),
           "--mincov",  str(args.mincov),
           "--minfrac", str(args.minfrac)]

    if len(fastqs) == 2:
        CMD += ["--R1", fastqs[0], "--R2", fastqs[1]]
    else:
        CMD += ["--se", fastqs[0]]

    if getattr(args, "force", False) or force_it:
        CMD.append("--force")

    return CMD


def SnippyOutputComplete(prefix, sample_outdir):
    required = [
        "{}.vcf".format(prefix),
        "{}.raw.vcf".format(prefix),
        "{}.bam".format(prefix),
        "{}.aligned.fa".format(prefix),
    ]
    return all(
        os.path.isfile(os.path.join(sample_outdir, f)) for f in required
    )


def RunSnippy(args, prefix, fastqs, reference, sample_outdir):
    from PipeModules.History import UpdateHistory

    os.makedirs(sample_outdir, exist_ok=True)
    is_complete = SnippyOutputComplete(prefix, sample_outdir)
    
    if not getattr(args, "force", False) and is_complete:
        sys.stdout.write(
            "  SKIP  {} (output completo, usa --force para relanzar)\n".format(prefix))
        return 0
        
    has_files = len(os.listdir(sample_outdir)) > 0
    force_it = True if (has_files and not is_complete) else False

    if force_it and args.verbose:
        sys.stdout.write("  [Aviso] Detectado output previo incompleto para {}. Re-escribiendo...\n".format(prefix))

    CMD = BuildSnippyCMD(args, prefix, fastqs, reference, sample_outdir, force_it=force_it)

    if args.verbose:
        sys.stdout.write("\n[Snippy] {}\n".format(" ".join(CMD)))

    logfile = os.path.join(sample_outdir, "{}.snippy.log".format(prefix))
    with open(logfile, "w") as fh:
        result = run(CMD, stdout=fh, stderr=fh)

    if result.returncode != 0:
        sys.stderr.write("ERROR: Snippy fallo para {} (ver {})\n".format(prefix, logfile))

    UpdateHistory(CMD, "snippy", prefix)
    return result.returncode


# ---------------------------------------------------------------------------
# Qualimap bamqc + bedtools genomecov
# ---------------------------------------------------------------------------

def BuildQualimapCMD(args, prefix, sample_outdir):
    from PipeModules.Repository import Programs
    programs  = Programs()
    qualimap  = programs["qualimap"]
    bedtools  = programs["bedtools"]

    bam         = os.path.join(sample_outdir, "{}.bam".format(prefix))
    qc_outdir   = os.path.join(sample_outdir, "{}_qualimap".format(prefix))
    bed_cov_out = os.path.join(sample_outdir, "{}.coverage".format(prefix))

    CMD_qualimap = [qualimap, "bamqc",
                    "-bam",    bam,
                    "-outdir", qc_outdir,
                    "-nt",     str(args.threads),
                    "--java-mem-size={}".format(getattr(args, "java_mem", "4G")),
                    "-outformat", "HTML"]

    # Genera el histograma de cobertura completo (incluye entrada global "genome")
    CMD_bedtools = [bedtools, "genomecov", "-ibam", bam]
    return CMD_qualimap, qc_outdir, CMD_bedtools, bed_cov_out


def RunQualimap(args, prefix, sample_outdir):
    from PipeModules.History import UpdateHistory

    bam = os.path.join(sample_outdir, "{}.bam".format(prefix))
    if not os.path.isfile(bam):
        sys.stderr.write("WARNING: no se encontro {}, se omite QC\n".format(bam))
        return 1

    CMD_q, qc_outdir, CMD_bed, bed_cov_out = BuildQualimapCMD(args, prefix, sample_outdir)

    # 1. Ejecutar Qualimap
    if args.verbose:
        sys.stdout.write("\n[Qualimap] {}\n".format(" ".join(CMD_q)))

    logfile_q = os.path.join(sample_outdir, "{}.qualimap.log".format(prefix))
    with open(logfile_q, "w") as fh:
        result_q = run(CMD_q, stdout=fh, stderr=fh)

    if result_q.returncode != 0:
        sys.stderr.write("ERROR: Qualimap fallo para {} (ver {})\n".format(prefix, logfile_q))
        return result_q.returncode

    UpdateHistory(CMD_q, "qualimap", prefix)

    # 2. Ejecutar bedtools genomecov
    if args.verbose:
        sys.stdout.write("\n[bedtools genomecov] {} > {}\n".format(" ".join(CMD_bed), bed_cov_out))

    logfile_bed = os.path.join(sample_outdir, "{}.bedtools.log".format(prefix))
    with open(bed_cov_out, "w") as out_fh, open(logfile_bed, "w") as err_fh:
        result_bed = run(CMD_bed, stdout=out_fh, stderr=err_fh)

    if result_bed.returncode != 0:
        sys.stderr.write("WARNING: bedtools genomecov fallo para {} (ver {})\n".format(prefix, logfile_bed))
    else:
        UpdateHistory(CMD_bed, "bedtools", prefix)
        # Calcula estadísticas globales y por contig usando bedtools genomecov
        if os.path.isfile(bed_cov_out):
            CalculateGenomeAndContigCoverage(prefix, bed_cov_out, sample_outdir)

    return 0


def CalculateGenomeAndContigCoverage(prefix, coverage_file, sample_outdir):
    '''Procesa el archivo .coverage generado por bedtools genomecov para generar:
       1) PREFIX.meancov.tsv -> Resumen estadistico global del genoma completo
       2) PREFIX.contig_coverage.tsv -> Cobertura detallada por contig
    '''
    cov_dict = {}
    with open(coverage_file) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) != 5:
                continue
            contig = parts[0]
            try:
                depth  = int(parts[1])
                nbases = int(parts[2])
                size   = int(parts[3])
            except ValueError:
                continue

            if contig not in cov_dict:
                cov_dict[contig] = {"size": size, "hist": []}
            cov_dict[contig]["hist"].append((depth, nbases))

    if not cov_dict:
        sys.stderr.write("WARNING: fichero de cobertura vacio o invalido: {}\n".format(coverage_file))
        return

    # Helper interno para procesar un histograma de frecuencias
    def ProcessHistogram(hist, size):
        if size == 0:
            return 0.0, 0, 0.0, 0.0
        
        hist_sorted = sorted(hist, key=lambda x: x[0])
        mean_depth = sum(d * n for d, n in hist_sorted) / size
        
        # Mediana acumulativa
        cumulative = 0
        median_depth = 0
        for depth, nbases in hist_sorted:
            cumulative += nbases
            if cumulative >= size / 2:
                median_depth = depth
                break
                
        bases_10x = sum(n for d, n in hist_sorted if d >= 10)
        bases_30x = sum(n for d, n in hist_sorted if d >= 30)
        
        cov10x = (bases_10x / size) * 100
        cov30x = (bases_30x / size) * 100
        
        return mean_depth, median_depth, cov10x, cov30x

    # --- 1. Resumen Global (PREFIX.meancov.tsv) ---
    meancov_file = os.path.join(sample_outdir, "{}.meancov.tsv".format(prefix))
    with open(meancov_file, "w") as fh:
        fh.write("sample\tgenome_size\tmean_depth\tmedian_depth\tCoverage_10X\tCoverage_30X\n")
        if "genome" in cov_dict:
            g_size = cov_dict["genome"]["size"]
            g_mean, g_median, g_cov10, g_cov30 = ProcessHistogram(cov_dict["genome"]["hist"], g_size)
            fh.write("{}\t{}\t{:.2f}\t{}\t{:.2f}\t{:.2f}\n".format(
                prefix, g_size, g_mean, g_median, g_cov10, g_cov30))

    # --- 2. Cobertura por Contig (PREFIX.contig_coverage.tsv) ---
    contig_cov_file = os.path.join(sample_outdir, "{}.contig_coverage.tsv".format(prefix))
    with open(contig_cov_file, "w") as fh:
        fh.write("contig\tlength\tmean_coverage\tmedian_coverage\tCoverage_10X\tCoverage_30X\n")
        for contig, data in cov_dict.items():
            if contig == "genome":
                continue
            c_size = data["size"]
            c_mean, c_median, c_cov10, c_cov30 = ProcessHistogram(data["hist"], c_size)
            fh.write("{}\t{}\t{:.2f}\t{}\t{:.2f}\t{:.2f}\n".format(
                contig, c_size, c_mean, c_median, c_cov10, c_cov30))


# ---------------------------------------------------------------------------
# Paralelización y Punto de Entrada Principal (Entry Point)
# ---------------------------------------------------------------------------

def ProcessSingleSample(args, prefix, st, fastqs, reference, sample_subdir):
    """Función de soporte aislada para procesar una sola muestra."""
    stat_snippy = RunSnippy(args, prefix, fastqs, reference, sample_subdir)
    if stat_snippy != 0:
        return (prefix, st, "FAIL_SNIPPY")

    stat_qc = RunQualimap(args, prefix, sample_subdir)
    status = "OK" if stat_qc == 0 else "OK_NO_qualimap_report"
    return (prefix, st, status)


def MapCalling(args):
    '''Funcion principal del subcomando "map_calling".'''
    
    # Control de seguridad CPU
    cpus_totales = os.cpu_count() or 1
    jobs = int(args.jobs)
    threads = int(args.threads)
    total_hilos_solicitados = jobs * threads

    if total_hilos_solicitados > cpus_totales:
        sys.stderr.write(
            "\n[CRITICAL ERROR] ¡EpiClustEB detenido por seguridad!\n"
            "Has solicitado un total de {} hilos de CPU ({} jobs x {} threads),\n"
            "pero este servidor solo dispone de {} CPUs físicas libres.\n"
            "Saturar la máquina causaría un colapso. Por favor, reajusta tus parámetros.\n\n"
            "Sugerencia óptima: --jobs {} --threads {}\n\n".format(
                total_hilos_solicitados, jobs, threads, cpus_totales,
                max(1, cpus_totales // 4), 4
            )
        )
        sys.exit(1)
    
    refs_dir = getattr(args, "refs_dir", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "references"))

    st_refs = GetSTRefs(refs_dir)
    if not st_refs:
        sys.exit("ERROR: no se encontraron referencias en '{}'\n".format(refs_dir))

    sys.stdout.write("Referencias disponibles: ST {}\n".format(
        ", ".join(sorted(st_refs.keys(), key=lambda x: int(x)))))

    df_st = ReadSTTable(args.st_tab)
    sys.stdout.write(
        "Muestras en la tabla: {} | STs unicos: {}\n".format(
            len(df_st), df_st["ST"].nunique()))

    groups = OrganizeDir(args, st_refs, df_st)
    if not groups:
        sys.exit("No hay ninguna muestra con ST y referencia disponibles. EpiClustEB detenido.\n")

    tasks = []
    for st, info in groups.items():
        reference = info["reference"]
        for prefix, sample_subdir, fastqs in info["samples"]:
            tasks.append((prefix, st, fastqs, reference, sample_subdir))

    sys.stdout.write("\nLanzando análisis en paralelo...\n")
    sys.stdout.write("Procesando hasta {} muestras simultáneamente.\n".format(jobs))
    sys.stdout.write("Hilos de CPU asignados por muestra: {}\n".format(threads))
    sys.stdout.write("Uso de CPU controlado: {}/{} hilos totales ocupados.\n\n".format(total_hilos_solicitados, cpus_totales))

    summary_dict = {}
    
    with ProcessPoolExecutor(max_workers=jobs) as executor:
        future_to_sample = {
            executor.submit(ProcessSingleSample, args, prefix, st, fastqs, reference, sample_subdir): prefix
            for prefix, st, fastqs, reference, sample_subdir in tasks
        }
        
        for future in as_completed(future_to_sample):
            prefix = future_to_sample[future]
            try:
                prefix, st, status = future.result()
                summary_dict[prefix] = (prefix, st, status)
                sys.stdout.write("  [DONE] Muestra {} finalizada con estado: {}\n".format(prefix, status))
            except Exception as exc:
                sys.stderr.write("  [CRITICAL] Muestra {} generó una excepción: {}\n".format(prefix, exc))
                orig_st = next((t[1] for t in tasks if t[0] == prefix), "Unknown")
                summary_dict[prefix] = (prefix, orig_st, "FAIL_EXCEPTION")

    summary = [summary_dict[t[0]] for t in tasks if t[0] in summary_dict]

    sys.stdout.write("\n=== Resumen ===\n")
    sys.stdout.write("{:<20} {:<12} {}\n".format("SAMPLE", "ST", "STATUS"))
    for prefix, st, status in summary:
        sys.stdout.write("{:<20} {:<12} {}\n".format(prefix, STFolderName(st), status))

    failed = [s for s in summary if "FAIL" in s[2]]
    if failed:
        sys.exit("\nEpiClustEB finalizado con {} muestra(s) fallida(s).\n".format(len(failed)))

    return 0
