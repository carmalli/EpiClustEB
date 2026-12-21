"""
PipeModules/SnpCoreAln_Updated.py

Actualización 21/10/26
Modulo del pipeline para alineamiento unificado de SNPs y filtrado con Gubbins.
Soporta entradas individuales o multiples directorios (-i d1 d2).
"""

import os
import sys
import glob
import pandas as pd
from subprocess import run
import re

def GetResultsDirs(args, st_dir, st):
    '''Devuelve (base_results_dir, pass_dir) para un ST.

    - 1 carpeta STxx_epi de entrada:
        base = <STxx_epi>            (o <outdir>/<STxx_epi> si hay --outdir)
        pass = zEPI_analysis_passFilters
    - Varias carpetas (varios datasets) del mismo ST:
        base = pass = <outdir>/ST{st}_EPI_analysis_passFilters
    '''
    indir_list = st_dir if isinstance(st_dir, list) else [st_dir]
    outdir = getattr(args, "outdir", None)

    if len(indir_list) > 1:
        if not outdir:
            raise ValueError("ST{}: se combinan {} datasets, es obligatorio indicar --outdir".format(
                st, len(indir_list)))
        pass_dir = os.path.join(os.path.abspath(outdir),
                                "ST{}_EPI_analysis_passFilters".format(st))
        return pass_dir, pass_dir

    single = os.path.normpath(indir_list[0])
    if outdir:
        base = os.path.join(os.path.abspath(outdir), os.path.basename(single))
    else:
        base = single
    return base, os.path.join(base, "zEPI_analysis_passFilters")

# ---------------------------------------------------------------------------
# Funciones Auxiliares / Reportes
# ---------------------------------------------------------------------------

def ReportCoreStats(core_txt, st):
    '''Lee el fichero .txt generado por snippy-core y muestra un resumen
    de alineamiento y SNPs en la consola.
    '''
    if not os.path.isfile(core_txt):
        return
    try:
        sys.stdout.write("  [Core Stats ST{}]\n".format(st))
        with open(core_txt, 'r') as fh:
            for line in fh:
                sys.stdout.write("    {}".format(line))
    except Exception as e:
        sys.stderr.write("WARNING: No se pudo leer {}: {}\n".format(core_txt, e))


# ---------------------------------------------------------------------------
# Localizacion de referencias
# ---------------------------------------------------------------------------

def ReadReferenceInfo(st_dir):
    '''Lee reference_info.tsv en st_dir (o en el primer directorio de una lista)
    y devuelve un dict con las claves disponibles.
    '''
    indir_list = st_dir if isinstance(st_dir, list) else [st_dir]
    
    for d in indir_list:
        info_file = os.path.join(d, "reference_info.tsv")
        if os.path.isfile(info_file):
            info = {}
            with open(info_file) as fh:
                for line in fh:
                    parts = line.strip().split("\t")
                    if len(parts) == 2:
                        info[parts[0]] = parts[1].strip()
            if "ST" in info:
                return info

    sys.stderr.write("WARNING: no se encontro reference_info.tsv valido en los directorios indicados\n")
    return None


def FindReferencePrefix(st_dir, ref_info=None):
    '''Determina SIN AMBIGUEDAD el prefijo (sin extension) de la referencia
    usada en el mapping/calling.
    '''
    if ref_info and "reference_fasta" in ref_info:
        ref_fasta = ref_info["reference_fasta"]
        if os.path.isfile(ref_fasta) and ref_fasta.endswith(".fasta"):
            return os.path.basename(ref_fasta)[:-len(".fasta")]

    indir_list = st_dir if isinstance(st_dir, list) else [st_dir]
    for d in indir_list:
        pattern = os.path.join(d, "ST*_ref*_assembly_fixstart.fasta")
        candidates = sorted(glob.glob(pattern))
        if candidates:
            return os.path.basename(candidates[0])[:-len(".fasta")]
            
    return None


def FindChromRef(ref_prefix, refs_dir):
    chrom_fasta = os.path.join(refs_dir, "{}.Chrom.fasta".format(ref_prefix))
    if not os.path.isfile(chrom_fasta):
        sys.stderr.write("WARNING: no se encontro '{}' en '{}'\n".format(
            os.path.basename(chrom_fasta), refs_dir))
        return None
    return chrom_fasta


def FindChromDustmaskerAcclist(ref_prefix, refs_dir):
    acclist = os.path.join(refs_dir, "{}.Chrom.dustmasker_LowComplxacclist".format(ref_prefix))
    if not os.path.isfile(acclist):
        sys.stderr.write("WARNING: no se encontro '{}' en '{}' (se omite el alineamiento enmascarado)\n".format(
            os.path.basename(acclist), refs_dir))
        return None
    return acclist


# ---------------------------------------------------------------------------
# QC de cobertura cromosomica
# ---------------------------------------------------------------------------

def CheckCoverageQC(sample_subdir, prefix, min_cov10x, min_depth):
    meancov = os.path.join(sample_subdir, "{}.meancov.tsv".format(prefix))
    if not os.path.isfile(meancov):
        return False, "no_meancov_file"

    try:
        df = pd.read_csv(meancov, sep="\t", comment="#", dtype=str)
    except Exception as e:
        return False, "error_reading_meancov:{}".format(e)

    df.columns = [c.strip() for c in df.columns]
    if "contig" in df.columns:
        chr_rows = df[df["contig"].str.contains("_chr", case=False, na=False)]
        if chr_rows.empty:
            return False, "no_Chr_contig_in_meancov"
        row = chr_rows.iloc[0]
    else:
        row = df.iloc[0]
    
    try:
        cov10x     = float(row["Coverage_10X"])
        mean_depth = float(row["mean_depth"])
    except (ValueError, KeyError) as e:
        return False, "error_parsing_meancov:{}".format(e)

    if cov10x < min_cov10x:
        return False, "Coverage_10X={:.1f}%<{:.0f}%".format(cov10x, min_cov10x)
    if mean_depth < min_depth:
        return False, "mean_depth={:.1f}X<{:.0f}X".format(mean_depth, min_depth)

    return True, "Coverage_10X={:.1f}% mean_depth={:.1f}X".format(cov10x, mean_depth)


def ValidateSnippyOutput(prefix, sample_subdir):
    vcf     = os.path.join(sample_subdir, "{}.vcf".format(prefix))
    aligned = os.path.join(sample_subdir, "{}.aligned.fa".format(prefix))

    missing = []
    if not os.path.isfile(vcf):
        missing.append("{}.vcf".format(prefix))
    if not os.path.isfile(aligned):
        missing.append("{}.aligned.fa".format(prefix))

    if missing:
        return False, "missing_snippy_files:{}".format(",".join(missing))
    return True, "snippy_output_ok"


# ---------------------------------------------------------------------------
# QC global y organizacion de muestras
# ---------------------------------------------------------------------------

def RunQCAndOrganize(args, st_dir, st):
    base_results_dir, pass_dir = GetResultsDirs(args, st_dir, st)
    os.makedirs(pass_dir, exist_ok=True)

    passed = []
    failed = []

    indir_list = st_dir if isinstance(st_dir, list) else [st_dir]

    for current_dir in indir_list:
        if not os.path.exists(current_dir):
            sys.stdout.write(f"  [WARNING] Directorio no encontrado: {current_dir}\n")
            continue
        for entry in sorted(os.scandir(current_dir), key=lambda e: e.name):
            if (not entry.is_dir()
                    or entry.name.startswith("zEPI_analysis")
                    or entry.name.endswith("_EPI_analysis_passFilters")):
                continue

            prefix        = entry.name
            sample_subdir = entry.path

            ok_qc, motivo_qc = CheckCoverageQC(sample_subdir, prefix, args.min_cov10x, args.min_depth)
            if not ok_qc:
                failed.append((prefix, motivo_qc))
                sys.stdout.write("  FAIL  {} ({})\n".format(prefix, motivo_qc))
                continue

            ok_files, motivo_files = ValidateSnippyOutput(prefix, sample_subdir)
            if not ok_files:
                failed.append((prefix, motivo_files))
                sys.stdout.write("  FAIL  {} ({})\n".format(prefix, motivo_files))
                continue

            passed.append((prefix, sample_subdir))
            sys.stdout.write("  PASS  {} ({})\n".format(prefix, motivo_qc))

    summary_file = os.path.join(base_results_dir, "QC_summary.tsv")
    with open(summary_file, "w") as fh:
        fh.write("Sample\tST\tQC\tMotivo\n")
        for prefix, _ in passed:
            fh.write("{}\t{}\tPASS\t-\n".format(prefix, st))
        for prefix, motivo in failed:
            fh.write("{}\t{}\tFAIL\t{}\n".format(prefix, st, motivo))

    sys.stdout.write("  -> {} passed, {} failed. QC summary: {}\n".format(
        len(passed), len(failed), summary_file))

    return pass_dir, passed


# ---------------------------------------------------------------------------
# Preparacion de inputs para snippy-core: filtrado al contig cromosomico
# ---------------------------------------------------------------------------

def GetChromContigID(chrom_ref):
    with open(chrom_ref) as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].split()[0].strip()
    raise ValueError("No se encontro ningun header '>' en {}".format(chrom_ref))


def PrepareCoreInputs(pass_dir, chrom_id, passed_samples):
    from PipeModules.Repository import Programs
    samtools = Programs().get("samtools", "samtools")

    core_input_dir = os.path.join(pass_dir, "core_input")
    os.makedirs(core_input_dir, exist_ok=True)

    filtered_dirs = []
    for prefix, sample_subdir in passed_samples:
        out_dir = os.path.join(core_input_dir, prefix)

        if os.path.exists(out_dir):
            # sample_subdir = <dataset>/STxx_epi/<muestra>
            parent_ds = os.path.basename(os.path.dirname(os.path.dirname(sample_subdir)))
            out_dir = os.path.join(core_input_dir, f"{parent_ds}_{prefix}")
            n = 2
            while os.path.exists(out_dir):
                out_dir = os.path.join(core_input_dir, f"{parent_ds}_{prefix}_{n}")
                n += 1

        os.makedirs(out_dir, exist_ok=True)

        src_fa = os.path.join(sample_subdir, "{}.aligned.fa".format(prefix))
        dst_fa = os.path.join(out_dir, "{}.aligned.fa".format(prefix))
        if not os.path.isfile(src_fa + ".fai"):
            run([samtools, "faidx", src_fa])
        with open(dst_fa, "w") as out_fh:
            result = run([samtools, "faidx", src_fa, chrom_id], stdout=out_fh)
        if result.returncode != 0 or os.path.getsize(dst_fa) == 0:
            raise RuntimeError("No se pudo extraer el contig '{}' de {}".format(chrom_id, src_fa))

        src_vcf = os.path.join(sample_subdir, "{}.vcf".format(prefix))
        dst_vcf = os.path.join(out_dir, "{}.vcf".format(prefix))
        with open(src_vcf) as in_fh, open(dst_vcf, "w") as out_fh:
            for line in in_fh:
                if line.startswith("#") or line.split("\t", 1)[0] == chrom_id:
                    out_fh.write(line)

        filtered_dirs.append(out_dir)

    return filtered_dirs


# ---------------------------------------------------------------------------
# Dustmasker acclist -> BED
# ---------------------------------------------------------------------------

def AcclistToBed(acclist_path, bed_path, chrom_id):
    n = 0
    with open(acclist_path) as fh, open(bed_path, "w") as out:
        for line in fh:
            line = line.rstrip("\n")
            if not line.startswith(">"):
                continue
            parts = line[1:].split("\t")
            if len(parts) < 3:
                continue
            try:
                start = int(parts[1])
                end   = int(parts[2])
            except ValueError:
                continue
            out.write("{}\t{}\t{}\n".format(chrom_id, start, end + 1))
            n += 1

    if n == 0:
        raise RuntimeError("No se parseo ninguna region de {} -- revisa el formato".format(acclist_path))
    return n


def GetOrBuildDustmaskerBed(ref_prefix, st, refs_dir, chrom_id, out_dir):
    acclist = FindChromDustmaskerAcclist(ref_prefix, refs_dir)
    if acclist is None:
        return None

    bed_path = os.path.join(out_dir, "ST{}_dustmasker.bed".format(st))
    n = AcclistToBed(acclist, bed_path, chrom_id)
    sys.stdout.write("  dustmasker: {} regiones de baja complejidad -> {}\n".format(n, bed_path))
    return bed_path


# ---------------------------------------------------------------------------
# snippy-core y Gubbins
# ---------------------------------------------------------------------------

def BuildSnippyCoreCMD(chrom_ref, core_prefix, sample_dirs, mask=None):
    from PipeModules.Repository import Programs
    snippy_core = Programs().get("snippy-core", "snippy-core")

    CMD = [snippy_core, "--ref", chrom_ref, "--prefix", core_prefix]
    if mask:
        CMD += ["--mask", mask]
    CMD += sample_dirs
    return CMD


def CleanFastaForGubbins(input_fasta, output_fasta):
    allowed_bases = re.compile(r'[^ACGTNacgtn\-]')
    with open(input_fasta, 'r') as in_fh, open(output_fasta, 'w', newline='\n') as out_fh:
        for line in in_fh:
            clean_line = line.rstrip('\r\n')
            if clean_line.startswith('>'):
                out_fh.write(clean_line + '\n')
            else:
                cleaned_seq = allowed_bases.sub('N', clean_line)
                out_fh.write(cleaned_seq + '\n')


def BuildGubbinsCMD(alignment, out_prefix, threads=1):
    from PipeModules.Repository import Programs
    gubbins = Programs().get("gubbins", "run_gubbins.py")

    return [gubbins, "--prefix", out_prefix, "--threads", str(threads), alignment]


def RunGubbins(args, pass_dir, alignment, st):
    if alignment is None or not os.path.isfile(alignment):
        sys.stderr.write("WARNING: ST{} no tiene ningun alineamiento full.aln disponible; se omite Gubbins\n".format(st))
        return 1, None

    try:
        threads = int(getattr(args, "threads", 1))
    except (TypeError, ValueError):
        threads = 1

    pass_dir_abs  = os.path.abspath(pass_dir)
    alignment_abs = os.path.abspath(alignment)

    cleaned_aln = alignment_abs.replace(".full.aln", ".full_adapted.aln")
    CleanFastaForGubbins(alignment_abs, cleaned_aln)

    gubbins_prefix = os.path.join(pass_dir_abs, "ST{}_gubbins_SNPfilt".format(st))
    CMD = BuildGubbinsCMD(cleaned_aln, gubbins_prefix, threads=threads)

    if getattr(args, "verbose", False):
        sys.stdout.write("\n[gubbins] {}\n".format(" ".join(CMD)))

    logfile = "{}.log".format(gubbins_prefix)
    with open(logfile, "w") as fh:
        result = run(CMD, stdout=fh, stderr=fh, cwd=pass_dir_abs)

    if result.returncode != 0:
        sys.stderr.write("ERROR: gubbins fallo para ST{} (ver {})\n".format(st, logfile))
        return result.returncode, None

    filtered_aln = "{}.filtered_polymorphic_sites.fasta".format(gubbins_prefix)
    if not os.path.isfile(filtered_aln):
        alt_filtered = "{}.filtered_snp_alignment.fasta".format(gubbins_prefix)
        if os.path.isfile(alt_filtered):
            filtered_aln = alt_filtered

    if not os.path.isfile(filtered_aln):
        sys.stderr.write("ERROR: gubbins no genero el alineamiento filtrado ({})\n".format(filtered_aln))
        return 1, None

    sys.stdout.write("  gubbins OK -> {}\n".format(filtered_aln))
    return 0, filtered_aln


def _RunOneSnippyCore(args, chrom_ref, core_prefix, sample_dirs, mask, st):
    CMD = BuildSnippyCoreCMD(chrom_ref, core_prefix, sample_dirs, mask)

    if getattr(args, "verbose", False):
        sys.stdout.write("\n[snippy-core] {}\n".format(" ".join(CMD)))

    logfile = "{}.snippy_core.log".format(core_prefix)
    with open(logfile, "w") as fh:
        result = run(CMD, stdout=fh, stderr=fh)

    label = os.path.basename(core_prefix)

    if result.returncode != 0:
        sys.stderr.write("ERROR: snippy-core fallo para {} (ver {})\n".format(label, logfile))
        return result.returncode, None

    core_full_aln = "{}.full.aln".format(core_prefix)
    core_snp_aln_orig = "{}.aln".format(core_prefix)
    core_snp_aln_new  = "{}.snps.aln".format(core_prefix)
    core_txt = "{}.txt".format(core_prefix)

    if os.path.isfile(core_snp_aln_orig):
        os.rename(core_snp_aln_orig, core_snp_aln_new)

    if not os.path.isfile(core_full_aln):
        sys.stderr.write("ERROR: snippy-core no genero {}\n".format(core_full_aln))
        return 1, None

    sys.stdout.write("  snippy-core OK ({}) -> Full: {}, SNPs: {}\n".format(
        label, core_full_aln, core_snp_aln_new))

    if os.path.isfile(core_txt):
        ReportCoreStats(core_txt, st)

    return 0, core_full_aln


def RunSnippyCore(args, pass_dir, passed_samples, chrom_ref, st, ref_prefix):
    min_samples = getattr(args, "min_samples", 4)
    if len(passed_samples) < 2:
        sys.stderr.write("WARNING: ST{} tiene {} muestra(s) que pasan el QC; se necesitan al menos 2\n".format(
            st, len(passed_samples)))
        return 1

    if len(passed_samples) < min_samples:
        sys.stderr.write("WARNING: ST{} tiene {} muestras (< {} min_samples)\n".format(
            st, len(passed_samples), min_samples))

    chrom_id    = GetChromContigID(chrom_ref)
    sample_dirs = PrepareCoreInputs(pass_dir, chrom_id, passed_samples)
    mask_bed    = GetOrBuildDustmaskerBed(ref_prefix, st, args.refs_dir, chrom_id, pass_dir)

    runs = [("SNPcore", None)]
    if mask_bed:
        runs.append(("SNPcore_masked", mask_bed))

    overall_rc = 0
    core_alns  = {}
    for label, mask in runs:
        core_prefix = os.path.join(pass_dir, "ST{}_{}".format(st, label))
        rc, core_aln = _RunOneSnippyCore(args, chrom_ref, core_prefix, sample_dirs, mask, st)
        if rc != 0:
            overall_rc = rc
        else:
            core_alns[label] = core_aln

    gubbins_input = core_alns.get("SNPcore_masked") or core_alns.get("SNPcore")
    rc_gubbins, _ = RunGubbins(args, pass_dir, gubbins_input, st)
    if rc_gubbins != 0:
        overall_rc = overall_rc or rc_gubbins

    return overall_rc


# ---------------------------------------------------------------------------
# Deteccion de STs ya analizados
# ---------------------------------------------------------------------------

def FindFinalGubbinsOutput(pass_dir, st):
    gubbins_prefix = os.path.join(pass_dir, "ST{}_gubbins_SNPfilt".format(st))
    for suffix in (".filtered_polymorphic_sites.fasta", ".filtered_snp_alignment.fasta"):
        candidate = gubbins_prefix + suffix
        if os.path.isfile(candidate) and os.path.getsize(candidate) > 0:
            return candidate
    return None


def AlreadyAnalyzed(args, st_dir, st):
    _, pass_dir = GetResultsDirs(args, st_dir, st)
    return FindFinalGubbinsOutput(pass_dir, st) is not None


# ---------------------------------------------------------------------------
# Trazabilidad
# ---------------------------------------------------------------------------

def WriteRunInfo(args, pass_dir, st, ref_prefix, chrom_ref, passed_samples):
    from datetime import datetime
    info_file = os.path.join(pass_dir, "zrun_info.txt")
    with open(info_file, "w") as fh:
        fh.write("Date: {}\n".format(datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
        fh.write("ST: {}\n".format(st))
        fh.write("Reference_prefix: {}\n".format(ref_prefix))
        fh.write("Chrom_reference: {}\n".format(os.path.abspath(chrom_ref)))
        fh.write("min_cov10x: {}%\n".format(args.min_cov10x))
        fh.write("min_depth: {}X\n".format(args.min_depth))
        fh.write("min_samples_for_gubbins: {}\n".format(getattr(args, "min_samples", 4)))
        fh.write("n_samples_passed: {}\n".format(len(passed_samples)))
        fh.write("Samples_passed:\n")
        for prefix, sample_subdir in passed_samples:
            fh.write("  {} -> {}\n".format(prefix, sample_subdir))


# ---------------------------------------------------------------------------
# Procesado de directorios
# ---------------------------------------------------------------------------

def ProcessOneSTDir(args, st_dir):
    '''Ejecuta todo el flujo para las rutas de ST indicadas.
    '''
    ref_info = ReadReferenceInfo(st_dir)
    if ref_info is None:
        sys.stderr.write("WARNING: no se pudo leer ST, se omite\n")
        return ("ST_Unknown", 0, "NO_REF_INFO")

    st = ref_info["ST"]

    # CORREGIDO: Se pasa args a AlreadyAnalyzed
    if not getattr(args, "force", False) and AlreadyAnalyzed(args, st_dir, st):
        sys.stdout.write("\n=== ST{}_epi: ya tiene un analisis completo; se omite. Usa --force para reanalizar. ===\n".format(st))
        return ("ST{}".format(st), None, "SKIPPED_ALREADY_DONE")

    sys.stdout.write("\n=== ST{}_epi | QC cromosomico (>={}% a 10X, >={} mean depth) ===\n".format(
        st, args.min_cov10x, args.min_depth))

    pass_dir, passed = RunQCAndOrganize(args, st_dir, st)

    if not passed:
        sys.stderr.write("WARNING: ninguna muestra de ST{} pasa el QC\n".format(st))
        return ("ST{}".format(st), 0, "NO_SAMPLES")

    ref_prefix = FindReferencePrefix(st_dir, ref_info)
    if ref_prefix is None:
        sys.stderr.write("WARNING: no se pudo determinar el prefijo de referencia para ST{}\n".format(st))
        return ("ST{}".format(st), len(passed), "NO_REF_PREFIX")

    chrom_ref = FindChromRef(ref_prefix, args.refs_dir)
    if chrom_ref is None:
        sys.stderr.write("WARNING: sin referencia cromosomica para ST{}\n".format(st))
        return ("ST{}".format(st), len(passed), "NO_CHROMREF")

    WriteRunInfo(args, pass_dir, st, ref_prefix, chrom_ref, passed)

    stat = RunSnippyCore(args, pass_dir, passed, chrom_ref, st, ref_prefix)
    
    # CORREGIDO: Retorno explicito de estado
    return ("ST{}".format(st), len(passed), "OK" if stat == 0 else "ERROR")


# FUNCION PRINCIPAL #

def MultifastaAln(args):
    '''Funcion principal del subcomando "snp_alignment" / "SnpCoreAln".

    args.indir puede ser:
      - Una lista de rutas/directorios (pasados con -i dir1 dir2 ...).
      - Rutas a directorios padre con carpetas ST{N}_epi/ o rutas directas a ST{N}_epi/.
    '''
    # 1. Asegurar que indirs_input sea siempre una lista
    raw_indirs = args.indir if isinstance(args.indir, list) else [args.indir]
    
    # Normalizar rutas
    indirs_input = [os.path.normpath(d) for d in raw_indirs]

    # Diccionario para agrupar las rutas por su ST (ej: {'ST147': ['/path1/ST147_epi', '/path2/ST147_epi']})
    st_groups = {}

    def _add(st_name, path):
        lst = st_groups.setdefault(st_name, [])
        if path not in lst:          # evita duplicados si se pasa la misma ruta dos veces
            lst.append(path)

    for indir in indirs_input:
        if not os.path.exists(indir):
            sys.stderr.write("WARNING: El directorio no existe: '{}'\n".format(indir))
            continue

        base_name = os.path.basename(indir)
        if base_name.endswith("_epi"):
            _add(base_name[:-len("_epi")], indir)
        else:
            for e in os.scandir(indir):
                if e.is_dir() and e.name.endswith("_epi"):
                    _add(e.name[:-len("_epi")], e.path)

    if not st_groups:
        sys.exit("ERROR: No se encontraron carpetas ST{{N}}_epi en las rutas indicadas: {}\n".format(indirs_input))

    multi = [k for k, v in st_groups.items() if len(v) > 1]
    if multi and not getattr(args, "outdir", None):
        sys.exit("ERROR: {} tiene varios datasets; indica --outdir para los resultados combinados\n".format(
            ", ".join(sorted(multi))))

    summary_global = []
    for st_name in sorted(st_groups):
        result = ProcessOneSTDir(args, st_groups[st_name])   # siempre una lista
        if result is not None:
            summary_global.append(result)

    # 3. Reporte final en pantalla
    sys.stdout.write("\n=== Resumen global ===\n")
    sys.stdout.write("{:<12} {:<10} {}\n".format("ST", "Passed", "snippy-core"))
    for st_label, n_passed, core_stat in summary_global:
        n_passed_display = n_passed if n_passed is not None else "-"
        sys.stdout.write("{:<12} {:<10} {}\n".format(
            st_label, n_passed_display, core_stat))

    return 0
