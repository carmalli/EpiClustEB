"""
PipeModules/Snpsites.py

Modulo del pipeline que:
  1) Recorre las carpetas de muestras dentro de cada ST{N}_epi/
  2) Lee PREFIX.meancov de cada muestra y evalua los criterios de QC
     sobre el contig cromosomico (identificado por '_Chr' en el nombre):
       - Coverage_10X >= min_cov10x (default 90%)
       - mean_depth   >= min_depth  (default 40X)
  3) Las muestras que pasan se preparan en zEPI_analysis_passFilters/core_input/
     con su PREFIX.aligned.fa y PREFIX.vcf filtrados para contener
     UNICAMENTE el contig cromosomico (snippy-core exige que el set de
     contigs del aligned.fa coincida exactamente con el de --ref, y el
     mapping/calling se hizo con la referencia completa: cromosoma + plasmidos)
  4) Genera un resumen de muestras passed/failed con motivo
  5) Lanza snippy-core DOS veces sobre las muestras que pasan, usando la
     referencia cromosomica (ST{N}_ref*_assembly_fixstart.Chrom.fasta):
       - ST{N}_SNPcore.*        -> alineamiento normal
       - ST{N}_SNPcore_masked.* -> alineamiento enmascarando regiones de baja
                                   complejidad (BED derivado del acclist de
                                   dustmasker cromosomico)
  6) Corre Gubbins sobre el mejor alineamiento disponible (core_masked si
     existe, si no core) para filtrar recombinacion:
       - ST{N}_gubbins_SNPfilt.filtered_polymorphic_sites.fasta -> alineamiento
         final de SNPs core, listo para snp-dists / arbol filogenetico

Uso:
  epiclusteb snp_alignment -i results/mapping/ -r ~/EpiClustEB/references/
                    --min_cov10x 90 --min_depth 60 [-t 8] [-v]

Estructura esperada de entrada:
  results/mapping/
    ST11_epi/
      reference_info.tsv
      19662308/
        19662308.vcf
        19662308.aligned.fa
        19662308.meancov
      19662309/
        ...
    ST307_epi/
      ...

Estructura esperada de referencias (refs_dir):
  ST101_ref_assembly_fixstart.Chrom.fasta
  ST101_ref_assembly_fixstart.Chrom.dustmasker_LowComplxacclist
  ST101_ref_assembly_fixstart.fasta                 (assembly completo, no usado aqui)
  ST101_ref_assembly_fixstart.dustmasker_LowComplxacclist.annot  (sobre assembly completo, no usado aqui)
  ST101_ref_assembly_fixstart.gff3
"""

import os
import sys
import glob
import pandas as pd
from subprocess import run
import re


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

def FindReferencePrefix(st_dir):
    '''El fasta de la referencia usada en el mapping/calling de este ST
    ya esta presente dentro de ST{N}_epi/ (p.ej.
    'ST11_ref1_assembly_fixstart.fasta'). Lo usamos para identificar
    SIN AMBIGUEDAD cual de las posibles referencias del ST (ref1, ref2...)
    corresponde a este lote de muestras, en vez de adivinar con wildcard
    en refs_dir.
    Devuelve el prefijo sin extension (ej. 'ST11_ref1_assembly_fixstart'),
    o None si no se encuentra o hay mas de un candidato (ambiguo).
    '''
    pattern = os.path.join(st_dir, "ST*_ref*_assembly_fixstart.fasta")
    candidates = sorted(glob.glob(pattern))
    if not candidates:
        sys.stderr.write(
            "WARNING: no se encontro ningun *_assembly_fixstart.fasta "
            "dentro de '{}'\n".format(st_dir))
        return None
    if len(candidates) > 1:
        sys.stderr.write(
            "WARNING: '{}' contiene {} ficheros *_assembly_fixstart.fasta "
            "(ambiguo); se omite: {}\n".format(
                st_dir, len(candidates),
                ", ".join(os.path.basename(c) for c in candidates)))
        return None
    return os.path.basename(candidates[0])[:-len(".fasta")]


def FindChromRef(ref_prefix, refs_dir):
    '''Ruta a la referencia cromosomica en refs_dir para el ref_prefix
    exacto (obtenido con FindReferencePrefix). Devuelve la ruta o None
    si el fichero no existe.
    '''
    chrom_fasta = os.path.join(refs_dir, "{}.Chrom.fasta".format(ref_prefix))
    if not os.path.isfile(chrom_fasta):
        sys.stderr.write(
            "WARNING: no se encontro '{}' en '{}'\n".format(
                os.path.basename(chrom_fasta), refs_dir))
        return None
    return chrom_fasta


def FindChromDustmaskerAcclist(ref_prefix, refs_dir):
    '''Ruta al acclist de dustmasker calculado sobre el CROMOSOMA (no el
    .annot, que es sobre el assembly completo con plasmidos) para el
    ref_prefix exacto. Devuelve la ruta o None si no existe (no se
    aborta el pipeline: se omite el alineamiento enmascarado).
    '''
    acclist = os.path.join(
        refs_dir, "{}.Chrom.dustmasker_LowComplxacclist".format(ref_prefix))
    if not os.path.isfile(acclist):
        sys.stderr.write(
            "WARNING: no se encontro '{}' en '{}' (se omite el "
            "alineamiento enmascarado)\n".format(
                os.path.basename(acclist), refs_dir))
        return None
    return acclist


def ReadReferenceInfo(st_dir):
    '''Lee reference_info.tsv en st_dir y devuelve el ST como string.
    Devuelve None si no encuentra el fichero o la clave ST.
    '''
    info_file = os.path.join(st_dir, "reference_info.tsv")
    if not os.path.isfile(info_file):
        sys.stderr.write(
            "WARNING: no se encontro reference_info.tsv en '{}'\n".format(st_dir))
        return None
    with open(info_file) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) == 2 and parts[0] == "ST":
                return parts[1].strip()
    return None


# ---------------------------------------------------------------------------
# QC de cobertura cromosomica
# ---------------------------------------------------------------------------

def CheckCoverageQC(sample_subdir, prefix, min_cov10x, min_depth):
    '''Lee PREFIX.meancov y evalua los criterios de QC sobre el contig
    cromosomico (fila cuyo nombre de contig contiene "_Chr").
    Devuelve (passed: bool, motivo: str).
    '''
    meancov = os.path.join(sample_subdir, "{}.meancov".format(prefix))
    if not os.path.isfile(meancov):
        return False, "no_meancov_file"

    try:
        df = pd.read_csv(meancov, sep="\t", comment="#", dtype=str)
    except Exception as e:
        return False, "error_reading_meancov:{}".format(e)

    df.columns = [c.strip() for c in df.columns]

    chr_rows = df[df["contig"].str.contains("_Chr", na=False)]
    if chr_rows.empty:
        return False, "no_Chr_contig_in_meancov"

    row = chr_rows.iloc[0]
    try:
        cov10x     = float(row["Coverage_10X"])
        mean_depth = float(row["mean_depth"])
    except (ValueError, KeyError) as e:
        return False, "error_parsing_meancov:{}".format(e)

    if cov10x < min_cov10x and mean_depth < min_depth:
        return False, "Coverage_10X={:.1f}%<{:.0f}% AND mean_depth={:.1f}X<{:.0f}X".format(
            cov10x, min_cov10x, mean_depth, min_depth)
    if cov10x < min_cov10x:
        return False, "Coverage_10X={:.1f}%<{:.0f}%".format(cov10x, min_cov10x)
    if mean_depth < min_depth:
        return False, "mean_depth={:.1f}X<{:.0f}X".format(mean_depth, min_depth)

    return True, "Coverage_10X={:.1f}% mean_depth={:.1f}X".format(
        cov10x, mean_depth)


def ValidateSnippyOutput(prefix, sample_subdir):
    '''Verifica que el directorio de salida de Snippy tiene los ficheros
    necesarios: PREFIX.vcf y PREFIX.aligned.fa.
    Devuelve (valid: bool, motivo: str).
    '''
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
    '''Recorre las subcarpetas de muestras en st_dir, aplica el QC de
    cobertura y valida que los ficheros de snippy-core esten presentes.
    Escribe QC_summary.tsv en st_dir.
    Devuelve (pass_dir, lista de (prefix, sample_subdir) que pasan).
    '''
    pass_dir = os.path.join(st_dir, "zEPI_analysis_passFilters")
    os.makedirs(pass_dir, exist_ok=True)

    passed = []
    failed = []

    for entry in sorted(os.scandir(st_dir), key=lambda e: e.name):
        if not entry.is_dir() or entry.name.startswith("z"):
            continue

        prefix        = entry.name
        sample_subdir = entry.path

        ok_qc, motivo_qc = CheckCoverageQC(
            sample_subdir, prefix, args.min_cov10x, args.min_depth)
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

    summary_file = os.path.join(st_dir, "QC_summary.tsv")
    with open(summary_file, "w") as fh:
        fh.write("Sample\tST\tQC\tMotivo\n")
        for prefix, _ in passed:
            fh.write("{}\t{}\tPASS\t-\n".format(prefix, st))
        for prefix, motivo in failed:
            fh.write("{}\t{}\tFAIL\t{}\n".format(prefix, st, motivo))

    sys.stdout.write(
        "  -> {} passed, {} failed. QC summary: {}\n".format(
            len(passed), len(failed), summary_file))

    return pass_dir, passed


# ---------------------------------------------------------------------------
# Preparacion de inputs para snippy-core: filtrado al contig cromosomico
# ---------------------------------------------------------------------------

def GetChromContigID(chrom_ref):
    '''Devuelve el ID (primer token del header) del contig cromosomico
    en chrom_ref. Asume que el fasta tiene un unico contig.
    '''
    with open(chrom_ref) as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].split()[0].strip()
    raise ValueError("No se encontro ningun header '>' en {}".format(chrom_ref))


def PrepareCoreInputs(pass_dir, chrom_id, passed_samples):
    '''snippy-core exige que el set de contigs de cada PREFIX.aligned.fa
    coincida EXACTAMENTE con los contigs de la referencia (--ref). Como
    el mapping se hizo con la referencia completa (cromosoma + plasmidos),
    aqui se genera, por cada muestra, una copia filtrada de su aligned.fa
    y vcf que contiene UNICAMENTE el contig cromosomico.
    Devuelve la lista de directorios filtrados (uno por muestra), listos
    para pasarle a snippy-core.
    '''
    from PipeModules.Repository import Programs
    samtools = Programs().get("samtools", "samtools")

    core_input_dir = os.path.join(pass_dir, "core_input")
    os.makedirs(core_input_dir, exist_ok=True)

    filtered_dirs = []
    for prefix, sample_subdir in passed_samples:
        out_dir = os.path.join(core_input_dir, prefix)
        os.makedirs(out_dir, exist_ok=True)

        # --- aligned.fa: extrae solo el contig cromosomico ---
        src_fa = os.path.join(sample_subdir, "{}.aligned.fa".format(prefix))
        dst_fa = os.path.join(out_dir, "{}.aligned.fa".format(prefix))
        if not os.path.isfile(src_fa + ".fai"):
            run([samtools, "faidx", src_fa])
        with open(dst_fa, "w") as out_fh:
            result = run([samtools, "faidx", src_fa, chrom_id], stdout=out_fh)
        if result.returncode != 0 or os.path.getsize(dst_fa) == 0:
            raise RuntimeError(
                "No se pudo extraer el contig '{}' de {}".format(chrom_id, src_fa))

        # --- vcf: deja solo variantes del contig cromosomico ---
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
    '''Convierte un acclist de dustmasker a BED.

    Formato real de entrada (dustmasker -outfmt acclist, una fila por
    region, ID de contig repetido en cada linea):
        >ST902_Chr<TAB>13292<TAB>13303
    Las coordenadas de dustmasker son 0-based con el final INCLUSIVO
    (closed interval), por lo que para BED (0-based, half-open) solo
    hace falta sumar 1 al final; el start no se toca.

    chrom_id se usa como nombre de contig en el BED de salida (en vez
    del ID que trae el propio acclist) para garantizar que coincide
    exactamente con el header del Chrom.fasta usado en snippy-core.
    '''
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
        raise RuntimeError(
            "No se parseo ninguna region de {} -- revisa el formato "
            "manualmente".format(acclist_path))
    return n


def GetOrBuildDustmaskerBed(ref_prefix, st, refs_dir, chrom_id, out_dir):
    '''Localiza el acclist cromosomico de dustmasker (para el ref_prefix
    exacto usado en el mapping de este ST) y lo convierte a BED.
    Devuelve la ruta al BED, o None si no hay acclist disponible.
    '''
    acclist = FindChromDustmaskerAcclist(ref_prefix, refs_dir)
    if acclist is None:
        return None

    bed_path = os.path.join(out_dir, "ST{}_dustmasker.bed".format(st))
    n = AcclistToBed(acclist, bed_path, chrom_id)
    sys.stdout.write(
        "  dustmasker: {} regiones de baja complejidad -> {}\n".format(
            n, bed_path))
    return bed_path


# ---------------------------------------------------------------------------
# snippy-core y Gubbins
# ---------------------------------------------------------------------------

def BuildSnippyCoreCMD(chrom_ref, core_prefix, sample_dirs, mask=None):
    '''Construye la linea de comandos de snippy-core.
    '''
    from PipeModules.Repository import Programs
    snippy_core = Programs().get("snippy-core", "snippy-core")

    CMD = [snippy_core, "--ref", chrom_ref, "--prefix", core_prefix]
    if mask:
        CMD += ["--mask", mask]
    CMD += sample_dirs
    return CMD


def CleanFastaForGubbins(input_fasta, output_fasta):
    '''Reemplaza cualquier caracter degenerado o no permitido por Gubbins en las
    lineas de secuencia por 'N', eliminando retornos de carro (\r) en cabeceras y secuencias.
    '''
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
    '''Construye la linea de comandos adaptada a los parametros de run_gubbins.py.
    '''
    from PipeModules.Repository import Programs
    programs = Programs()
    gubbins = programs.get("gubbins", "run_gubbins.py")
    
    gubbins_cmd = [
        gubbins,
        "--prefix", out_prefix,
        "--threads", str(threads),
        alignment
    ]
    return gubbins_cmd


def RunGubbins(args, pass_dir, alignment, st):
    '''Lanza Gubbins sobre 'alignment' tras depurar caracteres no permitidos.
    Usa rutas absolutas para evitar errores de directorio relativo con cwd.
    '''
    if alignment is None or not os.path.isfile(alignment):
        sys.stderr.write(
            "WARNING: ST{} no tiene ningun alineamiento full.aln disponible; "
            "se omite Gubbins\n".format(st))
        return 1, None

    try:
        threads = int(getattr(args, "threads", 1))
    except (TypeError, ValueError):
        threads = 1

    pass_dir_abs  = os.path.abspath(pass_dir)
    alignment_abs = os.path.abspath(alignment)

    # 1. Crear alineamiento adaptado manteniendo formato FASTA valido
    cleaned_aln = alignment_abs.replace(".full.aln", ".full_adapted.aln")
    CleanFastaForGubbins(alignment_abs, cleaned_aln)

    # 2. Definir prefijo y comando
    gubbins_prefix = os.path.join(pass_dir_abs, "ST{}_gubbins_SNPfilt".format(st))
    CMD = BuildGubbinsCMD(cleaned_aln, gubbins_prefix, threads=threads)

    if args.verbose:
        sys.stdout.write("\n[gubbins] {}\n".format(" ".join(CMD)))

    logfile = "{}.log".format(gubbins_prefix)
    with open(logfile, "w") as fh:
        result = run(CMD, stdout=fh, stderr=fh, cwd=pass_dir_abs)

    if result.returncode != 0:
        sys.stderr.write(
            "ERROR: gubbins fallo para ST{} (ver {})\n".format(st, logfile))
        return result.returncode, None

    # Compatibilidad de nombres de salida segun la version de Gubbins
    filtered_aln = "{}.filtered_polymorphic_sites.fasta".format(gubbins_prefix)
    if not os.path.isfile(filtered_aln):
        alt_filtered = "{}.filtered_snp_alignment.fasta".format(gubbins_prefix)
        if os.path.isfile(alt_filtered):
            filtered_aln = alt_filtered

    if not os.path.isfile(filtered_aln):
        sys.stderr.write(
            "ERROR: gubbins no genero el alineamiento filtrado ({})\n".format(filtered_aln))
        return 1, None

    sys.stdout.write("  gubbins OK -> {}\n".format(filtered_aln))
    return 0, filtered_aln

def _RunOneSnippyCore(args, chrom_ref, core_prefix, sample_dirs, mask, st):
    '''Lanza snippy-core y renombra los outputs para mayor claridad entre 
    alineamiento de SNPs y alineamiento completo.
    '''
    CMD = BuildSnippyCoreCMD(chrom_ref, core_prefix, sample_dirs, mask)

    if args.verbose:
        sys.stdout.write("\n[snippy-core] {}\n".format(" ".join(CMD)))

    logfile = "{}.snippy_core.log".format(core_prefix)
    with open(logfile, "w") as fh:
        result = run(CMD, stdout=fh, stderr=fh)

    label = os.path.basename(core_prefix)

    if result.returncode != 0:
        sys.stderr.write(
            "ERROR: snippy-core fallo para {} (ver {})\n".format(label, logfile))
        return result.returncode, None

    core_full_aln = "{}.full.aln".format(core_prefix)
    core_snp_aln_orig = "{}.aln".format(core_prefix)
    core_snp_aln_new  = "{}.snps.aln".format(core_prefix)
    core_txt = "{}.txt".format(core_prefix)

    # Renombrar .aln a .snps.aln para clarificar que es solo el de SNPs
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
    '''Prepara los inputs filtrados al cromosoma, lanza snippy-core dos
    veces (sin mascara y con el BED de dustmasker) y despues corre
    Gubbins sobre el mejor alineamiento disponible para filtrar recombinacion.
    '''
    min_samples = getattr(args, "min_samples", 4)
    if len(passed_samples) < 2:
        sys.stderr.write(
            "WARNING: ST{} tiene {} muestra(s) que pasan el QC; "
            "se necesitan al menos 2 para snippy-core\n".format(
                st, len(passed_samples)))
        return 1

    if len(passed_samples) < min_samples:
        sys.stderr.write(
            "WARNING: ST{} tiene {} muestras (< {} min_samples); "
            "snippy-core/gubbins se lanzaran pero los resultados pueden "
            "ser poco fiables con tan pocas muestras\n".format(
                st, len(passed_samples), min_samples))

    chrom_id    = GetChromContigID(chrom_ref)
    sample_dirs = PrepareCoreInputs(pass_dir, chrom_id, passed_samples)
    mask_bed    = GetOrBuildDustmaskerBed(
        ref_prefix, st, args.refs_dir, chrom_id, pass_dir)

    runs = [("SNPcore", None)]
    if mask_bed:
        runs.append(("SNPcore_masked", mask_bed))

    overall_rc = 0
    core_alns  = {}
    for label, mask in runs:
        core_prefix = os.path.join(pass_dir, "ST{}_{}".format(st, label))
        rc, core_aln = _RunOneSnippyCore(
            args, chrom_ref, core_prefix, sample_dirs, mask, st)
        if rc != 0:
            overall_rc = rc
        else:
            core_alns[label] = core_aln

    gubbins_input = core_alns.get("SNPcore_masked")
    rc_gubbins, _ = RunGubbins(args, pass_dir, gubbins_input, st)
    if rc_gubbins != 0:
        overall_rc = overall_rc or rc_gubbins

    return overall_rc


# ---------------------------------------------------------------------------
# Trazabilidad
# ---------------------------------------------------------------------------

def WriteRunInfo(args, pass_dir, st, ref_prefix, chrom_ref, passed_samples):
    '''Escribe zrun_info.txt en pass_dir con los parametros usados y la
    lista de muestras incluidas.
    '''
    from datetime import datetime
    info_file = os.path.join(pass_dir, "zrun_info.txt")
    with open(info_file, "w") as fh:
        fh.write("Date: {}\n".format(datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
        fh.write("ST: {}\n".format(st))
        fh.write("Reference_prefix: {}\n".format(ref_prefix))
        fh.write("Chrom_reference: {}\n".format(os.path.abspath(chrom_ref)))
        fh.write("min_cov10x: {}%\n".format(args.min_cov10x))
        fh.write("min_depth: {}X\n".format(args.min_depth))
        fh.write("min_samples_for_gubbins: {}\n".format(
            getattr(args, "min_samples", 4)))
        fh.write("n_samples_passed: {}\n".format(len(passed_samples)))
        fh.write("Outputs: ST{0}_SNPcore.* (normal), ST{0}_SNPcore_masked.* "
                 "(dustmasker, si disponible), ST{0}_gubbins_SNPfilt.* "
                 "(recombination-filtered, alineamiento final)\n".format(st))
        fh.write("Samples_passed:\n")
        for prefix, sample_subdir in passed_samples:
            fh.write("  {} -> {}\n".format(prefix, sample_subdir))


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def MultifastaAln(args):
    '''Funcion principal del subcomando "snpsites".
    Recorre todos los ST{N}_epi/ en args.indir, aplica QC de cobertura
    cromosomica y lanza snippy-core (normal + dustmasker) por ST.
    '''
    refs_dir = args.refs_dir

    st_dirs = sorted([
        e.path for e in os.scandir(args.indir)
        if e.is_dir() and e.name.endswith("_epi")
    ])

    if not st_dirs:
        sys.exit(
            "ERROR: no se encontraron carpetas ST{N}_epi en '{}'\n".format(
                args.indir))

    summary_global = []

    for st_dir in st_dirs:
        st = ReadReferenceInfo(st_dir)
        if st is None:
            sys.stderr.write(
                "WARNING: no se pudo leer ST de '{}', se omite\n".format(st_dir))
            continue

        sys.stdout.write("\n=== ST{}_epi | QC cromosomico "
                         "(>={}% a 10X, >={} mean depth) ===\n".format(
                             st, args.min_cov10x, args.min_depth))

        pass_dir, passed = RunQCAndOrganize(args, st_dir, st)

        if not passed:
            sys.stderr.write(
                "WARNING: ninguna muestra de ST{} pasa el QC; "
                "se omite snippy-core\n".format(st))
            summary_global.append(("ST{}".format(st), 0, "NO_SAMPLES"))
            continue

        ref_prefix = FindReferencePrefix(st_dir)
        if ref_prefix is None:
            sys.stderr.write(
                "WARNING: no se pudo determinar el prefijo de referencia "
                "para ST{}; se omite snippy-core\n".format(st))
            summary_global.append(("ST{}".format(st), len(passed), "NO_REF_PREFIX"))
            continue

        chrom_ref = FindChromRef(ref_prefix, refs_dir)
        if chrom_ref is None:
            sys.stderr.write(
                "WARNING: sin referencia cromosomica ('{}') para ST{}; "
                "se omite snippy-core\n".format(ref_prefix, st))
            summary_global.append(("ST{}".format(st), len(passed), "NO_CHROMREF"))
            continue

        WriteRunInfo(args, pass_dir, st, ref_prefix, chrom_ref, passed)

        stat = RunSnippyCore(args, pass_dir, passed, chrom_ref, st, ref_prefix)
        summary_global.append((
            "ST{}".format(st), len(passed), "OK" if stat == 0 else "FAIL_CORE"))

    sys.stdout.write("\n=== Resumen global ===\n")
    sys.stdout.write("{:<12} {:<10} {}\n".format("ST", "Passed", "snippy-core"))
    for st_label, n_passed, core_stat in summary_global:
        sys.stdout.write("{:<12} {:<10} {}\n".format(
            st_label, n_passed, core_stat))

    return 0
