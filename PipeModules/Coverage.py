"""
PipeModules/Coverage.py

Modulo para la ejecucion de Qualimap bamqc y bedtools genomecov.
Genera los ficheros .coverage, .meancov y .mapping_qual_stats.tsv.

Si los ficheros intermedios de Qualimap o bedtools ya existen, omite
las ejecuciones pesadas y calcula directamente las metricas de cobertura.
"""

import os
import sys
import glob
import shutil
import pandas as pd
from subprocess import run

def BuildQualimapCMD(args, prefix, sample_outdir):
    from PipeModules.Repository import Programs
    programs = Programs()
    qualimap = programs["qualimap"]
    bedtools = programs["bedtools"]

    bam         = os.path.join(sample_outdir, "{}.bam".format(prefix))
    qc_outdir   = os.path.join(sample_outdir, "{}_qualimap".format(prefix))
    bed_cov_out = os.path.join(sample_outdir, "{}.coverage".format(prefix))

    CMD_qualimap = [
        qualimap, "bamqc",
        "-bam",         bam,
        "-outdir",      qc_outdir,
        "-nt",          str(getattr(args, "threads", 1)),
        "--java-mem-size={}".format(getattr(args, "java_mem", "4G")),
        "-outformat",  "HTML"
    ]

    CMD_bedtools = [bedtools, "genomecov", "-ibam", bam]
    return CMD_qualimap, qc_outdir, CMD_bedtools, bed_cov_out


def ParseQualimapContigCoverage(genome_results, sample_outdir, prefix):
    rows         = []
    in_section   = False
    coverage_10x = "NA"
    map_perc     = "NA"

    with open(genome_results) as fh:
        for line in fh:
            line = line.rstrip()
            
            # Extracción del % cubierto a >= 10X
            if "of reference with a coverageData >= 10X" in line:
                parts = line.strip().split()
                if len(parts) >= 4:
                    coverage_10x = parts[3]
            
            # Extracción del % de reads mapeados
            if "number of mapped reads" in line:
                parts = line.strip().split()
                for p in parts:
                    if "(" in p and ")" in p:
                        map_perc = p.replace("(", "").replace(")", "")
                        break

            if "Coverage per contig" in line:
                in_section = True
                continue
                
            if in_section:
                parts = line.split()
                if len(parts) >= 5:
                    try:
                        rows.append({
                            "contig":        parts[0],
                            "length":        int(parts[1]),
                            "mapped_bases":  int(parts[2]),
                            "mean_coverage": float(parts[3]),
                            "sd_coverage":   float(parts[4])
                        })
                    except ValueError:
                        pass
                elif line.startswith(">>>>"):
                    break

    if not rows:
        return

    tsv_out = os.path.join(sample_outdir, "{}.mapping_qual_stats.tsv".format(prefix))
    with open(tsv_out, "w") as fh:
        fh.write("%Genome covered at 10X: {}\n".format(coverage_10x))
        fh.write("%Of mapped reads: {}\n".format(map_perc))
        fh.write("contig\tlength\tmapped_bases\tmean_coverage\tsd_coverage\n")
        for r in rows:
            fh.write("{}\t{}\t{}\t{}\t{}\n".format(
                r["contig"], r["length"], r["mapped_bases"],
                r["mean_coverage"], r["sd_coverage"]))


def MeanCovCalc(prefix, coverage_file, sample_outdir):
    cov_dict = {}
    with open(coverage_file) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) != 5:
                continue
            contig = parts[0]
            if contig == "genome":
                continue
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
        sys.stderr.write(
            "WARNING: fichero de cobertura vacio o sin datos: {}\n".format(coverage_file))
        return

    outfile = os.path.join(sample_outdir, "{}.meancov".format(prefix))
    with open(outfile, "w") as fh:
        fh.write("contig\tcontig_size\tmean_depth\tmedian_depth\tCoverage_10X\n")
        for contig, data in cov_dict.items():
            size = data["size"]
            hist = sorted(data["hist"], key=lambda x: x[0])

            mean_depth = sum(d * n for d, n in hist) / size if size > 0 else 0.0
            bases_10x  = sum(n for d, n in hist if d >= 10)
            cov10x     = round((bases_10x / size) * 100, 2) if size > 0 else 0.0
            
            cumulative   = 0
            median_depth = 0
            for depth, nbases in hist:
                cumulative += nbases
                if cumulative >= size / 2:
                    median_depth = depth
                    break

            fh.write("{}\t{}\t{:.4f}\t{}\t{:.2f}\n".format(
                contig, size, mean_depth, median_depth, cov10x))

def ResolveSampleDir(prefix, args):
    """
    Determina de forma dinámica la ruta del directorio de la muestra.
    1. Si se especificó args.outdir, usa esa ruta.
    2. Si existe ./ST*_epi/PREFIX/, usa esa ruta.
    3. Si existe ./PREFIX/, usa esa ruta.
    4. Por defecto devuelve el directorio actual './'.
    """
    # 1. Respetar argumento explícito si existe
    outdir_arg = getattr(args, "outdir", None)
    if outdir_arg and os.path.isdir(outdir_arg):
        return outdir_arg

    # 2. Búsqueda dinámica en estructura ST*_epi/PREFIX
    st_matches = glob.glob(os.path.join("ST*_epi", prefix))
    if st_matches and os.path.isdir(st_matches[0]):
        return st_matches[0]

    # 3. Búsqueda en directorio actual PREFIX
    if os.path.isdir(prefix):
        return prefix

    # 4. Fallback al directorio actual
    return "./"
    

def RunQualimap(args):
    """
    Función principal exportable para ejecutar el flujo completo de QC sobre una muestra.
    """
    from PipeModules.History import UpdateHistory
    prefix = args.prefix
    
    # Determinamos la ruta real de la muestra
    sample_outdir = ResolveSampleDir(prefix, args)
    
    bam = os.path.join(sample_outdir, "{}.bam".format(prefix))
    if not os.path.isfile(bam):
        sys.stderr.write("WARNING: no se encontro {}, se omite QC\n".format(bam))
        return 1

    CMD_q, qc_outdir, CMD_bed, bed_cov_out = BuildQualimapCMD(args, prefix, sample_outdir)
    force = getattr(args, "force", False)

    # 1. QUALIMAP
    genome_results = os.path.join(qc_outdir, "genome_results.txt")
    
    if os.path.isfile(genome_results) and not force:
        if getattr(args, "verbose", False):
            sys.stdout.write("  [SKIP] Qualimap output detectado en {}. Reutilizando...\n".format(qc_outdir))
    else:
        if getattr(args, "verbose", False):
            sys.stdout.write("\n[Qualimap] {}\n".format(" ".join(CMD_q)))

        logfile_q = os.path.join(sample_outdir, "{}.qualimap.log".format(prefix))
        with open(logfile_q, "w") as fh:
            result_q = run(CMD_q, stdout=fh, stderr=fh)

        if result_q.returncode != 0:
            sys.stderr.write("ERROR: Qualimap fallo para {} (ver {})\n".format(prefix, logfile_q))
            return result_q.returncode

        UpdateHistory(CMD_q, "qualimap", prefix)

    if os.path.isfile(genome_results):
        ParseQualimapContigCoverage(genome_results, sample_outdir, prefix)

    # 2. BEDTOOLS GENOMECOV
    if os.path.isfile(bed_cov_out) and os.path.getsize(bed_cov_out) > 0 and not force:
        if getattr(args, "verbose", False):
            sys.stdout.write("  [SKIP] Archivo bedtools .coverage detectado. Reutilizando...\n")
    else:
        if getattr(args, "verbose", False):
            sys.stdout.write("\n[bedtools genomecov] {} > {}\n".format(" ".join(CMD_bed), bed_cov_out))

        logfile_bed = os.path.join(sample_outdir, "{}.bedtools.log".format(prefix))
        with open(bed_cov_out, "w") as out_fh, open(logfile_bed, "w") as err_fh:
            result_bed = run(CMD_bed, stdout=out_fh, stderr=err_fh)

        if result_bed.returncode != 0:
            sys.stderr.write("WARNING: bedtools genomecov fallo para {} (ver {})\n".format(prefix, logfile_bed))
            return result_bed.returncode
        
        UpdateHistory(CMD_bed, "bedtools", prefix)

    if os.path.isfile(bed_cov_out):
        MeanCovCalc(prefix, bed_cov_out, sample_outdir)

    return 0
