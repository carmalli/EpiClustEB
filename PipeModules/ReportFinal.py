import gzip
import os
from datetime import datetime
from subprocess import run
from Bio import SeqIO
import pandas as pd

# Función auxiliar para encontrar los ficheros independientemente de su extension
def find_report_file(base_dir, sample_name, patterns):
    sample_lower = sample_name.lower()
    for f in os.listdir(base_dir):
        f_lower = f.lower()
        # Comprobar si el archivo empieza por el nombre de la muestra (ignorado mayúsculas/minúsculas)
        if f_lower.startswith(sample_lower):
            for pattern in patterns:
                if f_lower.endswith(pattern.lower()):
                    return os.path.join(base_dir, f)
    return None
    
def GetInfo(path_prefix, sample, base_dir):
    # Identificación flexible de ficheros por muestra
    fastq_file = find_report_file(base_dir, sample, [".P1.clean.fastq.gz"])
    quast_file = find_report_file(
        base_dir, sample, [".assembly_quast_report.tsv", "_quast_report.tsv"]
    )
    sylph_file = find_report_file(
        base_dir, sample, [".sylph_report_bacteria.tsv"]
    )
    plasmid_file = find_report_file(
        base_dir, sample, [".plasmids_report.tsv", "_plasmids_report.tsv"]
    )
    mlst_file = find_report_file(
        base_dir, sample, ["_mlst_typing_report.tsv", ".mlst_typing_report.tsv"]
    )
    amr_file = find_report_file(
        base_dir, sample, ["_resistance_profile.tsv", ".resistance_profile.tsv"]
    )
    kleborate_file = find_report_file(
        base_dir,
        sample,
        [
            ".kleborate_report.tsv",
            "_kleborate_report.tsv",
            ".kleborate_report.tsv",
        ],
    )

    # Valores por defecto para prevenir fallos por ausencia de ficheros
    reads = "na"
    specie = "na"
    porc_especie = "na"
    contaminants = "na"
    porc_cont = "na"
    length = "na"
    contigs = "na"
    st = "na"
    st_kleborate = "na"
    carb_R = "na"
    R_3gc = "na"
    R_AmpC = "na"
    Genes_AMR_Carb = "na"
    Genes_AMR_BLEE = "na"
    Genes_AMR_AmpC = "na"
    Genes_AMR_BL_narrow = "na"
    other_genes = "na"
    metal_presence = "na"
    vir_genes = "na"
    plasmids = "na"
    num_plasmids = "na"

    # 1. FASTQ
    if fastq_file and os.path.exists(fastq_file):
        try:
            with gzip.open(fastq_file, "rb") as f:
                count = 0
                for chunk in iter(lambda: f.read(1024 * 1024), b""):
                    count += chunk.count(b"\n")
                reads = str(int(count / 4))
        except Exception:
            reads = "Error_reads"
    else:
        print("No fastq file for", sample, "na values added to zFINAL_EPI_REPORT")

    # 2. SYLPH
    if sylph_file and os.path.exists(sylph_file):
        try:
            tab_tax = pd.read_csv(sylph_file, sep="\t")
            if not tab_tax.empty:
                tab_tax = tab_tax.sort_values(
                    by="Sequence_abundance", ascending=False
                )
                specie = "_".join(tab_tax.iloc[0]["Contig_name"].split(" ")[1:3])
                porc_especie = str(tab_tax.iloc[0]["Sequence_abundance"])
                if len(tab_tax) > 1:
                    others = tab_tax.iloc[1:]
                    especies_contaminantes = others["Contig_name"].apply(
                        lambda x: "_".join(x.split(" ")[1:3])
                    )
                    contaminants = "|".join(especies_contaminantes)
                    porc_cont = "|".join(
                        others["Sequence_abundance"].astype(str)
                    )
                else:
                    contaminants, porc_cont = "na", "na"
            else:
                specie, porc_especie, contaminants, porc_cont = (
                    "Empty",
                    "na",
                    "na",
                    "na",
                )
        except Exception:
            specie, porc_especie, contaminants, porc_cont = (
                "Error",
                "Error",
                "Error",
                "Error",
            )
    else:
        print("No .sylph_report_bacteria.tsv for", sample, "na values added to zFINAL_EPI_REPORT")

    # 3. QUAST
    if quast_file and os.path.exists(quast_file):
        try:
            with open(quast_file) as qf:
                for line in qf:
                    l = line.strip().split("\t")
                    if len(l) >= 2:
                        metric, value = l[0], l[1]
                        if metric == "# contigs":
                            contigs = str(value)
                        elif metric == "Total length":
                            length = str(value)
        except Exception:
            contigs, length = "Error", "Error"
    else:
        print("No quast file exist:", sample, "na values added to zFINAL_EPI_REPORT")

    # 4. MLST
    if mlst_file and os.path.exists(mlst_file):
        try:
            with open(mlst_file, "r") as typing:
                for line in typing:
                    if not line.startswith("#"):
                        l = line.strip().split("\t")
                        if len(l) >= 3:
                            st = "undetermined" if l[2] == "-" else l[2]
        except Exception:
            st = "Error"
    else:
        print("No MLST report exist:", sample)

    # 5. KLEBORATE
    if kleborate_file and os.path.exists(kleborate_file):
        try:
            df_kleb = pd.read_csv(kleborate_file, sep="\t")
            if not df_kleb.empty and "ST" in df_kleb.columns:
                st_val = str(df_kleb.iloc[0]["ST"]).strip()
                st_kleborate = (
                    st_val if st_val and st_val != "nan" else "undetermined"
                )
            else:
                st_kleborate = "undetermined"
        except Exception:
            st_kleborate = "Error"
    else:
        st_kleborate = "na"

    # 6. AMR
    if amr_file and os.path.exists(amr_file):
        try:
            df_amr = pd.read_csv(amr_file, sep="\t")
            if not df_amr.empty:
                df_valid = df_amr[
                    (df_amr["% Identity to reference"] >= 98)
                    & (df_amr["% Coverage of reference"] >= 60)
                ]
                df_bl = df_valid[
                    df_valid["Class"].astype(str).str.upper() == "BETA-LACTAM"
                ]

                carb_match = df_bl[
                    df_bl["Subclass"]
                    .astype(str)
                    .str.upper()
                    .str.contains("CARBAPENEM", na=False)
                ]
                resto = df_bl[~df_bl.index.isin(carb_match.index)]

                blee_match = resto[
                    resto["Element name"]
                    .astype(str)
                    .str.contains("extended-spectrum", case=False, na=False)
                ]
                ampc_match = resto[
                    resto["Element name"]
                    .astype(str)
                    .str.contains(r"\bclass C\b", case=False, na=False)
                ]
                narrow_match = resto[
                    ~resto.index.isin(blee_match.index)
                    & ~resto.index.isin(ampc_match.index)
                ]

                def genes_or_na(df):
                    if df.empty or "Element symbol" not in df.columns:
                        return "na"
                    genes = ";".join(df["Element symbol"].dropna().unique())
                    return genes if genes else "na"

                Genes_AMR_Carb = genes_or_na(carb_match)
                Genes_AMR_BLEE = genes_or_na(blee_match)
                Genes_AMR_AmpC = genes_or_na(ampc_match)
                Genes_AMR_BL_narrow = genes_or_na(narrow_match)

                carb_R = "TRUE" if len(carb_match) > 0 else "FALSE"
                R_3gc = "TRUE" if len(blee_match) > 0 else "FALSE"
                R_AmpC = "TRUE" if len(ampc_match) > 0 else "FALSE"

                excl_list = (
                    carb_match.index.union(blee_match.index)
                    .union(ampc_match.index)
                    .union(narrow_match.index)
                )
                mask_others = (~df_valid.index.isin(excl_list)) & (
                    df_valid["Type"].astype(str).str.upper() == "AMR"
                )
                other_match = df_valid[mask_others]["Element symbol"].unique()
                other_genes = (
                    ";".join(other_match) if len(other_match) > 0 else "na"
                )

                metal_match = df_valid[
                    df_valid["Subtype"].astype(str).str.upper() == "METAL"
                ]
                metal_genes = genes_or_na(metal_match)
                metal_presence = "TRUE" if len(metal_match) > 0 else "FALSE"

                vir_match = df_valid[
                    df_valid["Subtype"].astype(str).str.upper() == "VIRULENCE"
                ]
                vir_genes = genes_or_na(vir_match)
        except Exception as e:
            print(f"Error parsing AMR file {amr_file}: {e}")
    else:
        print("No AMRfinder report exist:", sample, "na values added to zFINAL_EPI_REPORT")

    # 7. PLASMIDOS
    if plasmid_file and os.path.exists(plasmid_file):
        try:
            df_plasmids = pd.read_csv(plasmid_file, sep="\t")
            if not df_plasmids.empty and "Plasmid" in df_plasmids.columns:
                plasmids_list = df_plasmids["Plasmid"].unique().tolist()
                plasmids = ";".join(plasmids_list)
                num_plasmids = str(len(plasmids_list))
            else:
                plasmids = "None"
                num_plasmids = "0"
        except Exception:
            plasmids, num_plasmids = "Error", "Error"
    else:
        print("No PlasmidFinder report exist:", sample)

    results = [
        sample,
        reads,
        specie,
        porc_especie,
        contaminants,
        porc_cont,
        length,
        contigs,
        st,
        st_kleborate,
        carb_R,
        R_3gc,
        R_AmpC,
        Genes_AMR_Carb,
        Genes_AMR_BLEE,
        Genes_AMR_AmpC,
        Genes_AMR_BL_narrow,
        other_genes,
        metal_presence,
        vir_genes,
        plasmids,
        num_plasmids,
    ]

    return results


def MainReport(args):
    target_dirs = []
    if os.path.isfile(args.directory):
        with open(args.directory, "r") as f:
            target_dirs = [
                os.path.abspath(line.strip()) for line in f if line.strip()
            ]
    else:
        target_dirs = [os.path.abspath(args.directory)]

    header = "CODIGO_MUESTRA_ORIGEN\tReads_Totales\tESPECIE_SECUENCIA\t%Especie\tContaminantes\t%Contaminacion\tGenome_Length_assembly\tContigs\tST_WGS\tST_kleborate\tCarbapenemases-R\t3GC_R\tAmpC_R\tGenes_AMR_Carb\tGenes_AMR_BLEE\tGenes_AmpC\tGenes_BetaLactamase_other\tAMR_Other\tAMR_Metal\tV_WGS\tInc_Grupos\tPLASMIDOS_WGS\tSamples_Dir"

    # Leemos la extensión desde args.fasta_suffix pasados por la CLI
    suffix = args.fasta_suffix

    generated_reports = []

    for d in target_dirs:
        if not os.path.isdir(d):
            print(f"Warning: {d} is not a valid directory. Skipping...")
            continue

        print(f"--> Processing directory: {d}")

        # Extraer el prefijo eliminando el sufijo indicado por el parámetro
        prefixes = [
            f.replace(suffix, "") for f in os.listdir(d) if f.endswith(suffix)
        ]

        ind_report = os.path.join(d, "zFINAL_EPI_REPORT.tsv")

        with open(ind_report, "w") as outfile:
            outfile.write(header + "\n")

            for p in prefixes:
                full_prefix_path = os.path.join(d, p)
                results = [str(i) for i in GetInfo(full_prefix_path, p, d)]
                outfile.write("\t".join(results) + "\t" + d + "\n")

        generated_reports.append(ind_report)
        print(
            f"--> Final individual report created in: {d}/zFINAL_EPI_REPORT.tsv"
        )

    print("\n--> Concatenando todos los reportes...")
    dfs = []
    for report in generated_reports:
        if os.path.exists(report):
            df = pd.read_csv(report, sep="\t")
            dfs.append(df)

    if len(dfs) > 0:
        df_merged = pd.concat(dfs, ignore_index=True)
        date = datetime.now().strftime("%Y%m%d")
        merged_report = "zFINAL_REPORT_CHARACTERIZATION_" + str(date) + ".tsv"
        df_merged.to_csv(merged_report, sep="\t", index=False)
        print(f"Merged Final Characterization report created: {merged_report}")
    else:
        print("ERROR: No se creó el report concatenado")
