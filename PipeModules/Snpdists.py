import os
import re
from subprocess import run

def EqualFastaLen(input_fasta, output_fasta):
    records = []
    current_head = None
    current_seq_list = []

    with open(input_fasta, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line_str = line.strip()
            if not line_str:
                continue
            if line_str.startswith(">"):
                if current_head:
                    records.append((current_head, "".join(current_seq_list)))
                raw_name = line_str[1:].strip()
                clean_name = re.sub(r'[^a-zA-Z0-9_\-]', '', raw_name)
                current_head = f">{clean_name}"
                current_seq_list = []
            else:
                current_seq_list.append(line_str)
        if current_head:
            records.append((current_head, "".join(current_seq_list)))

    max_len = max(len(seq) for _, seq in records) if records else 0

    with open(output_fasta, "w", encoding="utf-8", newline="\n") as out:
        for head, seq in records:
            padded_seq = seq.ljust(max_len, "-")
            out.write(f"{head}\n{padded_seq}\n")

    return output_fasta


def RunSnpdists(args):
    base_name, _ = os.path.splitext(args.algn_file)
    fasta_parsed = base_name + ".EqualLength.fasta"
    EqualFastaLen(args.algn_file, fasta_parsed)

    out_matrix_csv = base_name + ".snp_dist_matrix.csv"
    outfile_tsv = base_name + ".snp_dist.tsv"
    logfile = "zSnp_dist.log"

    from PipeModules.Repository import Programs
    snpdists = Programs()["snpdists"]

    # No ponemos -j porque hay un bug que hace que la matrix no salga bien
    cmd_mat = [snpdists, "-c", fasta_parsed]
    cmd_tsv = [snpdists, "-m", "-t", fasta_parsed]

    with open(out_matrix_csv, "w", encoding="utf-8", newline="\n") as out_csv, \
         open(logfile, "w", encoding="utf-8") as log_fh:
        run(cmd_mat, stdout=out_csv, stderr=log_fh)

    tmp_tsv = outfile_tsv + ".tmp"
    with open(tmp_tsv, "w", encoding="utf-8", newline="\n") as out_tsv, \
         open(logfile, "a", encoding="utf-8") as log_fh:
        run(cmd_tsv, stdout=out_tsv, stderr=log_fh)

    # Sustituir la cabecera por 'Sample' en la primera casilla del CSV
    with open(out_matrix_csv, "r", encoding="utf-8") as f:
        lines = f.readlines()

    with open(out_matrix_csv, "w", encoding="utf-8", newline="\n") as f:
        for line in lines:
            if line.startswith("snp-dists"):
                parts = line.split(",")
                parts[0] = "Sample"
                f.write(",".join(parts))
            else:
                f.write(line)

    # Parsear y ordenar las distancias por pares
    dists_rows = []
    header = ""
    with open(tmp_tsv, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                if parts[0] == "sequence_1" and parts[1] == "sequence_2":
                    header = line.strip()
                elif parts[2].isdigit():
                    s1, s2, dist = parts[0], parts[1], int(parts[2])
                    if s1 != s2:
                        dists_rows.append((s1, s2, dist))

    dists_rows.sort(key=lambda x: x[2])

    with open(outfile_tsv, "w", encoding="utf-8", newline="\n") as f:
        if header:
            f.write(header + "\n")
        for s1, s2, dist in dists_rows:
            f.write(f"{s1}\t{s2}\t{dist}\n")

    if os.path.exists(tmp_tsv):
        os.remove(tmp_tsv)

    print(f"Outputs generados: \n Matrix: {out_matrix_csv} \n Distance_table: {outfile_tsv}")
