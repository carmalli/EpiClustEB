#!/usr/bin/env python3

import os
import glob
import pandas as pd

def parse_meancov_files(root_dir="."):
    all_rows = []
    
    # Buscar todos los archivos .meancov en las subcarpetas ST*_epi
    search_path = os.path.join(root_dir, "*", "*.meancov")
    meancov_files = glob.glob(search_path)
    
    if not meancov_files:
        print("No se encontraron archivos .meancov.")
        return

    for filepath in meancov_files:
        # Extraer el nombre de la muestra a partir del archivo
        sample_name = os.path.basename(filepath).replace(".meancov", "")
        
        # Leer el fichero .meancov
        df = pd.read_csv(filepath, sep="\t")
        
        # Insertar la columna con el nombre de la muestra al principio
        df.insert(0, "sample", sample_name)
        all_rows.append(df)
        print(f"[+] Procesada muestra: {sample_name}")

    # Concatenar todos los DataFrames
    final_df = pd.concat(all_rows, ignore_index=True)
    
    # Renombrar columnas para mayor claridad si se desea
    final_df.columns = [
        "Sample", "Contig", "Contig_Size", 
        "Depth_Mean", "Depth_Median", "Coverage_10X"
    ]
    
    # Guardar en TSV
    output_tsv = "zDepth_Cov_stats.tsv"
    final_df.to_csv(output_tsv, sep="\t", index=False)
    print(f"\nTabla guardada con éxito en: {output_tsv}")

if __name__ == "__main__":
    parse_meancov_files()
