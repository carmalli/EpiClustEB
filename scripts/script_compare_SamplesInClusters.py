# 29/09/26
# script para comparar que muestras cambian entre dos outputs de clusters, por ejemplo al 
# usar el algoritmo single vs el complete
import pandas as pd
import sys

tab1 =sys.argv[1] # ej: zST147_clusters_single_25SNPs.samples.csv
tab2 = sys.argv[2] # ej: zST147_clusters_complete_25SNPs.samples.csv

s = pd.read_csv(tab1) # tabla de clusters 1 
c = pd.read_csv(tab2) # tabla clusters 2
m = s.merge(c, on="Sample", how="outer", suffixes=("_single", "_complete"))
print(m[m.Cluster_single.isna() | m.Cluster_complete.isna()])           # entran/salen
print(m.groupby(["Cluster_single", "Cluster_complete"]).size())         # cómo se reparten
