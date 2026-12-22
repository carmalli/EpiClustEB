#!/usr/bin/env python3
# Extract transmission clusters from the molten table produced by snp-dists (-m)
# Usage: getClustersUpdate.py <dist_tab.tsv> <threshold> <single|complete> [old_clusters_list.tsv]
#
# The optional 4th argument is the *.cluster_samples_list.tsv file from a previous run.
# When provided, cluster names for previously assigned samples are preserved, and the
# summary reports how much each cluster grew and which samples are new.
# IMPORTANT: use the same threshold and linkage method as in the previous run.

"""
Updated version (27/10/26) allowing a cluster-to-sample list from an earlier dataset
to preserve cluster numbering. Accounts for cluster merges when adding new samples
and combines old cluster names:

Result
Situation                                      Name
Cluster_1 and Cluster_2 merge                  CL_ST<ST>_1_2
Later, Cluster_3 merges into CL_ST<ST>_1_2     CL_ST<ST>_1_2_3
Cluster_1 stays the same, with new samples     CL_ST<ST>_1
Cluster with only new samples                  CL_ST<ST>_{max+1}

Updated version 21/12/26
Names the cluster in this format CL_ST(XX)_01
- prefix = f"CL_ST{ST}_" is defined from the ST extracted from the dist_tab filename.
- New clusters are generated as f"{prefix}{next_n}" (e.g., CL_ST258_1).
- Merges use prefix + "_".join(map(str, n_)) (e.g., CL_ST258_1_2).
- If you pass a legacy old_clusters_list.tsv that still has names like Cluster_1, they are automatically normalized to CL_ST<ST>_1 (and if they already use CL_ST<ST>_1, they are preserved).

Last update 22/12/26: adapted to get a dist_tab.tsv without header

"""

import os
import re
import sys
from collections import Counter
import numpy as np
import pandas as pd
import networkx as nx
from scipy.cluster.hierarchy import linkage as scipy_linkage, fcluster
from scipy.spatial.distance import squareform

if len(sys.argv) < 4:
    sys.exit("Usage: python getClusters.py <dist_tab.tsv> <threshold> <single|complete> [old_clusters_list.tsv]")

dist_tab = sys.argv[1]
threshold = int(sys.argv[2])
method = sys.argv[3]
if method not in ("single", "complete"):
    sys.exit("linkage must be 'single' or 'complete'")
clus_tab = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] else None

# --- Previous clusters (optional) ---
old_clus = {}   # {cluster: [samples]}
old_of = {}     # {sample: cluster}
if clus_tab:
    old_df = pd.read_csv(clus_tab, sep="\t", dtype=str)
    for name, samp in zip(old_df.iloc[:, 0], old_df.iloc[:, 1]):
        name = name.strip()
        members = [x.strip() for x in samp.split(",") if x.strip()]
        old_clus[name] = members
        for m in members:
            old_of[m] = name

# Helper functions to parse cluster numbers without matching the ST prefix
def nums(name):
    m = re.match(r"^(?:CL_(?:ST)?\d+_|Cluster_)(.+)$", name.strip())
    tail = m.group(1) if m else name
    return [int(x) for x in re.findall(r"\d+", tail)]

# Sort using the first cluster number found
def cnum(name):
    n = nums(name)
    return n[0] if n else 0

# Extract the ST from the distance table filename
ST = os.path.basename(dist_tab).split("_")[0]
prefix = f"CL_{ST}_"

# --- 3-column distance table (no header) ---
df = pd.read_csv(dist_tab, sep="\t", header=None).iloc[:, :3]
df.columns = ["A", "B", "d"]
ids = sorted(set(df.A) | set(df.B))
if len(ids) < 2:
    sys.exit("At least 2 samples are required")
idx = {s: i for i, s in enumerate(ids)}
arr = np.full((len(ids), len(ids)), np.nan)
for A, B, d in df.itertuples(index=False):
    arr[idx[A], idx[B]] = arr[idx[B], idx[A]] = d
np.fill_diagonal(arr, 0)
if np.isnan(arr).any():
    sys.exit("Missing pairs in the distance matrix")
M = pd.DataFrame(arr, index=ids, columns=ids)

# Previous samples absent from the current matrix
if old_of:
    missing = sorted(set(old_of) - set(ids))
    if missing:
        sys.stderr.write(
            f"WARNING: {len(missing)} samples from the previous file are not in the matrix: "
            f"{','.join(missing)}\n"
        )

# --- Clustering ---
if method == "single":
    G = nx.Graph()
    G.add_nodes_from(ids)
    G.add_edges_from(
        (i, j) for i in ids for j in ids
        if i < j and M.loc[i, j] <= threshold
    )
    groups = [sorted(c) for c in nx.connected_components(G)]
else:
    Z = scipy_linkage(squareform(arr, checks=False), method="complete")
    lab = fcluster(Z, t=threshold, criterion="distance")
    groups = [sorted(M.index[lab == k]) for k in set(lab)]

groups.sort(key=lambda g: (-len(g), g[0]))   # deterministic ordering
real = [g for g in groups if len(g) > 1]

# --- Cluster naming ---
# cnt[i] = {previous_cluster: n_samples_of_that_cluster_in_group_i}
cnt = [Counter(old_of[s] for s in g if s in old_of) for g in real]

# Start new numbering above the highest existing cluster number (including merged names)
next_n = max([x for c in old_clus for x in nums(c)], default=0) + 1

names, claimed = {}, set()
order = sorted(range(len(real)), key=lambda i: (-(max(cnt[i].values()) if cnt[i] else 0), i))
for i in order:
    pend = [c for c in cnt[i] if c not in claimed]   # unclaimed previous clusters
    if not pend:
        continue
    claimed.update(pend)
    if len(pend) == 1:
        # Normalize legacy Cluster_<n> names to CL_<ST>_<n> while keeping custom names
        if re.fullmatch(r"Cluster_\d+(?:_\d+)*", pend[0]):
            n_ = nums(pend[0])
            names[i] = prefix + "_".join(map(str, n_))
        else:
            names[i] = pend[0]
    elif all(nums(c) for c in pend):
        n_ = sorted({x for c in pend for x in nums(c)})
        names[i] = prefix + "_".join(map(str, n_))   # merge: CL_<ST>_1_2
    else:
        names[i] = "_".join(sorted(pend))             # non-standard names
for i in range(len(real)):                            # remaining groups: new names
    if i not in names:
        names[i] = f"{prefix}{next_n}"
        next_n += 1

# --- Outputs ---
tag = f"z{ST}_clusters_{method}_{threshold}SNPs"
rows, summ = [], []
for i, g in enumerate(real):
    name = names[i]
    sub = M.loc[g, g].values
    iu = np.triu_indices(len(g), 1)
    new_samples = [s for s in g if s not in old_of]
    merged_from = sorted(cnt[i], key=cnum) if len(cnt[i]) > 1 else []
    n_old = sum(len(old_clus[c]) for c in cnt[i])
    summ.append((
        name, len(g), int(sub[iu].min()), int(sub[iu].max()), ",".join(g),
        n_old, len(g) - n_old,
        ",".join(new_samples) if new_samples else "-",
        ",".join(merged_from) if merged_from else "-"
    ))
    for s in g:
        others = M.loc[s, [x for x in g if x != s]]
        rows.append((s, name, others.min(), others.max(), "NEW" if s not in old_of else "OLD"))

summ.sort(key=lambda r: cnum(r[0]))
rows.sort(key=lambda r: (cnum(r[1]), r[0]))

# Previous clusters that no longer exist or were split
if old_clus:
    new_names = {r[0] for r in summ}
    for c in old_clus:
        if c not in new_names:
            fused = [names[i] for i in range(len(real)) if c in cnt[i]]
            sys.stderr.write(
                f"WARNING: {c} no longer exists as such"
                f"{' (merged into ' + ','.join(fused) + ')' if fused else ' (its samples are no longer in any cluster)'}\n"
            )
    where = {}
    for i in range(len(real)):
        for c in cnt[i]:
            where.setdefault(c, []).append(names[i])
    for c, dest in where.items():
        if len(dest) > 1:
            sys.stderr.write(
                f"WARNING: {c} was SPLIT into {','.join(sorted(dest, key=cnum))} "
                f"(possible with 'complete')\n"
            )

sample_cols = ["Sample", "Cluster", "min_dist_in_cluster", "max_dist_in_cluster", "status"]
if not clus_tab:
    rows = [r[:4] for r in rows]
    sample_cols = sample_cols[:4]
pd.DataFrame(rows, columns=sample_cols).to_csv(f"{tag}.samples.csv", index=False)

summ_cols = [
    "Cluster", "n", "min_pair", "max_dist", "samples",
    "n_old", "growth", "new_samples", "merged_from"
]
summ_df = pd.DataFrame(summ, columns=summ_cols)
if not clus_tab:
    summ_df = summ_df[summ_cols[:5]]
summ_df.to_csv(f"{tag}.summary.tsv", sep="\t", index=False)

# List output (same format as input, reusable in subsequent runs)
list_file = f"{tag}.cluster_samples_list.tsv"
summ_df[["Cluster", "samples", "min_pair", "max_dist"]].to_csv(
    list_file, sep="\t", index=False,
    header=["Cluster", "samples_in_cluster", "min_dist", "max_dist"]
)

# Print summary to stdout
for r in summ:
    c, n, mn, mx, _, n_old, growth, new_s, merged = r
    flag = "  <-- CHAINED_CLUSTER (max_dist > threshold)" if mx > threshold else ""
    extra = ""
    if clus_tab:
        extra = f" old={n_old} growth=+{growth}" if n_old else " NEW_CLUSTER"
        if merged != "-":
            extra += f" MERGED({merged})"
    print(f"{c}: n={n} min={mn:.0f} max_dist={mx:.0f}{extra}{flag}")

print(f"NotInCluster: {len(groups) - len(real)}")
print(f"Output files: {tag}.samples.csv, {tag}.summary.tsv, {list_file}")
