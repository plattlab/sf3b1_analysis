#!/usr/bin/env python
"""Separation of the Fig 2g consensus clusters: silhouette width against random groups of the same sizes.

Quoted in the Results ("mean silhouette width 0.64, versus -0.19 for random groups of equal size, p < 0.0001") and the
Methods (Variant clustering).

Inputs (from the output tree, SF3B1_OUT):
  6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv   betas of every variant|day x program fit
  variant_clusters/cluster_coclustering_kstar_70pct/coclustering.tsv          70 % cell-subsampling co-clustering
                                                                               (cluster_stability.py)
  <figure folder>/fig2g_data_clusters/..._assignments.tsv                      Fig 2g's clusters (fig2e_data_clusters.py)
Procedure:
  1. profiles = the variant|day pairs (d4, d6, d9) with >= 1 program at BH q < 0.05 (39); beta profile = their 15 betas.
  2. consensus clusters exactly as fig2e_data_clusters.py: complete linkage on 1 - co-clustering, cut at 1 - T (T = 0.9),
     so every pair in a cluster co-clustered in >= T of the subsamples; clusters with >= 2 members are numbered 1, 2,
     ... left to right along the tree, as in Fig 2g, and checked against Fig 2g's assignments.
  3. distance = 1 - Pearson r between beta profiles (the distance the clustering uses). Silhouette width
     (Rousseeuw 1987; sklearn silhouette_samples, precomputed) of the clustered profiles, computed among them.
  4. null: NRAND = 10,000 random groupings of the same cluster sizes, each drawn from all gated profiles (numpy
     default_rng(0)); p = (1 + #null means >= observed) / (1 + NRAND).
  Also reported, not quoted: the silhouette with the unassigned profiles kept as one-profile clusters.
Writes variant_clusters/cluster_silhouette_consensus0.9_70pct/ (refused if it already holds results):
  silhouette_summary.tsv, silhouette_per_cluster.tsv, silhouette_per_profile.tsv, silhouette_null.tsv, run_info.tsv
Light: small TSVs only (seconds).
    python code/variant_clusters/cluster_silhouette.py      (SF3B1_PANELS_SUBDIR = the figure folder)
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_samples

_here = Path(__file__).resolve()
for _c in [_here, *_here.parents]:
    if (_c / "code" / "sc_paths.py").exists():
        sys.path.insert(0, str(_c / "code")); break
from sc_paths import load_paths

P = load_paths()
A1 = P.output_notebooks / "6_cnmf_module_analysis_d4d6d9_15" / "regression" / "approach1_per_day_per_pert.tsv"
FRACTION = 0.7                                                # the co-clustering run the clusters come from
CO_DIR = P.output_notebooks / "variant_clusters" / "cluster_coclustering_kstar_70pct"
T = 0.9                                                       # co-clustering threshold t of the consensus clusters
NRAND, SEED = 10000, 0
ASSIGN = (P.output_notebooks / os.environ.get("SF3B1_PANELS_SUBDIR", "manuscript_figures") / "fig2g_data_clusters" /
          "fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv")       # Fig 2g's clusters, to check against
DAYS, ALPHA = ["d4", "d6", "d9"], 0.05
OUT = P.output_notebooks / "variant_clusters" / "cluster_silhouette_consensus0.9_70pct"
if (OUT / "silhouette_summary.tsv").exists():
    sys.exit(f"refusing: {OUT} already holds results (never overwrite)")

# ── 1. gated beta profiles ──────────────────────────────────────────────────────────────────────────────────────
df = pd.read_csv(A1, sep="\t")
df = df[df["day"].isin(DAYS)].copy()
df["pd"] = df["perturbation"].astype(str) + "|" + df["day"].astype(str)
progs = sorted(df["program"].unique())
gated = set(df.loc[df["pvalue_adj_bh"] < ALPHA, "pd"])
bm = (df[df["pd"].isin(gated)].pivot_table(index="pd", columns="program", values="beta", aggfunc="mean")
        .reindex(columns=progs).fillna(0.0))

# ── 2. consensus clusters (as fig2e_data_clusters.py) ─────────────────────────────────────────────────────────────
run = pd.read_csv(CO_DIR / "run_info.tsv", sep="\t")
if run.at[0, "k_rule"] != "silhouette" or abs(float(run.at[0, "fraction"]) - FRACTION) > 1e-9:
    sys.exit(f"{CO_DIR}: expected k re-chosen per subsample at fraction {FRACTION}, got {run.iloc[0].to_dict()}")
co = pd.read_csv(CO_DIR / "coclustering.tsv", sep="\t", index_col=0)
if set(co.index) != set(bm.index):
    sys.exit(f"co-clustering profiles ({len(co)}) differ from the gated profiles ({len(bm)})")
keys0 = list(bm.index)                                        # the panel's order (pivot_table: sorted)
C = co.loc[keys0, keys0].values
dc = 1.0 - C
np.fill_diagonal(dc, 0.0)
Z = linkage(squareform(dc, checks=False), method="complete")
order = leaves_list(Z)
raw = fcluster(Z, 1.0 - T + 1e-9, criterion="distance")
first = list(dict.fromkeys(raw[order]))
ids_lr = [c for c in first if (raw == c).sum() > 1] + [c for c in first if (raw == c).sum() == 1]
lab0 = pd.Series([ids_lr.index(c) + 1 for c in raw], index=keys0)
size0 = lab0.map(lab0.value_counts())
a = pd.read_csv(ASSIGN, sep="\t").set_index("profile")          # the clusters Fig 2g shows
if set(a.index) != set(keys0) or not (a.loc[keys0, "cluster"].values == lab0.values).all():
    sys.exit(f"clusters differ from {ASSIGN}")
print(f"clusters identical to {ASSIGN}", flush=True)

# ── 3. silhouette on 1 - r between beta profiles (profiles in the co-clustering file's order: the null's random
#       draws index this order) ────────────────────────────────────────────────────────────────────────────────────
keys = list(co.index)
lab, size = lab0.loc[keys].values, size0.loc[keys].values
M = 1.0 - np.corrcoef(bm.loc[keys].values)
np.fill_diagonal(M, 0.0); M[M < 0] = 0.0; M = (M + M.T) / 2.0
inc = size > 1
s = silhouette_samples(M[np.ix_(inc, inc)], lab[inc], metric="precomputed")
s_all = silhouette_samples(M, lab, metric="precomputed")      # unassigned profiles = one-profile clusters

# ── 4. null: random groups of the same sizes from all gated profiles ─────────────────────────────────────────────
rng = np.random.default_rng(SEED)
sizes = np.sort(pd.Series(lab[inc]).value_counts().values)[::-1]
glab = np.repeat(np.arange(len(sizes)), sizes)
null = np.empty(NRAND)
for i in range(NRAND):
    idx = rng.permutation(len(keys))[:inc.sum()]
    null[i] = silhouette_samples(M[np.ix_(idx, idx)], glab, metric="precomputed").mean()
pval = (1 + int((null >= s.mean()).sum())) / (1 + NRAND)

# ── write ─────────────────────────────────────────────────────────────────────────────────────────────────────────
OUT.mkdir(parents=True, exist_ok=True)
summary = pd.DataFrame([{
    "n_profiles_gated": len(keys), "n_clusters": len(sizes), "n_profiles_clustered": int(inc.sum()),
    "cluster_sizes": ",".join(map(str, sizes)),
    "mean_silhouette": s.mean(), "min_silhouette": s.min(), "n_negative": int((s < 0).sum()),
    "null_mean": null.mean(), "null_q95": np.quantile(null, 0.95), "null_max": null.max(),
    "n_null_ge_observed": int((null >= s.mean()).sum()), "n_random": NRAND, "p_value": pval,
    "mean_silhouette_with_singletons": s_all[inc].mean(),
    "n_negative_with_singletons": int((s_all[inc] < 0).sum())}])
summary.to_csv(OUT / "silhouette_summary.tsv", sep="\t", index=False)
prof = pd.DataFrame({"profile": keys, "cluster": lab, "cluster_size": size,
                     "silhouette": np.nan, "silhouette_with_singletons": s_all})
prof.loc[inc, "silhouette"] = s
prof.to_csv(OUT / "silhouette_per_profile.tsv", sep="\t", index=False)
per = (prof[inc].groupby("cluster")
       .agg(size=("profile", "size"), mean_silhouette=("silhouette", "mean"), min_silhouette=("silhouette", "min"),
            members=("profile", lambda x: ", ".join(x))).reset_index())
per.to_csv(OUT / "silhouette_per_cluster.tsv", sep="\t", index=False)
pd.DataFrame({"null_mean_silhouette": null}).to_csv(OUT / "silhouette_null.tsv", sep="\t", index=False)
pd.DataFrame([{"betas": str(A1), "coclustering": str(CO_DIR), "threshold_t": T, "fraction": FRACTION,
               "distance": "1 - Pearson r between beta profiles", "n_random": NRAND, "seed": SEED,
               "assign_checked": str(ASSIGN)}]).to_csv(OUT / "run_info.tsv", sep="\t", index=False)

print(f"{len(keys)} gated profiles; {len(sizes)} consensus clusters (t = {T:g}) with {int(inc.sum())} profiles", flush=True)
print(per[["cluster", "size", "mean_silhouette", "min_silhouette"]].round(3).to_string(index=False), flush=True)
print(f"mean silhouette {s.mean():.3f} (min {s.min():.3f}, {(s < 0).sum()} < 0); random groups of the same sizes: "
      f"mean {null.mean():.3f}, 95th pct {np.quantile(null, 0.95):.3f}, max {null.max():.3f}; "
      f"p = {pval:.2g} ({NRAND} draws); with singletons: {s_all[inc].mean():.3f}", flush=True)
print(f"-> {OUT}", flush=True)
