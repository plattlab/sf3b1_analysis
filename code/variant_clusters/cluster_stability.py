#!/usr/bin/env python
"""Co-clustering of the Fig 2g variant|day profiles under cell subsampling, from which fig2e_data_clusters.py derives
the Fig 2g consensus clusters (every pair of profiles together in >= 90 % of the subsamples).

Profiles: the variant|day beta profiles (d4, d6, d9) with >= 1 program at BH q < 0.05 (perturbed-cell betas, nb6
approach 1), clustered on 1 - Pearson r across the 15 programs (average linkage), the tree cut at the k in 2..KMAX
with the highest mean silhouette. Procedure:
  1. take a random 70 % of the cells, without replacement: each profile's perturbed (Mixscape KO) cells and each day's
     control cells (once per day, shared by that day's profiles);
  2. recompute the betas (nb6 approach 1 exactly) and cluster the same profiles as above, k re-chosen by the
     silhouette rule in every subsample;
  3. repeat 1,000 times (seed 0). The co-clustering of two profiles = the fraction of subsamples in which they share
     a cluster.
The script stops unless it reproduces nb6's betas and gated profiles on all cells.
Writes variant_clusters/cluster_coclustering_kstar_70pct/ (refused if it already holds results):
  coclustering.tsv     profile x profile co-clustering, in the leaf order of the all-cells tree
  k_distribution.tsv   the k chosen per subsample
  run_info.tsv
Light job (cNMF usage + obs; no expression matrix).
"""
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from anndata.io import read_elem
from scipy import stats
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests

_here = Path(__file__).resolve()
for _c in [_here, *_here.parents]:
    if (_c / "code" / "sc_paths.py").exists():
        sys.path.insert(0, str(_c / "code")); break
from sc_paths import load_paths

P = load_paths()
ADATA = P.output_notebooks / "3_perturbation_effect_analysis" / "combined_moi1_with_mixscape_annotations.h5ad"
CNMF = P.cnmf_base / "cnmf_module_analysis_d4d6d9" / "cnmf"
A1 = P.output_notebooks / "6_cnmf_module_analysis_d4d6d9_15" / "regression" / "approach1_per_day_per_pert.tsv"
OUT = P.output_notebooks / "variant_clusters" / "cluster_coclustering_kstar_70pct"
if (OUT / "coclustering.tsv").exists():
    sys.exit(f"refusing: {OUT} already holds results (never overwrite)")
OUT.mkdir(parents=True, exist_ok=True)
FRACTION, NBOOT, SEED = 0.7, 1000, 0                         # share of the cells per subsample, subsamples, seed
DAYS = ["d4", "d6", "d9"]; MIN_KO, MIN_NTC, ALPHA, KMAX = 10, 15, 0.05, 12


# ── the clustering procedure (as fig2e_data_clusters.py) ───────────────────────────────────────────────────────────
def gated_betas(path):
    """profiles x programs beta matrix of the BH-significant variant|day profiles of one approach-1 table"""
    df = pd.read_csv(path, sep="\t")
    df = df[df["day"].isin(DAYS)].copy()
    df["pd"] = df["perturbation"].astype(str) + "|" + df["day"].astype(str)
    df = df[df["pd"].isin(set(df.loc[df["pvalue_adj_bh"] < ALPHA, "pd"]))]
    return df.pivot_table(index="pd", columns="program", values="beta", aggfunc="mean").fillna(0.0)


def tree(B):
    C = np.nan_to_num(np.corrcoef(B), nan=0.0)
    np.fill_diagonal(C, 1.0)
    D = np.clip((1.0 - C + (1.0 - C).T) / 2.0, 0, None)
    np.fill_diagonal(D, 0.0)
    return C, D, linkage(squareform(D, checks=False), method="average")


def kstar(Z, D):
    """the k in 2..KMAX with the highest mean silhouette (the first on ties)"""
    best_k, best_s = None, -np.inf
    for k in range(2, min(KMAX, D.shape[0] - 1) + 1):
        lab = fcluster(Z, k, criterion="maxclust")
        if len(np.unique(lab)) < 2:
            continue
        s = silhouette_score(D, lab, metric="precomputed")
        if s > best_s:
            best_s, best_k = s, k
    return best_k


# ── the profiles and the all-cells tree (its leaf order orders the output) ─────────────────────────────────────────
REF = pd.read_csv(A1, sep="\t")
BREF = gated_betas(A1)
KEYS, PROGS = list(BREF.index), list(BREF.columns)
n = len(KEYS)
ORDER = leaves_list(tree(BREF.values)[2])
print(f"{n} gated profiles", flush=True)

# ── per-cell inputs, exactly as nb6 (6_cnmf_module_analysis_cov.ipynb, approach 1) ────────────────────────────────
usage = pd.read_csv(CNMF / "usage.k_15.dt_0_35.tsv", sep="\t", index_col=0)
with h5py.File(ADATA, "r") as f:                             # obs only (read_h5ad backed='r' still loads the layers)
    obs = read_elem(f["obs"])
common = obs.index.intersection(usage.index)
obs, usage = obs.loc[common], usage.loc[common]
UZ = ((usage - usage.mean()) / usage.std(ddof=0)).replace([np.inf, -np.inf], np.nan).fillna(0.0)
UZ = UZ[PROGS].to_numpy(float)                               # program columns in the beta-matrix order
DAY = obs["day"].astype(str).to_numpy()
PERT = obs["perturbation"].astype(str).to_numpy()
KO = obs["mixscape_class_global"].astype(str).to_numpy() == "KO"
NTC = obs["perturbation_type"].astype(str).to_numpy() == "NTC"
TC = obs["total_counts"].astype(float).to_numpy()
print(f"cells: {len(common)} (usage {usage.shape[1]} programs)", flush=True)

CTRL = {d: np.where((DAY == d) & NTC)[0] for d in DAYS}
TESTED = []                                                  # the (variant, day) pairs nb6 tested
for d in DAYS:
    if len(CTRL[d]) < MIN_NTC:
        continue
    vc = pd.Series(PERT[(DAY == d) & KO]).value_counts()
    TESTED += [(v, d) for v in sorted(vc.index[vc >= MIN_KO])]
if set(TESTED) != set(zip(REF["perturbation"].astype(str), REF["day"].astype(str))):
    sys.exit("tested (variant, day) pairs differ from the approach-1 table")
KOCELLS = {(v, d): np.where((DAY == d) & KO & (PERT == v))[0] for v, d in TESTED}
ROW = np.array([TESTED.index(tuple(k.split("|"))) for k in KEYS])


def ols(ko_idx, ctrl_idx):
    """nb6 approach 1 for one profile -> (beta, p) per program"""
    nk, nc = len(ko_idx), len(ctrl_idx)
    idx = np.concatenate([ko_idx, ctrl_idx])
    X = np.column_stack([np.ones(nk + nc), np.r_[np.ones(nk), np.zeros(nc)], TC[idx]])
    Y = UZ[idx]
    coef = np.linalg.lstsq(X, Y, rcond=None)[0]
    dof = nk + nc - 3
    se = np.sqrt(((Y - X @ coef) ** 2).sum(0) / dof * np.linalg.pinv(X.T @ X)[1, 1])
    with np.errstate(divide="ignore", invalid="ignore"):
        p = 2 * stats.t.sf(np.abs(coef[1] / se), dof)
    return coef[1], np.nan_to_num(p, nan=1.0)


def betas(rng=None):
    """beta and p of every tested profile, on all cells or (rng given) on a random FRACTION of the KO and control cells"""
    take = (lambda c: c) if rng is None else (lambda c: rng.choice(c, int(round(FRACTION * len(c))), replace=False))
    ctrl = {d: take(c) for d, c in CTRL.items()}
    B = np.zeros((len(TESTED), len(PROGS))); Pv = np.ones_like(B)
    for i, (v, d) in enumerate(TESTED):
        B[i], Pv[i] = ols(take(KOCELLS[(v, d)]), ctrl[d])
    return B, Pv


# reproduce nb6 on all cells before subsampling anything
Bc, Pc = betas()
tab = REF.set_index(["perturbation", "day", "program"])["beta"]
DBETA = max(abs(Bc[i, j] - tab[(v, d, p)]) for i, (v, d) in enumerate(TESTED) for j, p in enumerate(PROGS))
qc = multipletests(Pc.ravel(), method="fdr_bh")[1].reshape(Pc.shape)
if DBETA > 1e-6 or {f"{v}|{d}" for (v, d), q in zip(TESTED, qc) if (q < ALPHA).any()} != set(KEYS):
    sys.exit(f"approach 1 not reproduced (max |delta beta| = {DBETA:.2e} or a different gated set)")
print(f"approach 1 reproduced: {len(TESTED)} profiles x {len(PROGS)} programs, max |delta beta| = {DBETA:.1e}, "
      f"same {n} gated profiles", flush=True)

# ── subsamples ────────────────────────────────────────────────────────────────────────────────────────────────────
rng = np.random.default_rng(SEED)
LAB = np.zeros((NBOOT, n), int)
KS = np.zeros(NBOOT, int)
t0 = time.perf_counter()
for b in range(NBOOT):
    _, D, Z = tree(np.nan_to_num(betas(rng)[0][ROW], nan=0.0))
    KS[b] = kstar(Z, D)
    LAB[b] = fcluster(Z, KS[b], criterion="maxclust")
KDIST = pd.Series(KS).value_counts().sort_index()
print(f"{NBOOT} subsamples ({FRACTION:.0%} of the cells, k re-chosen) in {time.perf_counter() - t0:.0f} s; k: "
      + ", ".join(f"{k}: {c}" for k, c in KDIST.items()), flush=True)
CO = np.mean([l[:, None] == l[None, :] for l in LAB], axis=0)   # how often two profiles share a cluster

lk = [KEYS[i] for i in ORDER]
pd.DataFrame(CO[np.ix_(ORDER, ORDER)], index=lk, columns=lk).round(4).to_csv(OUT / "coclustering.tsv", sep="\t")
KDIST.rename_axis("k").rename("n_subsamples").to_csv(OUT / "k_distribution.tsv", sep="\t")
pd.DataFrame([dict(nboot=NBOOT, seed=SEED, fraction=FRACTION, k_rule="silhouette", kmax=KMAX, n_profiles=n,
                   n_tested=len(TESTED), max_abs_delta_beta=DBETA)]).to_csv(OUT / "run_info.tsv", sep="\t", index=False)
print("wrote ->", OUT, flush=True)
