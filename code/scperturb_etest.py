#!/usr/bin/env python
"""scPerturb E-test (energy-distance permutation test) per variant, per day.

Per-variant significance for the manuscript: quantifies, per day, whether each variant's transcriptome differs
from the intergenic (NTC) control. Embedding = 50 PCs computed on ALL genes of the dataset
(log-normalized counts); 10^4 label permutations; BH (fdr_bh) FDR correction.

COMPUTE JOB (loads the full MOI==1 object + PCA + pairwise distances). Env: DAY (d4|d6|d9).
Output: output_notebooks/scperturb_etest/etest_{day}.tsv
"""
import os
import numpy as np
import scanpy as sc
import scperturb

DAY = os.environ.get("DAY", "d6")
import os as _osp, sys as _sysp
_sysp.path.insert(0, _osp.path.dirname(_osp.path.abspath(__file__)))
from sc_paths import load_paths as _load_paths
_P = _load_paths()
B = str(_P.output_notebooks)
ADATA = f"{B}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad"
OUT = f"{B}/scperturb_etest"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
MIN_CELLS, RUNS, N_PCS, N_JOBS = 20, 10000, 50, 8

adata = sc.read_h5ad(ADATA)
adata.obs["day"] = adata.obs["day"].astype(str)
adata = adata[adata.obs["day"].isin(DAYS)].copy()
print(f"dataset: {adata.n_obs} cells x {adata.n_vars} genes ({DAYS})", flush=True)

# ── 50 PCs on ALL genes of the dataset (log-normalized counts) ────────────────
adata.X = adata.layers["counts"].copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.pca(adata, n_comps=N_PCS, use_highly_variable=False, svd_solver="arpack")
print(f"PCA: {adata.obsm['X_pca'].shape} (all {adata.n_vars} genes)", flush=True)

# ── per-day E-test vs NTC (drop variants with < MIN_CELLS cells; keep NTC) ─────
sub = adata[adata.obs["day"] == DAY].copy()
sub.obs["perturbation"] = sub.obs["perturbation"].astype(str)
vc = sub.obs["perturbation"].value_counts()
keep = [p for p in vc.index if p == "NTC" or vc[p] >= MIN_CELLS]
sub = sub[sub.obs["perturbation"].isin(keep)].copy()
print(f"{DAY}: {sub.n_obs} cells | {len([p for p in keep if p != 'NTC'])} variants + NTC | "
      f"NTC={int(vc.get('NTC', 0))}", flush=True)

# Seeded permutations: scperturb draws each permutation with np.random inside joblib workers, which a
# global seed does not reach. Each permutation task gets its own seed (SEED + task index, assigned in submission
# order), so the null distribution — and every p-value — is identical between runs.
import sys as _sys, itertools as _it
from joblib import delayed as _delayed
SEED = int(os.environ.get("ETEST_SEED", "0"))
_task = _it.count()


def _run_seeded(f, seed, a, k):
    np.random.seed(seed)
    return f(*a, **k)


def _seeded_delayed(f):
    def make(*a, **k):
        return _delayed(_run_seeded)(f, SEED + next(_task), a, k)
    return make


_sys.modules["scperturb.etest"].delayed = _seeded_delayed
res = scperturb.etest(sub, obs_key="perturbation", obsm_key="X_pca", dist="sqeuclidean",
                      control="NTC", alpha=0.05, runs=RUNS, correction_method="fdr_bh",
                      n_jobs=N_JOBS, verbose=True)
_n = next(_task)                    # every permutation must have gone through the seeded wrapper, or p-values are unseeded
assert _n == RUNS, f"seeded E-test: {_n} of {RUNS} permutations ran through the seeded wrapper"
res.insert(0, "day", DAY)
res.to_csv(f"{OUT}/etest_{DAY}.tsv", sep="\t")
print("WROTE", f"{OUT}/etest_{DAY}.tsv", flush=True)
print(res.sort_values("edist", ascending=False).head(15).to_string(), flush=True)
