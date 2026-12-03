#!/usr/bin/env python
"""Extended Data Fig 2 c-g: small per-day caches for the QC and guide panels (a compute job: reads two h5ads).

Writes to <SF3B1_OUT>/<figure folder>/_qc_cache/:
  cellqc_{day}.npz           total_counts, n_genes_by_counts, pct_counts_mt of every cell BEFORE QC filtering (the cyto
                             count matrix), with the QC cut-offs of nb1: minimum counts / genes, the 5-MAD upper
                             bounds, the maximum mitochondrial %                       -> ed2_qc_dist.py (ED2 c-e)
  moi_{day}.tsv              cells by number of assigned pegRNAs (6 = 6 or more), the cells kept by QC (nb1)
                                                                                       -> ed2_moi_distribution.py (ED2 f)
  cells_per_guide_{day}.tsv  cells per variant pegRNA among the MOI = 1 cells (nb3)   -> ed2_cells_per_guide.py (ED2 g)

  python code/figures/ed2_qc_extract.py        (slurm/submit_figures.sh, prep stage)
"""
import os
import sys

import numpy as np
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import output_base, raw_root, PANELS_SUBDIR

ROOT = raw_root()
B = output_base()
OUT = f"{B}/{PANELS_SUBDIR}/_qc_cache"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]

# the QC thresholds of nb1: hard floors + 5-MAD upper bounds + mitochondrial maximum
MIN_COUNTS, MIN_GENES, MT_MAX, MAD_N = 3000, 2000, 20, 5


def mad_upper(x):
    med = np.median(x)
    mad = np.median(np.abs(x - med))
    return med + MAD_N * 1.4826 * mad     # scaled MAD (scanpy convention)


# cell-QC metrics per day, BEFORE filtering
for day in DAYS:
    a = sc.read_h5ad(f"{ROOT}/output/gex_{day}/counts/output.filt.h5ad")
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    tc = a.obs["total_counts"].to_numpy(float)
    ng = a.obs["n_genes_by_counts"].to_numpy(float)
    mt = a.obs["pct_counts_mt"].to_numpy(float)
    np.savez_compressed(f"{OUT}/cellqc_{day}.npz", total_counts=tc, n_genes=ng, pct_mt=mt,
                        counts_upper=mad_upper(tc), genes_upper=mad_upper(ng),
                        min_counts=MIN_COUNTS, min_genes=MIN_GENES, mt_max=MT_MAX)
    print(f"  cellqc BEFORE {day}: {len(tc)} cells", flush=True)

# assigned pegRNAs per cell, the cells kept by QC
obs = sc.read_h5ad(f"{B}/1_QC_processing/combined/combined_qc_processed.h5ad", backed="r").obs.copy()
obs["day"] = obs["day"].astype(str)
for day in DAYS:
    sub = obs[obs["day"] == day]
    vc = sub["n_assigned_guides"].astype(int).clip(upper=6).value_counts().sort_index()
    vc.rename_axis("moi").rename("cells").to_csv(f"{OUT}/moi_{day}.tsv", sep="\t")
    print(f"  assigned pegRNAs {day}: {len(sub)} cells", flush=True)

# cells per variant pegRNA (MOI = 1 cells)
obs = sc.read_h5ad(f"{B}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad",
                   backed="r").obs
for day in DAYS:
    sub = obs[obs["day"].astype(str) == day]
    vc = sub["perturbation"].astype(str).value_counts()
    vc = vc[~vc.index.isin(["NTC", "nan"])]        # variant pegRNAs only
    vc.rename_axis("variant").rename("cells").to_csv(f"{OUT}/cells_per_guide_{day}.tsv", sep="\t")
    print(f"  cells/guide {day}: {len(vc)} guides", flush=True)

print("DONE ->", OUT, flush=True)
