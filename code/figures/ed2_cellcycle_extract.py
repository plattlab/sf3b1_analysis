#!/usr/bin/env python
"""Extended Data Fig 3 f: cell-cycle phase fractions per variant and of the control, per day (a compute job: reads
the obs of nb3's h5ad).

Writes <SF3B1_OUT>/<figure folder>/_qc_cache/cellcycle_phase_fractions.tsv (group, day, phase, fraction, n): the
G1 / S / G2M fractions of each variant's mixscape-KO cells (variants with >= MIN_CELLS of them) and of all control
(NTC) cells ('intergenic'), for ed2_cellcycle_composition.py.

  python code/figures/ed2_cellcycle_extract.py        (slurm/submit_figures.sh, prep stage)
"""
import os
import sys

import pandas as pd
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import output_base, PANELS_SUBDIR

B = output_base()
OUT = f"{B}/{PANELS_SUBDIR}/_qc_cache"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
MIN_CELLS = 10

obs = sc.read_h5ad(f"{B}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad",
                   backed="r").obs.copy()
obs["day"] = obs["day"].astype(str)
obs["pert"] = obs["perturbation"].astype(str)

phase_col = next((c for c in ["phase", "cell_cycle_phase"]
                  if c in obs.columns and set(obs[c].astype(str).unique()) & {"G1", "S", "G2M"}), None)
if phase_col is None:
    raise SystemExit(f"no G1/S/G2M phase column found in {list(obs.columns)}")
print("phase column:", phase_col, flush=True)
obs["phase"] = obs[phase_col].astype(str)
is_ko = obs["mixscape_class_global"].astype(str).values == "KO"

rows = []


def frac(sub, group, day):
    n = len(sub)
    if n < MIN_CELLS:
        return
    vc = sub["phase"].value_counts()
    for ph in ["G1", "S", "G2M"]:
        rows.append(dict(group=group, day=day, phase=ph, fraction=vc.get(ph, 0) / n, n=n))


for day in DAYS:
    dmask = (obs["day"] == day).values
    dsub = obs[dmask]
    ko_sub = obs[dmask & is_ko]
    frac(dsub[dsub["pert"] == "NTC"], "intergenic", day)          # control: all control cells
    for v in sorted(v for v in dsub["pert"].unique() if v != "NTC"):
        frac(ko_sub[ko_sub["pert"] == v], v, day)                    # variant: its mixscape-KO cells

out = pd.DataFrame(rows)
out.to_csv(f"{OUT}/cellcycle_phase_fractions.tsv", sep="\t", index=False)
print(f"  {out['group'].nunique()} groups", flush=True)
print("wrote ->", f"{OUT}/cellcycle_phase_fractions.tsv", flush=True)
