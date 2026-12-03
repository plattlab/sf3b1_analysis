#!/usr/bin/env python
"""Extended Data Fig 3 a — cNMF k selection: stability of the consensus solution vs the number of programs k.

Re-plots cNMF's k-selection diagnostic as an editable vector panel from the saved stats
(cnmf.k_selection_stats.df.npz of the reused factorization); the chosen k = 15 is marked.
Output: ed3a_kselection/ed3a_kselection_stability.pdf (58 x 55.5 mm, on the ED3 row grid). Tiny npz read:
  python code/figures/ed3_kselection.py      (SF3B1_PANELS_SUBDIR = the figure folder)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, cnmf_base, PANELS_SUBDIR, panel_dir,
                         ax_mm, FONT_SIZE, INK)

apply_manuscript_style()

B = output_base()
NPZ = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf/cnmf.k_selection_stats.df.npz"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed3_kselection')}"
os.makedirs(OUT, exist_ok=True)
K_CHOSEN = 15

with np.load(NPZ, allow_pickle=True) as f:
    df = pd.DataFrame(**{k: f[k] for k in f.files})
if "k" in df.columns:
    df = df.set_index("k")
df = df.apply(pd.to_numeric, errors="coerce")
df.index = pd.to_numeric(df.index, errors="coerce")
df = df.sort_index()
print("k-selection columns:", list(df.columns), "| k grid:", list(df.index), flush=True)


def pick(*subs):
    for c in df.columns:
        if any(s in str(c).lower() for s in subs):
            return c
    return None


stab_col = pick("stab", "silhou")
ks = df.index.values

fig = plt.figure(figsize=(58 * MM, 55.5 * MM))
axL = ax_mm(fig, "11,11,45,43")                           # axes at 'L,B,W,H' mm on the ED3 row grid
if stab_col is not None:
    axL.plot(ks, df[stab_col].values, "-o", color=INK, ms=2.6, lw=0.75)
axL.set_ylabel("Stability")
axL.tick_params(axis="y", color=INK, labelcolor=INK)
axL.set_xlabel("Number of programs (k)")

axL.axvline(K_CHOSEN, color="#231F20", lw=0.5, ls="--", zorder=0)
axL.annotate(f"k = {K_CHOSEN}", xy=(K_CHOSEN, axL.get_ylim()[1]), xytext=(2, -1),
             textcoords="offset points", ha="left", va="top", fontsize=FONT_SIZE, color="#231F20")
axL.set_xticks([k for k in ks if k in (2, 10, 20, 30, 40, 50, 60)])     # k = 15 is annotated (no 10/15 crowding)
axL.spines["top"].set_visible(False)
axL.spines["right"].set_visible(False)
save_pdf(fig, f"{OUT}/ed3_kselection_stability.pdf", exact=True)
print("DONE ->", OUT, flush=True)
