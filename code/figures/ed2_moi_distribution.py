#!/usr/bin/env python
"""Extended Data Fig 2 f: assigned pegRNAs per cell (1 ... 6+), as % of the cells with at least one, per day (the
analysis uses the cells with exactly one).

Reads the moi_{day}.tsv caches of ed2_qc_extract.py (_qc_cache); writes
<SF3B1_OUT>/<figure folder>/ed2f_moi_distribution/ed2f_moi_distribution.pdf (60.8 x 47.3 mm).

  python code/figures/ed2_moi_distribution.py
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, DAYCOL, panel_dir

apply_manuscript_style()

B = output_base()
CACHE = f"{B}/{PANELS_SUBDIR}/_qc_cache"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed2_moi_distribution')}"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
MOIS = [1, 2, 3, 4, 5, 6]                         # 6 == "6+"; % of cells with >= 1 assigned pegRNA

frac = {}
for d in DAYS:
    s = pd.read_csv(f"{CACHE}/moi_{d}.tsv", sep="\t").set_index("moi")["cells"]
    s = s.reindex(MOIS, fill_value=0)
    frac[d] = s / s.sum()

fig, ax = plt.subplots(figsize=(60.8 * MM, 47.3 * MM))
x = np.arange(len(MOIS))
w = 0.8 / len(DAYS)
for i, d in enumerate(DAYS):
    ax.bar(x + (i - (len(DAYS) - 1) / 2) * w, 100 * frac[d].values, w,
           color=DAYCOL[d], label=d, edgecolor="none")
ax.set_xticks(x)
ax.set_xticklabels([str(m) if m < 6 else "6+" for m in MOIS])
ax.set_xlabel("Assigned pegRNAs per cell")      # pegRNAs called per cell (MOI is the transduction multiplicity)
ax.set_ylabel("Assigned cells (%)")
ax.legend(frameon=False, fontsize=FONT_SIZE, handlelength=1.0, handletextpad=0.5, loc="upper right")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save_pdf(fig, f"{OUT}/ed2_moi_distribution.pdf")
print("DONE ->", OUT, flush=True)
