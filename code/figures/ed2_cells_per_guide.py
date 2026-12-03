#!/usr/bin/env python
"""Extended Data Fig 2 g: cells per variant pegRNA, ECDF per day (the MOI = 1 cells of the perturbation analysis;
control excluded).

Reads the cells_per_guide_{day}.tsv caches of ed2_qc_extract.py (_qc_cache); writes
<SF3B1_OUT>/<figure folder>/ed2g_cells_per_guide/ed2g_cells_per_guide.pdf (127.7 x 50 mm).

  python code/figures/ed2_cells_per_guide.py
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, plain_log_ticks,
                         DAYCOL, panel_dir)

apply_manuscript_style()

B = output_base()
CACHE = f"{B}/{PANELS_SUBDIR}/_qc_cache"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed2_cells_per_guide')}"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]

fig, ax = plt.subplots(figsize=(127.7 * MM, 50 * MM))
for d in DAYS:
    v = np.sort(pd.read_csv(f"{CACHE}/cells_per_guide_{d}.tsv", sep="\t")["cells"].to_numpy(float))
    y = np.arange(1, len(v) + 1) / len(v)
    ax.step(v, y, where="post", color=DAYCOL[d], lw=0.9, label=f"{d}, median {int(np.median(v))}")
    print(f"  {d}: {len(v)} pegRNAs, median {int(np.median(v))} cells", flush=True)
ax.set_xscale("log")
plain_log_ticks(ax.xaxis)                      # 1,000 not 10^3 (font floor)
ax.set_xlabel("Cells per pegRNA")
ax.set_ylabel("Cumulative fraction of pegRNAs")
ax.set_ylim(0, 1.02)
ax.legend(frameon=False, fontsize=FONT_SIZE, handlelength=1.2, handletextpad=0.5, loc="upper left",
          borderaxespad=0.2)                    # the ECDFs rise bottom-left -> top-right; upper left is empty
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save_pdf(fig, f"{OUT}/ed2_cells_per_guide.pdf")
print("DONE ->", OUT, flush=True)
