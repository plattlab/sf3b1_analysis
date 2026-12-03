#!/usr/bin/env python
"""Extended Data Fig 2 b: % of reads assigned by the cyto mapper, per GEX and pegRNA library and day.

Reads <SF3B1_DATA>/output/{gex,crispr}_{day}/stats/mapping_map.json (field mapped_reads_frac); writes
<SF3B1_OUT>/<figure folder>/ed2b_mapping_rate/ed2b_mapping_rate.pdf (34 x 59.5 mm).

  python code/figures/ed2_mapping_rate.py
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, raw_root, PANELS_SUBDIR, FONT_SIZE, INK
from panel_style import panel_dir

apply_manuscript_style()

ROOT = raw_root()
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('ed2_mapping_rate')}"
os.makedirs(OUT, exist_ok=True)

DAYS = ["d4", "d6", "d9"]
LIBS = [("gex", "GEX", "#606163"), ("crispr", "pegRNA", "#A8A9AA")]   # Fig 1 greys (library, not class / day)


def frac(kind, day):
    with open(f"{ROOT}/output/{kind}_{day}/stats/mapping_map.json") as f:
        return 100.0 * float(json.load(f)["mapped_reads_frac"])


vals = {k: [frac(k, d) for d in DAYS] for k, _, _ in LIBS}

fig, ax = plt.subplots(figsize=(34 * MM, 59.5 * MM))
x = np.arange(len(DAYS))
w = 0.38
for i, (k, lab, col) in enumerate(LIBS):
    bars = ax.bar(x + (i - 0.5) * w, vals[k], w, color=col, label=lab, edgecolor="none")
    for b, v in zip(bars, vals[k]):                # value inside the bar top, rotated (narrow bars)
        ax.text(b.get_x() + b.get_width() / 2, v - 2.0, f"{v:.1f}", ha="center", va="top", rotation=90,
                fontsize=FONT_SIZE, color="white" if i == 0 else INK)

ax.set_xticks(x)
ax.set_xticklabels(DAYS)
ax.set_ylabel("Reads assigned (%)")
ax.set_ylim(0, 100)
ax.set_yticks([0, 25, 50, 75, 100])
ax.margins(x=0.06)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, handlelength=1.0, handletextpad=0.5, borderaxespad=0.0,
          loc="lower center", ncol=2, fontsize=FONT_SIZE, columnspacing=1.2,
          bbox_to_anchor=(0.5, 1.0))          # above the axes, clear of the bars
save_pdf(fig, f"{OUT}/ed2_mapping_rate.pdf")
print("DONE ->", OUT, flush=True)
