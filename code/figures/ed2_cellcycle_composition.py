#!/usr/bin/env python
"""Extended Data Fig 3 f: cell-cycle phase composition (stacked G1 / S / G2M fractions) of each variant's
mixscape-KO cells and of the control, d4 | d6 | d9 side by side.

Reads _qc_cache/cellcycle_phase_fractions.tsv (ed2_cellcycle_extract.py); writes
<SF3B1_OUT>/<figure folder>/ed3f_cellcycle_composition/ed3f_cellcycle_composition_ko_3up.pdf (176.5 x 53.6 mm).
Variants by residue position, the control first. Panel widths are proportional to the number of bars (one bar pitch
for all days, so the rotated variant labels never crowd); each day is headed by a strip in its day colour; the phase
key sits on one line at the top right.

  python code/figures/ed2_cellcycle_composition.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, INK, disp,
                         PHASECOL, DAYCOL, on_color, panel_dir)

apply_manuscript_style()

B = output_base()
CACHE = f"{B}/{PANELS_SUBDIR}/_qc_cache"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed2_cellcycle_composition')}"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
PHASES = ["G1", "S", "G2M"]
W3, H3 = 176.5, 53.6                                         # figure size, mm


def pos(v):
    if v == "intergenic":
        return -1                                   # control first
    m = re.search(r"(\d+)", v)
    return int(m.group(1)) if m else 10 ** 9


df = pd.read_csv(f"{CACHE}/cellcycle_phase_fractions.tsv", sep="\t")
piv = {}
for day in DAYS:
    d = df[df["day"] == day]
    p_ = d.pivot_table(index="group", columns="phase", values="fraction").reindex(columns=PHASES).fillna(0)
    piv[day] = p_.loc[sorted(p_.index, key=lambda v: (pos(v), v))]
days = [d for d in DAYS if len(piv[d])]
fig, axes = plt.subplots(1, len(days), figsize=(W3 * MM, H3 * MM), sharey=True,
                         gridspec_kw={"wspace": 0.06, "width_ratios": [len(piv[d]) + 0.4 for d in days]})
_L, _R, _B, _T = 10.0, 0.5, 14.5, 8.0                   # mm: y label | right | rotated variant labels | strip + key
fig.subplots_adjust(left=_L / W3, right=1 - _R / W3, bottom=_B / H3, top=1 - _T / H3)
for k, day in enumerate(days):
    ax, pv = axes[k], piv[day]
    order, n = list(pv.index), len(pv)
    x = np.arange(n)
    bottom = np.zeros(n)
    for ph in PHASES:
        ax.bar(x, pv[ph].values, bottom=bottom, width=0.82, color=PHASECOL[ph], label=ph,
               edgecolor="white", linewidth=0.2)
        bottom += pv[ph].values
    if "intergenic" in order:
        ax.axvline(order.index("intergenic") + 0.5, color=INK, lw=0.5)
    ax.set_xticks(x); ax.set_xticklabels([disp(v) for v in order], rotation=90, fontsize=FONT_SIZE)
    ax.set_xlim(-0.6, n - 0.4 + 0.4); ax.set_ylim(0, 1)
    ax.tick_params(axis="x", length=0, pad=1.5)
    strip = ax.inset_axes([0, 1.02, 1, 0.075])           # day strip in the day colour
    strip.set_facecolor(DAYCOL[day]); strip.set_xticks([]); strip.set_yticks([])
    for s_ in strip.spines.values():
        s_.set_visible(False)
    strip.text(0.5, 0.5, day, ha="center", va="center", fontsize=FONT_SIZE, color=on_color(DAYCOL[day]),
               transform=strip.transAxes)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if k == 0:
        ax.set_ylabel("Fraction of cells")
    else:
        ax.tick_params(axis="y", left=False, labelleft=False)
        ax.spines["left"].set_visible(False)
axes[-1].legend(frameon=False, fontsize=FONT_SIZE, ncol=3, handlelength=0.9, handletextpad=0.3,
                columnspacing=0.8, loc="lower right", bbox_to_anchor=(1.0, 1.10), borderaxespad=0.0)
save_pdf(fig, f"{OUT}/ed2_cellcycle_composition_ko_3up.pdf")
print("DONE ->", OUT, flush=True)
