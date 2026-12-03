#!/usr/bin/env python
"""Extended Data Fig 2 c-e: distribution of a cell-QC metric before filtering, one line per day, with the QC
cut-offs: c genes per cell, d mitochondrial fraction (%), e counts per cell (log x).

Reads the cellqc_{day}.npz caches of ed2_qc_extract.py (_qc_cache). The ranges QC removes are light-grey bands (left
of the lower cut-off, right of the lowest per-day 5-MAD upper bound) keyed "Removed"; every cut-off inside the shown
range is a 0.6-pt dark-grey dashed line. The per-day cut-offs and the cells they remove go to
ed2_qc_cutoffs_<metric>.tsv for the figure legend (the three per-day upper bounds lie within a few % of each other and
cannot be told apart at panel size).

  python code/figures/ed2_qc_dist.py n_genes | pct_mt | total_counts
  -> <SF3B1_OUT>/<figure folder>/ed2c-e_qc_dist/ed2c-e_qc_dist_<metric>.pdf, ed2_qc_cutoffs_<metric>.tsv
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, DAYCOL,
                         plain_log_ticks, GREY_D, GREY_L, tint, panel_dir)

apply_manuscript_style()
B = output_base()
CACHE = f"{B}/{PANELS_SUBDIR}/_qc_cache"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed2_qc_dist')}"
os.makedirs(OUT, exist_ok=True)
METRIC = sys.argv[1]
SPEC = {   # metric: x label, log x, lower / upper cut-off in the cache, panel width x height (mm)
    "n_genes": ("Genes per cell", False, "min_genes", "genes_upper", (45.9, 60.1)),
    "total_counts": ("Counts per cell", True, "min_counts", "counts_upper", (62.2, 48.2)),
    "pct_mt": ("Mitochondrial fraction (%)", False, None, "mt_max", (60.8, 48.2))}
xlab, logx, lo_key, hi_key, (FW, FH) = SPEC[METRIC]
DAYS = ["d4", "d6", "d9"]
SHADE_COL = tint(GREY_L, 0.5)                          # the removed-range band

data, cuts = {}, {}
for d in DAYS:
    z = np.load(f"{CACHE}/cellqc_{d}.npz")
    data[d] = z[METRIC].astype(float)
    cuts[d] = (float(z[lo_key]) if lo_key else None, float(z[hi_key]))
allv = np.concatenate([v for v in data.values()])
allv = allv[np.isfinite(allv)]
uppers = [c[1] for c in cuts.values()]
reach = max(uppers) * 1.05 if METRIC != "pct_mt" else 0.0    # show the per-day upper cut-offs
if logx:
    lo, hi = np.percentile(allv[allv > 0], [0.2, 99.8])
    edges = np.logspace(np.log10(max(lo, 1)), np.log10(max(hi, reach)), 70)
else:
    lo, hi = 0.0, max(float(np.percentile(allv, 99.8)), reach)
    edges = np.linspace(lo, hi, 70)

fig, ax = plt.subplots(figsize=(FW * MM, FH * MM))
curves = []
for d in DAYS:
    v = data[d][np.isfinite(data[d])]
    h, e = np.histogram(v, bins=edges)
    frac = h / max(1, len(v))                         # fraction of the day's cells per bin
    x = np.sqrt(e[:-1] * e[1:]) if logx else (e[:-1] + e[1:]) / 2
    ax.plot(x, 100 * frac, color=DAYCOL[d], lw=0.9, label=d)
    curves.append((x, 100 * frac))
ymax = ax.get_ylim()[1]
for d in cuts:                                         # the cut-offs inside the shown range
    for c in cuts[d]:
        if c is not None and edges[0] <= c <= edges[-1]:
            ax.axvline(c, color=GREY_D, lw=0.6, ls=(0, (2.5, 1.5)), zorder=0.5)
lo_in = {cuts[d][0] for d in cuts if cuts[d][0] is not None and edges[0] <= cuts[d][0] <= edges[-1]}
hi_in = [cuts[d][1] for d in cuts if edges[0] <= cuts[d][1] <= edges[-1]]
for c in lo_in:                                        # removed: below the lower cut-off ...
    ax.axvspan(edges[0], c, facecolor=SHADE_COL, edgecolor="none", zorder=0)
if hi_in:                                              # ... and above the lowest per-day upper bound
    ax.axvspan(min(hi_in), edges[-1], facecolor=SHADE_COL, edgecolor="none", zorder=0)
pd.DataFrame([dict(metric=METRIC, day=d, lower=cuts[d][0], upper=cuts[d][1],
                   n_cells=len(data[d]), n_below=int((data[d] < cuts[d][0]).sum()) if cuts[d][0] is not None else 0,
                   n_above=int((data[d] > cuts[d][1]).sum())) for d in DAYS]
             ).to_csv(f"{OUT}/ed2_qc_cutoffs_{METRIC}.tsv", sep="\t", index=False)
if logx:
    ax.set_xscale("log")
    plain_log_ticks(ax.xaxis)
else:
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1000 else f"{v:g}"))
ax.set_xlim(edges[0], edges[-1])
ax.set_ylim(0, ymax)
ax.set_xlabel(xlab)
ax.set_ylabel("Cells (%)")
inr = [c for c in uppers if edges[0] <= c <= edges[-1]]
if logx:                                               # counts: the low-count tail (upper left) is empty
    lg_anchor, lg_loc = (0.0, 1.0), "upper left"
elif inr:                                              # top right, the legend's right edge 1.5 mm clear of the band
    xa = ax.transAxes.inverted().transform(ax.transData.transform((min(inr), 0)))[0]
    fig.canvas.draw()
    gap = 1.5 / (ax.get_window_extent().width / fig.dpi * 25.4)
    lg_anchor, lg_loc = (xa - gap, 1.0), "upper right"
else:
    lg_anchor, lg_loc = (1.0, 1.0), "upper right"
handles, labels = ax.get_legend_handles_labels()
if lo_in or hi_in:                                     # the band's key under the day lines (outlined, visible on it)
    handles.append(Patch(facecolor=SHADE_COL, edgecolor=GREY_D, linewidth=0.3)); labels.append("Removed")
leg = ax.legend(handles, labels, frameon=False, fontsize=FONT_SIZE, handlelength=1.2, handletextpad=0.4, loc=lg_loc,
                bbox_to_anchor=lg_anchor, borderaxespad=0.2)
if inr and not logx:                                   # raise the y axis until the legend box clears every curve
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(ax.transAxes.inverted())          # legend box, axes fraction
    x0d, x1d = (ax.transData.inverted().transform(ax.transAxes.transform((f_, 0)))[0] for f_ in (bb.x0, bb.x1))
    peak = max(float(y_[(x_ >= x0d) & (x_ <= x1d)].max(initial=0.0)) for x_, y_ in curves)
    if peak > 0.96 * bb.y0 * ymax:                     # a curve reaches into the legend's band of the axes
        ax.set_ylim(0, peak / (0.96 * bb.y0))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save_pdf(fig, f"{OUT}/ed2_qc_dist_{METRIC}.pdf")
print("DONE ->", OUT, METRIC, {d: len(v) for d, v in data.items()}, flush=True)
