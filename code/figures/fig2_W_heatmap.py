#!/usr/bin/env python
"""Extended Data Fig 3 d — the top genes of each cNMF program (W): programs (rows) x genes (columns).

The top 50 genes of every program by gene_spectra_score (the cNMF score matrix; spectra_scores.k_15.dt_0_35.tsv),
columns grouped into one block per program (blocks in program order, genes ranked within a block, a gene shown once:
in the block of the first program that has it), rows p1 -> p15 labelled 'p7 · <abbreviated annotation>'
(panel_style.PROGRAM_LABEL). Colour = the score itself on the program-content scale from 0 to its 98th percentile
(the few, small negative scores show as 0). Each block's program under it, a narrow vertical colour bar on the right.
Output: ed3d_W_heatmap/ed3d_W_heatmap_score_noz_top50_short.pdf, 177.5 mm wide (ED3 row). Reads small TSVs:
  python code/figures/fig2_W_heatmap.py      (SF3B1_PANELS_SUBDIR = the figure folder)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, cnmf_base, output_base, PANELS_SUBDIR, panel_dir,
                         PROGRAM_LABEL, FONT_SIZE, pname, CMAP_CONTENT)

apply_manuscript_style()
CN = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
NTOP = 50
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2_W_heatmap')}"
os.makedirs(OUT, exist_ok=True)

W = pd.read_csv(f"{CN}/spectra_scores.k_15.dt_0_35.tsv", sep="\t", index_col=0)   # program_N × genes
W.index = [str(i).replace("program_", "") for i in W.index]    # -> "0".."14"
progs = [str(i) for i in range(15)]                            # p1 .. p15, top to bottom
W = W.loc[progs]
top = {p: W.loc[p].sort_values(ascending=False).head(NTOP).index.tolist() for p in progs}

# display: programs (rows) × genes (cols, grouped by program)
genes_o, gblock = [], []
for p in progs:
    for g in top[p]:
        if g not in genes_o:
            genes_o.append(g); gblock.append(p)
M = W.loc[progs, genes_o]                                      # programs × genes
vmax = float(np.nanpercentile(np.abs(M.values), 98.0))        # program-content scale from 0
vmin = 0.0

npg, ng = len(progs), len(genes_o)
ch = 2.5 * MM                                                  # row height
labels = [f"{pname(int(p))} · {PROGRAM_LABEL[int(p)]}" for p in progs]
RIGHT, TOP, BOT = 11 * MM, 0.6 * MM, 7.0 * MM
_f = plt.figure(); _r = _f.canvas.get_renderer()               # left margin = the longest rendered label + tick pad
LEFT = max(_f.text(0, 0, s, fontsize=FONT_SIZE).get_window_extent(_r).width for s in labels) / _f.dpi + 1.5 * MM
plt.close(_f)
cw = (177.5 * MM - LEFT - RIGHT) / ng                          # the whole panel 177.5 mm wide
pw, ph = ng * cw, npg * ch
fw, fh = LEFT + pw + RIGHT, BOT + ph + TOP
fig = plt.figure(figsize=(fw, fh))
ax = fig.add_axes([LEFT / fw, BOT / fh, pw / fw, ph / fh])
im = ax.imshow(M.values, cmap=CMAP_CONTENT, vmin=vmin, vmax=vmax, aspect="auto", interpolation="nearest")
ax.set_yticks(range(npg))
ax.set_yticklabels(labels, fontsize=FONT_SIZE)
_b = [i for i in range(ng) if i == 0 or gblock[i] != gblock[i - 1]] + [ng]   # each block's program under it
ax.set_xticks([(a + b - 1) / 2 for a, b in zip(_b[:-1], _b[1:])])
ax.set_xticklabels([pname(int(gblock[a])) for a in _b[:-1]], fontsize=FONT_SIZE)
ax.tick_params(axis="x", pad=1.0)
ax.set_xlabel(f"Top {NTOP} genes per program", labelpad=1.5)
# white separators between each program's gene block
for i in range(1, ng):
    if gblock[i] != gblock[i - 1]:
        ax.axvline(i - 0.5, color="white", lw=0.6)
ax.tick_params(length=0)
for sp in ax.spines.values():
    sp.set_edgecolor("#A8A9AA"); sp.set_linewidth(0.4)
# narrow vertical colour bar: max above, min below, rotated label
_f = lambda v: f"{v:.2g}".replace("-", "−")
cx, cbh = LEFT + pw + 5.2 * MM, min(ph * 0.6, 20 * MM)        # clear of the heatmap: the end labels are ~8 mm wide
cy = BOT + ph - 3.0 * MM - cbh
cax = fig.add_axes([(cx - 0.8 * MM) / fw, cy / fh, 1.6 * MM / fw, cbh / fh])
cb = fig.colorbar(im, cax=cax, ticks=[])
fig.text(cx / fw, (cy + cbh + 0.5 * MM) / fh, _f(vmax), ha="center", va="bottom", fontsize=FONT_SIZE)
fig.text(cx / fw, (cy - 0.5 * MM) / fh, _f(vmin), ha="center", va="top", fontsize=FONT_SIZE)
fig.text((cx + 1.4 * MM) / fw, (cy + cbh / 2) / fh, "Score", rotation=90, ha="left", va="center",
         fontsize=FONT_SIZE)
save_pdf(fig, f"{OUT}/fig2_W_heatmap_score_noz_top50_short.pdf", exact=True)
print("DONE ->", OUT, flush=True)
