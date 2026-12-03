#!/usr/bin/env python
"""Fig 2c — the program gene scores W as a heatmap: the 15 programs as rows (p1 at the top, named on the left), the
top-50 genes of each program by gene_spectra_score as columns, in blocks (p1's genes ... p15's genes, each block's
program under it); each program's own block is outlined. A gene in two programs' top 50 appears in both blocks. Each
row is divided by the program's top-50 cut-off (the score of its 50th gene), so 1 = the cut-off; the colour scale
saturates at 2. Figure 79.5 x 50 mm; the heatmap takes what the names and the colour bar leave.
Reads the cNMF run's spectra_scores.k_15.dt_0_35.tsv.

  python fig2_W_blocks.py   -> <figure folder>/fig2c_W_blocks/fig2c_W_blocks_rows_cut_top50_79.5x50mm.pdf
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, cnmf_base, output_base, PANELS_SUBDIR, panel_dir,
                         PROGRAM_LABEL)
from panel_style import FONT_SIZE, INK
from panel_style import pname, CMAP_CONTENT

apply_manuscript_style()
CN = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
NTOP = 50                                             # genes per program
FW_MM, FH_MM = 79.5, 50.0                             # figure size
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2_W_blocks')}"
os.makedirs(OUT, exist_ok=True)

W = pd.read_csv(f"{CN}/spectra_scores.k_15.dt_0_35.tsv", sep="\t", index_col=0)    # program_N x genes
W.index = [int(str(i).replace("program_", "")) for i in W.index]
K = len(W)
order = list(range(15))                               # p1 .. p15, top to bottom

top = {p: W.loc[p].sort_values(ascending=False).head(NTOP).index.tolist() for p in order}
rows = [g for p in order for g in top[p]]
M = W.loc[order, rows].T.values                       # genes (rows, blocks in order) x programs (cols, same order)
cut = np.array([W.loc[p].sort_values(ascending=False).iloc[NTOP - 1] for p in order])
M = M / cut[None, :]                                  # ÷ each program's top-NTOP cut-off (its NTOP-th score)
vmin, vmax, clab, ticks = 0.0, 2.0, f"Score ÷ rank-{NTOP} score", [0, 1, 2]
nr, nc = M.shape
shared = len(rows) - len(set(rows))
print(f"{nr} gene rows x {nc} programs; {shared} gene(s) in two programs' top {NTOP}", flush=True)

# programs as rows, named to the left ("p7 · G2/M mitosis"); colour bar under the names
FW, FH = FW_MM * MM, FH_MM * MM
labels = [f"{pname(p)} · {PROGRAM_LABEL[p]}" for p in order]
_f = plt.figure(); _r = _f.canvas.get_renderer()
LW = max(_f.text(0, 0, t, fontsize=FONT_SIZE).get_window_extent(_r).width for t in labels) / _f.dpi
plt.close(_f)
LM, RM, TM, BM = LW + 1.2 * MM, 0.3 * MM, 0.3 * MM, 9.0 * MM
fig = plt.figure(figsize=(FW, FH))
ax = fig.add_axes([LM / FW, BM / FH, (FW - LM - RM) / FW, (FH - BM - TM) / FH])
im = ax.imshow(M.T, cmap=CMAP_CONTENT, vmin=vmin, vmax=vmax, aspect="auto", interpolation="nearest")
ax.set_yticks(range(K)); ax.set_yticklabels(labels, fontsize=FONT_SIZE)
ax.set_xticks([j * NTOP + (NTOP - 1) / 2 for j in range(K)])
ax.set_xticklabels([pname(p) for p in order], fontsize=FONT_SIZE, rotation=90)
ax.tick_params(length=0, pad=1.0)
for sp in ax.spines.values():
    sp.set_visible(True); sp.set_edgecolor("#606163"); sp.set_linewidth(0.4)
for j in range(K):                                    # program j x its own genes = the diagonal block
    ax.add_patch(Rectangle((j * NTOP - 0.5, j - 0.5), NTOP, 1, fill=False, edgecolor=INK, linewidth=0.75,
                           zorder=5))
fig.text((LM + (FW - LM - RM) / 2) / FW, 0.3 * MM / FH, f"Top {NTOP} genes per program", ha="center",
         va="bottom", fontsize=FONT_SIZE)
cbw = min(16 * MM, LW - 1.0 * MM)                     # colour bar under the names: label above, ticks below
cax = fig.add_axes([(LM - 1.2 * MM - cbw) / FW, 3.2 * MM / FH, cbw / FW, 1.4 * MM / FH])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=ticks, format="%g")
cb.ax.tick_params(labelsize=FONT_SIZE, width=0.4, length=1.5, pad=1)
cb.outline.set_linewidth(0.3)
fig.text((LM - 1.2 * MM) / FW, 5.3 * MM / FH, clab, ha="right", va="bottom", fontsize=FONT_SIZE)
print(f"names {LW / MM:.1f} mm, heatmap {(FW - LM - RM) / MM:.1f} x {(FH - BM - TM) / MM:.1f} mm "
      f"(row {(FH - BM - TM) / MM / K:.2f} mm)", flush=True)
save_pdf(fig, f"{OUT}/fig2_W_blocks_rows_cut_top{NTOP}_{FW_MM:g}x{FH_MM:g}mm.pdf")
print("DONE ->", OUT, flush=True)
