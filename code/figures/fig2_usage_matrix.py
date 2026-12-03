#!/usr/bin/env python
"""Extended Data Fig 3 e — per-cell program usage (cNMF H): the 15 programs x single KO cells, grouped by variant.

Rows = programs p1 -> p15, columns = the Mixscape KO cells of each variant (variants by residue position) after the
control cells, at most 200 cells per variant (seeded draw), d4 -> d6 -> d9 within a variant and, within a (variant,
day) block, the cells ordered by clustering their per-program z-scored usage profiles (correlation distance, average
linkage, optimal leaf order). Colour = usage (proportion; columns sum to 1) from 0 to its 99th percentile. A
cell-cycle phase strip above, a day band and the variant names under the heatmap; colour bar, phase and day keys on
the right. Output: ed3e_usage_matrix/ed3e_usage_matrix_raw_ko_ed.pdf, 180 mm wide (ED3 row).
Reads the usage TSV + the cells' obs (backed='r', no expression matrix):
  python code/figures/fig2_usage_matrix.py      (SF3B1_PANELS_SUBDIR = the figure folder)
"""
import os
import sys
import zlib
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import to_rgb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, cnmf_base, PANELS_SUBDIR, panel_dir,
                         pname, prog_order, order_variants, spread, CMAP_CONTENT, PHASECOL, DAYCOL, FONT_SIZE, INK,
                         disp)

apply_manuscript_style()
CN = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
ADATA = f"{output_base()}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad"
CAP = 200                                                      # cells per variant (and of the control)


def _rng(key):
    """Per-group generator (seed 0 + the group's name): a group's sampled cells do not depend on which groups were drawn
    before it."""
    return np.random.default_rng([0, zlib.crc32(str(key).encode())])


OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2_usage_matrix')}"
os.makedirs(OUT, exist_ok=True)
FS = FONT_SIZE
PORDER = prog_order()                                          # p1 .. p15

usage = pd.read_csv(f"{CN}/usage.k_15.dt_0_35.tsv", sep="\t", index_col=0)
obs = sc.read_h5ad(ADATA, backed="r").obs.copy()
common = obs.index.intersection(usage.index)
obs, usage = obs.loc[common], usage.loc[common]
obs = obs[obs["day"].astype(str).isin(["d4", "d6", "d9"])]
usage = usage.loc[obs.index]
Uz = (usage - usage.mean()) / usage.std(ddof=0)                 # per-program z: the within-block cell clustering
U = usage
cmap, vmin, vmax = CMAP_CONTENT, 0.0, float(np.nanpercentile(usage.values, 99))   # program-content scale

ntc = obs["perturbation_type"].astype(str) == "NTC"
pop = obs["mixscape_class_global"].astype(str) == "KO"
variants = order_variants(obs.loc[pop, "perturbation"].astype(str).unique())     # by residue position


def block_order(ids):
    """Cells of one (variant, day) block ordered by clustering their per-program z-scored 15-program usage profiles
    (correlation distance, average linkage, optimal leaf order)."""
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import pdist
    ids = list(ids)
    if len(ids) < 3:
        return ids
    d = np.nan_to_num(pdist(Uz.loc[ids].values, metric="correlation"), nan=1.0)   # constant profile -> max distance
    if not np.any(d > 0):
        return ids
    return [ids[i] for i in leaves_list(linkage(d, method="average", optimal_ordering=True))]


DAYSEP = []                                                    # within-variant day boundaries (thin separators)


def cap(mask, key):
    """At most CAP cells of a group (seeded draw), d4 -> d6 -> d9, each day's cells in block_order."""
    idx = list(mask)
    if len(idx) > CAP:
        idx = list(_rng(key).choice(idx, CAP, replace=False))
    sobs, out = obs.loc[idx], []
    for d in ["d4", "d6", "d9"]:
        blk = block_order(sobs.index[sobs["day"].astype(str) == d])
        if blk and out:
            DAYSEP.append(len(out))                            # offset within this variant; made global below
        out += blk
    return out


cols, spans, order = [], {}, []
_n0 = len(DAYSEP); ntc_idx = cap(obs.index[ntc], "NTC"); DAYSEP[_n0:] = [len(cols) + x for x in DAYSEP[_n0:]]
cols += ntc_idx; spans["NTC"] = (0, len(cols)); order.append("NTC")
for v in variants:
    _n0 = len(DAYSEP); idx = cap(obs.index[pop & (obs["perturbation"].astype(str) == v)], v)
    DAYSEP[_n0:] = [len(cols) + x for x in DAYSEP[_n0:]]
    if not idx:
        continue
    s = len(cols); cols += idx; spans[v] = (s, len(cols)); order.append(v)
rows = [f"program_{p}" for p in PORDER]
M = U.loc[cols, rows].T.values                                 # 15 programs × cells
coldays = obs.loc[cols, "day"].astype(str).values
ng, nc = 15, len(cols)
print(f"raw/ko: {nc} cells × 15 programs", flush=True)

ch = 2.2 * MM                                                  # row height
LEFT, RIGHT = 9 * MM, 11 * MM                                  # RIGHT as the W panel (ED3 d): heatmaps end level
BAND_GAP, BAND_H, LAB_TOP = 0.4 * MM, 1.5 * MM, 2.9 * MM       # day band under the columns; label tops 2.9 mm down
TOP = BAND_GAP + BAND_H + 0.6 * MM                             # cell-cycle phase strip on top
_f = plt.figure(); _r = _f.canvas.get_renderer()               # widest rendered variant name, rotated -> bottom margin
BOT = LAB_TOP + max(_f.text(0, 0, disp(v), fontsize=FS).get_window_extent(_r).width
                    for v in ["NTC"] + variants) / _f.dpi + 0.8 * MM
plt.close(_f)
pw, ph = 180 * MM - LEFT - RIGHT, ng * ch                      # the whole panel 180 mm wide
fw, fh = LEFT + pw + RIGHT, BOT + ph + TOP
fig = plt.figure(figsize=(fw, fh))
ax = fig.add_axes([LEFT / fw, BOT / fh, pw / fw, ph / fh])
im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto", interpolation="nearest")
ax.set_yticks([]); ax.set_xticks([])
yt = ax.get_yaxis_transform()
for r, p in enumerate(PORDER):
    ax.text(-0.006, r, pname(p), transform=yt, ha="right", va="center", fontsize=FS, clip_on=False)
    if r > 0:
        ax.axhline(r - 0.5, color="white", lw=0.6)
for v, (s, e) in spans.items():
    if s > 0:
        ax.axvline(s - 0.5, color="white", lw=0.8)                # clear vertical line between variants
for sp in ax.spines.values():
    sp.set_edgecolor("#A8A9AA"); sp.set_linewidth(0.4)

xt = ax.get_xaxis_transform()                                  # x: cells, y: axes fraction (1 mm = 1 / (ph / MM))
mmy = 1.0 / (ph / MM)
band = fig.add_axes([LEFT / fw, (BOT - BAND_GAP - BAND_H) / fh, pw / fw, BAND_H / fh])
band.imshow(np.array([to_rgb(DAYCOL[d]) for d in coldays]).reshape(1, nc, 3), aspect="auto",
            interpolation="nearest")
band.set_xticks([]); band.set_yticks([])
for sp in band.spines.values():
    sp.set_visible(False)
for _v, (_s, _e) in spans.items():
    if _s > 0:
        band.axvline(_s - 0.5, color="white", lw=0.8)
PHC = PHASECOL                                                 # cell-cycle phase colours (as ED3 f)
phase = obs.loc[cols, "cell_cycle_phase"].astype(str).values
top_s = fig.add_axes([LEFT / fw, (BOT + ph + BAND_GAP) / fh, pw / fw, BAND_H / fh])
top_s.imshow(np.array([to_rgb(PHC.get(v, "#D6D7D7")) for v in phase]).reshape(1, nc, 3), aspect="auto",
             interpolation="nearest")
top_s.set_xticks([]); top_s.set_yticks([])
for sp in top_s.spines.values():
    sp.set_visible(False)
for _v, (_s, _e) in spans.items():
    if _s > 0:
        top_s.axvline(_s - 0.5, color="white", lw=0.8)
for _x in DAYSEP:                                              # thin day boundaries within each variant
    for _a in (ax, top_s, band):
        _a.axvline(_x - 0.5, color="white", lw=0.3, alpha=0.9)
top_s.text(-0.004, 0.5, "Phase", transform=top_s.transAxes, ha="right", va="center", fontsize=FS, clip_on=False)
print("phase counts:", pd.Series(phase).value_counts().to_dict(), flush=True)
# variant names rotated under the band, centred on their block; de-overlapped >= 2.7 mm, a thin leader only where
# a name had to move off its block centre
cpm = nc / (pw / MM)                                           # cells per mm
cen = np.array([(spans[n][0] + spans[n][1]) / 2 for n in order])
gap_c, lo_c, hi_c = 2.7 * cpm, 1.3 * cpm, nc - 1.3 * cpm
lx = spread(cen, gap_c)
for i in range(len(lx) - 1, -1, -1):                           # keep inside the panel, moving only the names
    lx[i] = min(lx[i], hi_c if i == len(lx) - 1 else lx[i + 1] - gap_c)   # chained to an edge
for i in range(len(lx)):
    lx[i] = max(lx[i], lo_c if i == 0 else lx[i - 1] + gap_c)
yb = -(BAND_GAP + BAND_H) / MM * mmy                           # band bottom
for name, c, x_ in zip(order, cen, lx):
    if abs(x_ - c) > 0.3 * cpm:
        ax.plot([c, c, x_, x_], [yb - 0.15 * mmy, yb - 0.35 * mmy, -(LAB_TOP / MM - 0.3) * mmy,
                                 -(LAB_TOP / MM - 0.1) * mmy],
                transform=xt, color=INK, lw=0.3, clip_on=False, solid_capstyle="butt")
    ax.text(x_, -(LAB_TOP / MM) * mmy, disp(name), transform=xt, rotation=90, ha="center", va="top", fontsize=FS,
            color=INK)
# right column: colour bar (max above, min below, rotated label), phase key and day key under it
_f = lambda v: f"{v:.2g}"
cx = LEFT + pw + 3.6 * MM                                      # max/min labels (~4.4 mm wide) clear the heatmap
cbh = min(ph * 0.33, 12 * MM)
cy = BOT + ph - 2.6 * MM - cbh
cax = fig.add_axes([(cx - 0.8 * MM) / fw, cy / fh, 1.6 * MM / fw, cbh / fh])
cb = fig.colorbar(im, cax=cax, ticks=[]); cb.outline.set_linewidth(0.3)
fig.text(cx / fw, (cy + cbh + 0.5 * MM) / fh, _f(vmax), ha="center", va="bottom", fontsize=FS)
fig.text(cx / fw, (cy - 0.5 * MM) / fh, _f(vmin), ha="center", va="top", fontsize=FS)
fig.text((cx + 1.4 * MM) / fw, (cy + cbh / 2) / fh, "Usage", rotation=90, ha="left", va="center", fontsize=FS)
ky, kx = cy - 4.0 * MM, LEFT + pw + 1.6 * MM                   # phase key, then day key
for lab, col in [(k_, PHC[k_]) for k_ in PHC] + [(None, None)] + [(d, DAYCOL[d]) for d in ["d4", "d6", "d9"]]:
    if lab is None:
        ky -= 1.2 * MM
        continue
    fig.patches.append(Rectangle((kx / fw, (ky - 1.8 * MM) / fh), 1.6 * MM / fw, 1.8 * MM / fh,
                                 transform=fig.transFigure, facecolor=col, edgecolor="none"))
    fig.text((kx + 2.2 * MM) / fw, (ky - 0.9 * MM) / fh, lab, ha="left", va="center", fontsize=FS)
    ky -= 2.4 * MM
save_pdf(fig, f"{OUT}/fig2_usage_matrix_raw_ko_ed.pdf", exact=True)
print("DONE ->", OUT, flush=True)
