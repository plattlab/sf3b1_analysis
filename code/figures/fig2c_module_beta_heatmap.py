#!/usr/bin/env python
"""Fig 2d — the variant effects β (program usage of KO cells vs control cells; nb6's approach-1 regression,
approach1_per_day_per_pert.tsv) as a heatmap: programs p1 .. p15 as rows, the (variant, day) profiles of the variants
with at least one significant program as columns (variants by residue position, days within a variant; untested pairs
are dropped). Dots = BH-adjusted p < 0.05 (FDR). Under the columns a day band and each variant's name under a bracket
spanning its days; right of the heatmap the colour bar (clamped at ±3, its ends read "≥3" / "≤−3"), the FDR key and the
day key. Panel width 110 mm (the column width is solved for), rows 2.8 mm.

  python fig2c_module_beta_heatmap.py   -> <figure folder>/fig2d_beta/fig2d_beta_varmajor_pos_gated.pdf
"""
import os
import sys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, BETA_CMAP, BETA_LIM, save_pdf, output_base, PANELS_SUBDIR, panel_dir
from panel_style import FONT_SIZE, INK, DAYCOL, pname, prog_order, order_variants

apply_manuscript_style()

REG = f"{output_base()}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv"
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2c_module_beta_heatmap')}"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
ALPHA = 0.05
PANEL_W = 110 * MM                                     # whole panel width (inches)
ROW_MM = 2.8                                           # row height
MODULE_ORDER = prog_order()                            # p1 .. p15, top to bottom

df = pd.read_csv(REG, sep="\t")
df = df[df["day"].isin(DAYS)].copy()
TESTED = set(zip(df["perturbation"], df["day"]))          # (variant, day) actually tested
SIG_VAR = sorted(df.loc[df["pvalue_adj_bh"] < ALPHA, "perturbation"].unique())


def blocks(cols, key):
    out, s = [], 0
    for i in range(1, len(cols) + 1):
        if i == len(cols) or key(cols[i]) != key(cols[s]):
            out.append((s, i - 1, key(cols[s])))
            s = i
    return out


# columns: the tested (variant, day) pairs of the variants with >= 1 significant program, by residue position
cols = [(v, d) for v in order_variants(SIG_VAR) for d in DAYS if (v, d) in TESTED]
rows = [f"program_{n}" for n in MODULE_ORDER]
bw = df.pivot_table(index="program", columns=["perturbation", "day"], values="beta", aggfunc="mean")
sw = df.pivot_table(index="program", columns=["perturbation", "day"], values="pvalue_adj_bh", aggfunc="mean")
is_sig = lambda s: bool(pd.notna(s) and s < ALPHA)
mat = np.full((len(rows), len(cols)), np.nan)
sig = np.zeros((len(rows), len(cols)), bool)
for ri, r in enumerate(rows):
    for ci, k in enumerate(cols):
        if r in bw.index and k in bw.columns and pd.notna(bw.loc[r, k]):
            mat[ri, ci] = bw.loc[r, k]
            sig[ri, ci] = is_sig(sw.loc[r, k]) if (r in sw.index and k in sw.columns) else False
nrow, ncol = mat.shape
col_d = [k[1] for k in cols]

cw = 3.2 * MM                                          # column width (inches; solved for below)
ch = ROW_MM * MM
RIGHT, TOP, BOT = 9.5 * MM, 0.04, 12.5 * MM

# ── the program numbers left of the heatmap: measure them (inches) so the left margin is clash-free ──
_mf = plt.figure(); _mf.canvas.draw(); _mr = _mf.canvas.get_renderer()


def _tw_in(s):
    t = _mf.text(0, 0, s, fontsize=FONT_SIZE)
    w = t.get_window_extent(_mr).width / _mf.dpi
    t.remove()
    return w                                           # inches


px_in = max((_tw_in(pname(n)) for n in MODULE_ORDER), default=0.0)
plt.close(_mf)


def geometry(cw):
    """(box width, box left edge, left margin) for the column width cw: the pX box (column units, wide enough to hold
    the pX number) ends a 0.6-column gap left of the heatmap (x >= -0.5); the margin fits it."""
    GAP = 0.6
    STRIP_W = px_in / cw + 0.7
    box_left = (-0.5 - GAP) - STRIP_W
    LEFT = max(0.4, -(box_left - 0.5) * cw + 0.06)
    return STRIP_W, box_left, LEFT


for _ in range(6):                                     # fixed panel width: solve for the column width
    LEFT = geometry(cw)[2]
    cw = (PANEL_W - LEFT - RIGHT) / ncol
STRIP_W, box_left, LEFT = geometry(cw)

pw, ph = ncol * cw, nrow * ch
fw, fh = LEFT + pw + RIGHT, BOT + ph + TOP
fig = plt.figure(figsize=(fw, fh))
ax = fig.add_axes([LEFT / fw, BOT / fh, pw / fw, ph / fh])

im = ax.imshow(mat, cmap=BETA_CMAP, vmin=-BETA_LIM, vmax=BETA_LIM, aspect="auto", interpolation="nearest")
ys, xs = np.where(sig)
ax.scatter(xs, ys, s=6, marker=".", color=INK, linewidths=0, zorder=5)
ax.set_xlim(-0.5, ncol - 0.5)
ax.set_ylim(nrow - 0.5, -0.5)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)

for ri, n in enumerate(MODULE_ORDER):                  # program numbers left of the rows
    ax.text(box_left + STRIP_W / 2, ri, pname(n), ha="center", va="center",
            fontsize=FONT_SIZE, color=INK, clip_on=False, zorder=4)

# under the columns: the day band, then each variant's name under a bracket spanning its columns (white gaps between
# variants); column blocks have variable widths since untested pairs are dropped
for ci in range(ncol):
    ax.add_patch(Rectangle((ci - 0.5, nrow - 0.5 + 0.4 * MM / ch), 1.0, 1.5 * MM / ch,
                           facecolor=DAYCOL[col_d[ci]], edgecolor="white", lw=0.2, clip_on=False))
yb = nrow - 0.5 + 2.7 * MM / ch                        # the bracket's bar; the name 0.7 mm below it
for s, e, v in blocks(cols, lambda k: k[0]):
    if e > s:
        a, b = s - 0.38, e + 0.38
        ax.plot([a, a, b, b], [yb - 0.5 * MM / ch, yb, yb, yb - 0.5 * MM / ch], color=INK, linewidth=0.5,
                clip_on=False, solid_joinstyle="miter")
    ax.text((s + e) / 2, yb + (0.7 * MM / ch), v, ha="center", va="top", rotation=90, fontsize=FONT_SIZE,
            clip_on=False)
    if s > 0:
        ax.axvline(s - 0.5, color="white", linewidth=1.4)

# right of the heatmap, all vertical: colour bar (max above, min below, rotated title), FDR key, day key
KEY_MS = 6 ** 0.5                                      # key dot as large as the cells' dots (scatter s = 6)
fmt = lambda v: f"{v:g}".replace("-", "−")
cx = LEFT + pw + 3.2 * MM                              # bar centre
top_y = BOT + ph - 2.6 * MM
cbh = min(ph * 0.36, 15 * MM)
cy = top_y - cbh
cax = fig.add_axes([(cx - 0.8 * MM) / fw, cy / fh, 1.6 * MM / fw, cbh / fh])
cb = fig.colorbar(im, cax=cax, ticks=[])
# the bar ends read "≥3" / "≤−3", so the clamp is visible (2 of the β lie beyond it; Fig 2e shows their values)
fig.text(cx / fw, (top_y + 0.5 * MM) / fh, "≥" + fmt(BETA_LIM), ha="center", va="bottom", fontsize=FONT_SIZE)
fig.text(cx / fw, (cy - 0.5 * MM) / fh, "≤" + fmt(-BETA_LIM), ha="center", va="top", fontsize=FONT_SIZE)
fig.text((cx + 1.4 * MM) / fw, (cy + cbh / 2) / fh, "β", rotation=90, ha="left", va="center", fontsize=FONT_SIZE)
ky = cy - 5.0 * MM                                     # significance key: dot, then the text rotated below it
fig.add_artist(Line2D([cx / fw], [ky / fh], marker=".", linestyle="none", color=INK, markersize=KEY_MS,
                      transform=fig.transFigure))
tf = fig.text(cx / fw, (ky - 1.3 * MM) / fh, f"FDR < {ALPHA}", rotation=90, ha="center", va="top",
              fontsize=FONT_SIZE)                      # FDR = BH-adjusted p
fig.canvas.draw()                                      # day key under the FDR key
y_ = tf.get_window_extent(fig.canvas.get_renderer()).y0 / fig.dpi - 1.6 * MM
for i_, d_ in enumerate(DAYCOL):
    ky_ = y_ - i_ * 2.3 * MM
    fig.patches.append(Rectangle(((cx - 1.6 * MM) / fw, (ky_ - 1.8 * MM) / fh), 1.6 * MM / fw,
                                 1.8 * MM / fh, transform=fig.transFigure, facecolor=DAYCOL[d_],
                                 edgecolor="none"))
    fig.text((cx + 0.5 * MM) / fw, (ky_ - 0.9 * MM) / fh, d_, ha="left", va="center",
             fontsize=FONT_SIZE)
cb.outline.set_linewidth(0.3)

save_pdf(fig, f"{OUT}/fig2d_beta_varmajor_pos_gated.pdf")
print(f"\nDONE -> {OUT}", flush=True)
