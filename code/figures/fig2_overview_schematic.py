#!/usr/bin/env python
"""Fig 2b — analysis overview schematic (a drawing, no data), at its final size of 46 x 53 mm, in the style of the Fig 1
workflow schematic: light-grey rounded box behind the whole schematic, 0.25-pt lines with small filled arrowheads, Fig 1
colours. Flow: scRNA-seq matrix (cells x genes, cells annotated by day and variant) -> cNMF -> program usage per cell
(H) and 15 consensus programs (W) -> variant effect testing per day and program (usage of variant vs control cells; the
OLS effect beta = the shift of each variant's mean) -> variant clustering.

  python fig2_overview_schematic.py   -> <figure folder>/fig2b_overview_schematic/fig2b_overview_schematic.pdf
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, DAYCOL, CONTROL_NAME, cap
from panel_style import FONT_SIZE, INK, CMAP_GREY, panel_dir

apply_manuscript_style()
W, H = 46.0, 53.0                                     # mm
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2_overview_schematic')}"
os.makedirs(OUT, exist_ok=True)
FS, LW = FONT_SIZE, 0.25                              # Fig 1: 7-pt Helvetica, 0.25-pt strokes
BOXGREY = "#F4F4F4"                                   # Fig 1 workflow-box grey
CTRL_GREY, CTRL_EDGE = "#A8A9AA", "#606163"           # Fig 1 cell greys
F1 = ["#467DB8", "#F5B452", "#019E73", "#E1475E"]     # Fig 1 colours (blue, orange, green, red)
TINT = ["#8FB1DA", "#F9D29A", "#66C5AB", "#EE919E"]   # lighter tints of the same
VCOL = [c for pair in zip(F1, TINT) for c in pair] + F1[::-1]   # 12 variant sub-boxes
V1, V2 = F1[1], F1[3]                                 # the two example variants (yellow, red)

fig = plt.figure(figsize=(W * MM, H * MM))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(H, 0)                  # mm, y pointing DOWN (layout reads top -> bottom)
ax.axis("off")
ax.add_patch(FancyBboxPatch((0.4, 0.4), W - 0.8, H - 0.8, boxstyle="round,pad=0,rounding_size=2.2",
                            facecolor=BOXGREY, edgecolor="none", zorder=0))


def txt(x, y, s, **kw):
    kw.setdefault("fontsize", FS); kw.setdefault("color", INK)
    return ax.text(x, y, s, **kw)


def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>,head_length=0.32,head_width=0.12", mutation_scale=FS,
                                color=INK, lw=LW, shrinkA=0, shrinkB=0))


def line(xs, ys, **kw):
    ax.plot(xs, ys, color=kw.pop("color", INK), lw=kw.pop("lw", LW), solid_capstyle="butt",
            solid_joinstyle="miter", **kw)


# ── 1. data: cells x genes, rows annotated by day and by variant ─────────────────────────
mx0, mx1, my0, my1 = 5.4, 25.5, 5.0, 14.6
txt((mx0 + mx1) / 2, 1.6, "scRNA-seq data", ha="center", va="top")
rng = np.random.default_rng(3)
ax.imshow(rng.gamma(0.6, 0.12, (24, 40)), cmap=CMAP_GREY, vmin=0, vmax=1.6, extent=(mx0, mx1, my1, my0),
          aspect="auto", interpolation="nearest", zorder=1)
ax.add_patch(Rectangle((mx0, my0), mx1 - mx0, my1 - my0, fill=False, edgecolor=INK, lw=LW, zorder=2))
txt(mx0 - 0.9, (my0 + my1) / 2, "Cells", ha="right", va="center", rotation=90)
txt((mx0 + mx1) / 2, my1 + 0.5, "Genes", ha="center", va="top")
dx0, dw = mx1 + 0.8, 1.6                               # day strip + labels
seg = (my1 - my0) / 3
for i, d in enumerate(DAYCOL):
    ax.add_patch(Rectangle((dx0, my0 + i * seg), dw, seg, facecolor=DAYCOL[d], edgecolor="none", zorder=2))
    txt(dx0 + dw + 0.5, my0 + (i + 0.5) * seg, d, ha="left", va="center")
vx0 = dx0 + dw + 4.7                                   # variant strip: one sub-box per variant
vs = (my1 - my0) / len(VCOL)
for i, c in enumerate(VCOL):
    ax.add_patch(Rectangle((vx0, my0 + i * vs), dw, vs, facecolor=c, edgecolor=BOXGREY, lw=0.2, zorder=2))
txt(vx0 + dw + 0.5, (my0 + my1) / 2, "Variants", ha="center", va="bottom", rotation=270, rotation_mode="anchor")

# ── 2. cNMF -> H (usage per cell) and W (15 consensus programs) ────────────────────────
jx = (mx0 + mx1) / 2                                   # junction under "genes"
y_top, y_bar, y_tip = my1 + 3.7, my1 + 6.2, my1 + 8.5
hx, wx = 11.0, 35.5                                    # centres of the H and W labels
line([jx, jx], [y_top, y_bar])
txt(jx + 0.9, (y_top + y_bar) / 2, "cNMF", ha="left", va="center")
line([hx, wx], [y_bar, y_bar])
arrow(hx, y_bar, hx, y_tip); arrow(wx, y_bar, wx, y_tip)
txt(hx, y_tip + 0.4, "Program usage\nper cell (H)", ha="center", va="top", linespacing=1.05)
txt(wx, y_tip + 0.4, "15 consensus\nprograms (W)", ha="center", va="top", linespacing=1.05)

# ── 3. variant effect testing, per day and program: usage of variant vs control cells; beta = mean shift ──
y_hl = y_tip + 5.6                                     # horizontal line under the H label
line([hx - 8.0, hx + 8.0], [y_hl, y_hl])
base = y_hl + 14.4                                     # mini density plot: x = program usage
arrow(hx, y_hl, hx, base - 12.6)
gx0, gx1 = 3.0, 28.0
xx = np.linspace(gx0, gx1, 300)
MU = [(8.6, 1.7, 5.6, CTRL_GREY, CTRL_EDGE, 0.85),     # control
      (15.6, 1.9, 4.8, V1, V1, 0.6),                   # variant 1
      (21.6, 1.8, 4.2, V2, V2, 0.55)]                  # variant 2
for mu, sd, amp, fc, ec, a in MU:
    yy = base - amp * np.exp(-0.5 * ((xx - mu) / sd) ** 2)
    ax.fill_between(xx, base, yy, color=fc, alpha=a, lw=0)
    ax.plot(xx, yy, color=ec, lw=0.4)
line([gx0, gx1], [base, base])
ya = {15.6: base - 6.4, 21.6: base - 10.0}             # beta arrows: control mean -> each variant mean; the
#                                                       lower label stays below the upper arrow
for xm in (8.6, 15.6, 21.6):                           # dashed group means
    ax.plot([xm, xm], [base, min(ya.values()) - 0.4 if xm == 8.6 else ya[xm] - 0.4], color=INK, lw=LW,
            ls=(0, (2.0, 1.4)))
for xm, y in ya.items():
    ax.annotate("", xy=(xm, y), xytext=(8.6, y),
                arrowprops=dict(arrowstyle="<|-|>,head_length=0.3,head_width=0.11", mutation_scale=FS, color=INK,
                                lw=LW, shrinkA=0, shrinkB=0))
    txt((8.6 + xm) / 2, y - 0.15, "β", ha="center", va="bottom")
txt(8.6, base + 0.5, cap(CONTROL_NAME), ha="center", va="top")
txt(18.6, base + 0.5, "Variants", ha="center", va="top")
txt((gx0 + gx1) / 2, base + 3.7, "Variant effect testing\n(per day and program)", ha="center", va="top",
    linespacing=1.05)

# ── 4. effect profiles -> variant clustering ─────────────────────────────────────────
bx = gx1 + 1.4
line([bx, bx], [base - 9.0, base + 0.2])
arrow(bx, base - 4.4, bx + 2.8, base - 4.4)
txt(bx + 3.3, base - 4.4, "Variant\nclustering", ha="left", va="center", linespacing=1.05)

save_pdf(fig, f"{OUT}/fig2_overview_schematic.pdf")
print("DONE ->", OUT, flush=True)
