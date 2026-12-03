#!/usr/bin/env python
"""Fig 2f: p6 β at d6 against the change in G1 fraction at d6, one point per variant.

x = the variant's p6 β at d6 (cNMF program_5, S phase/replication; nb6 regression, approach 1); y = the G1 fraction
of the variant's Mixscape KO cells minus that of the control cells at d6 (5_DE cell-cycle QC). Points in the
variant-class colours; the variants whose p6 β at d6 is significant (BH q < 0.05) are labelled clear of the markers
(one with ΔG1 <= 0.1 within 0.2 of an already labelled point, in range-normalised units, is left unlabelled); the
class key (for Fig 2e and f) and r (Pearson) sit in free corners. 67.5 x 26.5 mm with the y label rotated beside the
axis (panel_style.scatter_frame), the margins of Fig 2e above it.

Inputs (output tree): 6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv,
5_DE_analysis/qc/cell_cycle/tables/cell_cycle_ko_ntc_deltas.tsv (mode mixscape_ko_only).
Output: <figures>/fig2f_cell_cycle/fig2f_cc_v4_module_vs_G1.pdf
Run: python code/figures/fig2d_cell_cycle.py (slurm/submit_figures.sh). Reads TSVs only.
"""
import os
import sys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, PROGRAM_LABEL
from panel_style import FONT_SIZE, CONTROL_NAME, pname, scatter_frame, panel_dir
from panel_style import CLASS_COLORS, variant_class, place_point_labels, place_in_corner, class_key

apply_manuscript_style()
GFMT = FuncFormatter(lambda x, pos: f"{x:g}".replace("-", "−"))

B = output_base()
REG = f"{B}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv"
CCD = f"{B}/5_DE_analysis/qc/cell_cycle/tables/cell_cycle_ko_ntc_deltas.tsv"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('fig2d_cell_cycle')}"
os.makedirs(OUT, exist_ok=True)
WMM, HMM = 67.5, 26.5                      # figure size, mm (the Fig 2f slot)
CC_LABEL_P5 = f"{pname(5)} β, d6  ({PROGRAM_LABEL[5]})"     # x label (program_5 = p6)

# ── load (KO cells) ────────────────────────────────────────────────────────────────
reg = pd.read_csv(REG, sep="\t")
p5d6 = reg[(reg.program == "program_5") & (reg.day == "d6")].set_index("perturbation")

ccd = pd.read_csv(CCD, sep="\t")
ccd = ccd[ccd["mode"] == "mixscape_ko_only"].copy()


def dg1(v, d="d6"):
    return float(ccd[(ccd.perturbation == v) & (ccd.day == d)]["delta_phase_prop_G1"].iloc[0])


# ── p6 β vs ΔG1 scatter ─────────────────────────────────────────────────────────────
rows = []
for v in p5d6.index:
    dd = ccd[(ccd.perturbation == v) & (ccd.day == "d6")]
    b = float(p5d6.loc[v, "beta"])
    if dd.empty or not np.isfinite(b):
        continue
    rows.append((v, b, dg1(v)))
d = pd.DataFrame(rows, columns=["v", "beta", "dG1"])
r = d["beta"].corr(d["dG1"])
fig, ax = plt.subplots(figsize=(WMM * MM, HMM * MM))
ax.axhline(0, color="#D6D7D7", lw=0.6); ax.axvline(0, color="#D6D7D7", lw=0.6)
for _, row in d.iterrows():
    ax.scatter(row.beta, row.dG1, s=16, c=CLASS_COLORS[variant_class(row.v)], edgecolors="white",
               linewidths=0.4, zorder=3)
# labels: the significant variants, except a low-ΔG1 one crowding an already labelled point
xr = max(d.beta.max() - d.beta.min(), 1e-9)
yr = max(d.dG1.max() - d.dG1.min(), 1e-9)
sig = [row for _, row in d.iterrows() if p5d6["pvalue_adj_bh"].get(row.v, 1.0) < 0.05]
placed, items = [], []
for row in sig:
    nx, ny = row.beta / xr, row.dG1 / yr
    if row.dG1 <= 0.1 and any((nx - px) ** 2 + (ny - py) ** 2 < 0.2 ** 2 for px, py in placed):
        continue
    placed.append((nx, ny))
    items.append((ax, row.v, row.beta, row.dG1))
ax.set_xlabel(CC_LABEL_P5)
_r = float(d.beta.max() - d.beta.min())               # room left of the leftmost point (labels / axis)
ax.set_xlim(float(d.beta.min()) - 0.12 * _r, max(float(d.beta.max()) + 0.06 * _r, 0.02))
ax.xaxis.set_major_formatter(GFMT); ax.yaxis.set_major_formatter(GFMT)
scatter_frame(fig, ax, f"Δ G1 fraction\nvs {CONTROL_NAME} (d6)", WMM, HMM)   # mm margins, y label beside the axis
ax.xaxis.labelpad = 1.5
# labels clear of the markers, then the class key (upper right first) and r in free corners
pts = [(ax, b_, g_) for b_, g_ in zip(d.beta, d.dG1)]
boxes = place_point_labels(fig, items, pts, marker_mm=0.75)
corners = [(ax, "upper left"), (ax, "upper right"), (ax, "lower left"), (ax, "lower right")]
classes = [c for c in ("missense", "nonsense", "synonymous", "intergenic") if any(variant_class(v) == c for v in d.v)]
kb, kc = place_in_corner(fig, lambda a, xy, ha, va: class_key(a, xy, ha, va, classes, CLASS_COLORS,
                                                              {"intergenic": CONTROL_NAME}),
                         [corners[i] for i in (1, 0, 3, 2)], pts, avoid=boxes)
boxes = boxes + [kb]
corners = [c for c in corners if c[1] != kc]
rt = f"r = {r:.2f}".replace("-", "−")                 # r only, true minus
place_in_corner(fig, lambda a, xy, ha, va: a.text(*xy, rt, transform=a.transAxes, ha=ha, va=va,
                                                  fontsize=FONT_SIZE), corners, pts, avoid=boxes)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save_pdf(fig, f"{OUT}/fig2f_cc_v4_module_vs_G1.pdf")
print("DONE ->", OUT, flush=True)
