#!/usr/bin/env python
"""Fig 2e: p9 β at d6 against single-cell fitness, one point per tested variant.

x = the variant's p9 β at d6 (cNMF program_8; nb6 regression, approach 1) on a broken axis (to 1 | from 3.5) that
collapses the empty gap between most variants and the nonsense pair; y = Δlog2 abundance vs control, d4 -> d6 (nb4).
Points in the variant-class colours; the variants whose p9 β at d6 is significant (BH q < 0.05) are labelled clear of
the markers, the class key and r (Pearson) sit in free corners. 67.5 x 26.5 mm with the y label rotated beside the
axis (panel_style.scatter_frame), the margins of Fig 2f, which is stacked below it.

Inputs (output tree): 6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv,
4_perturbation_time_series_analysis/tables/guide_fisher_tests_vs_ntc.tsv.
Outputs (<figures>/fig2e_apoptosis_fitness/): fig2e_fit_v1_p9_vs_ntcratio_d6.pdf; fig2e_fitness_table_full.tsv (every
variant: p9 β at d6, Δlog2 abundance vs control and log2 cell-count change for d4 -> d6 and d4 -> d9, category,
depletion at d6) and fig2e_fitness_table.tsv (the variants of the regression).
Run: python code/figures/fig2d_apoptosis_fitness.py (slurm/submit_figures.sh). Reads TSVs only.
"""
import os
import sys
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from scipy.stats import pearsonr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, PROGRAM_LABEL
from panel_style import FONT_SIZE, INK, CONTROL_NAME, pname, scatter_frame, panel_dir, panel_file
from panel_style import CLASS_COLORS, variant_class, place_point_labels, place_in_corner, class_key

apply_manuscript_style()
GFMT = FuncFormatter(lambda x, pos: f"{x:g}".replace("-", "−"))

B = output_base()
REG = f"{B}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv"
FT = f"{B}/4_perturbation_time_series_analysis/tables/guide_fisher_tests_vs_ntc.tsv"
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('fig2d_apoptosis_fitness')}"
os.makedirs(OUT, exist_ok=True)
WMM, HMM = 67.5, 26.5                     # figure size, mm (the Fig 2e slot)

# ── categories (column 'cat' of the tables) ──────────────────────────────────────────
FIT_TRANS = {"G241*", "G330*", "R318*", "A1190E", "T358A", "S541P", "K700E", "K741E", "L747W"}
FIT_ONLY = {"N92S"}                       # fitness effect, no KO cells
BREAK = (1.0, 3.5)                        # p9-beta axis break
P8_LABEL = f"{pname(8)} β, d6  ({PROGRAM_LABEL[8]})"   # x label (program_8 = p9)


def cat_of(v, tested):
    if v in FIT_ONLY:
        return "fit_only"
    if v in FIT_TRANS:
        return "fit_trans"
    if v in tested:
        return "trans_only"
    return "other"       # untested, non-fitness -> not in the panel


# ── assemble ────────────────────────────────────────────────────────────────────────
reg = pd.read_csv(REG, sep="\t")
tested = set(reg.perturbation.unique())
p8b = reg[(reg.program == "program_8") & (reg.day == "d6")].set_index("perturbation")["beta"].rename("p8_d6")
P8Q = reg[(reg.program == "program_8") & (reg.day == "d6")].set_index("perturbation")["pvalue_adj_bh"]   # labels: q < 0.05

ft = pd.read_csv(FT, sep="\t")
ft = ft[ft.perturbation_plot != "NTC"].copy()


def metrics_for(pair):
    s = ft[ft.day_pair == pair].set_index("perturbation_plot")
    return pd.DataFrame({f"dntc_{pair}": s["delta_log2_vs_ntc"],
                         f"lfc_{pair}": np.log2((s["guide_d2_count"] + 0.5) / (s["guide_d1_count"] + 0.5))})


m = pd.concat([metrics_for("d4_vs_d6"), metrics_for("d4_vs_d9")], axis=1)
df = pd.concat([p8b, m], axis=1)
df["cat"] = [cat_of(v, tested) for v in df.index]
df["depleted"] = df["dntc_d4_vs_d6"].le(-0.4).fillna(False)   # d6 log2FC vs control <= -0.4
df["dgrp"] = np.where(df["depleted"], "depleted", "other")
df.index.name = "variant"
df.to_csv(panel_file(f"{OUT}/fig2e_fitness_table_full.tsv"), sep="\t")
df = df[df.index.isin(tested)].copy()   # all tested variants
df.to_csv(panel_file(f"{OUT}/fig2e_fitness_table.tsv"), sep="\t")


def _corr(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return pearsonr(x[ok], y[ok])[0] if ok.sum() >= 4 else np.nan


def _break_x(aL, aR):
    """The // marks of the axis break, on the bottom spine only (the top spine is hidden)."""
    d = 0.02
    for ax, xs in ((aL, (1 - d, 1 + d)), (aR, (-d, d))):
        ax.plot(xs, (-d, d), transform=ax.transAxes, color=INK, clip_on=False, lw=0.8)


# ── broken-x scatter (p9 on x) ──────────────────────────────────────────────────────
def scatter(ycol, ylab, stem):
    d = df[["p8_d6", ycol, "depleted"]].dropna(subset=["p8_d6", ycol])
    r = _corr(d["p8_d6"].values.astype(float), d[ycol].values.astype(float))
    fig, (aL, aR) = plt.subplots(1, 2, figsize=(WMM * MM, HMM * MM),
                                 gridspec_kw={"width_ratios": [3.0, 1.0], "wspace": 0.06})
    aL.set_xlim(-0.45, BREAK[0]); aR.set_xlim(BREAK[1], 4.95)   # room for the labels left of the low-p9 points
    pts, items = [], []                               # every marker; the labels to place
    for v, row in d.iterrows():
        ax = aL if row["p8_d6"] <= BREAK[0] else aR
        ax.scatter(row["p8_d6"], row[ycol], s=16, c=CLASS_COLORS[variant_class(v)], edgecolors="white",
                   linewidths=0.4, zorder=3)
        pts.append((ax, row["p8_d6"], row[ycol]))
        if P8Q.get(v, 1.0) < 0.05:
            items.append((ax, v, row["p8_d6"], row[ycol]))
    # both halves of the broken axis share ONE y range spanning all points, else the right-hand (nonsense) points
    # land at the wrong height
    yv = d[ycol].values.astype(float)
    lo, hi = float(np.nanmin(yv)), float(np.nanmax(yv))
    pad = 0.10 * (hi - lo) if hi > lo else 0.1
    for ax in (aL, aR):
        ax.set_ylim(lo - pad, hi + pad)
        ax.axhline(0, color="#D6D7D7", lw=0.6, zorder=1)
        ax.spines["top"].set_visible(False)
    aL.spines["right"].set_visible(False)
    aR.spines["left"].set_visible(False)
    aR.tick_params(left=False, labelleft=False)
    aL.set_xticks([-0.2, 0, 0.2, 0.4, 0.6, 0.8]); aR.set_xticks([4, 4.5])   # avoid 1|3.5 collision
    aL.xaxis.set_major_formatter(GFMT); aR.xaxis.set_major_formatter(GFMT); aL.yaxis.set_major_formatter(GFMT)
    _break_x(aL, aR)
    L, R, _, _ = scatter_frame(fig, aL, ylab, WMM, HMM)          # mm margins, y label beside the axis
    fig.text((L + (WMM - L - R) / 2) / WMM, 0.5 / HMM, P8_LABEL, ha="center", va="bottom", fontsize=FONT_SIZE)
    # labels clear of the markers, then the class key and r in free outer corners
    boxes = place_point_labels(fig, items, pts, marker_mm=0.75)
    corners = [(aL, "upper left"), (aR, "upper right"), (aL, "lower left"), (aR, "lower right")]
    classes = [c for c in ("missense", "nonsense", "synonymous") if any(variant_class(v) == c for v in d.index)]
    kb, kc = place_in_corner(fig, lambda a, xy, ha, va: class_key(a, xy, ha, va, classes, CLASS_COLORS),
                             corners, pts, avoid=boxes)
    boxes = boxes + [kb]
    corners = [c for c in corners if c[1] != kc]
    rt = f"r = {r:.2f}".replace("-", "−")                        # r only, true minus
    place_in_corner(fig, lambda a, xy, ha, va: a.text(*xy, rt, transform=a.transAxes, ha=ha, va=va,
                                                      fontsize=FONT_SIZE), corners, pts, avoid=boxes)
    save_pdf(fig, f"{OUT}/{stem}.pdf")


scatter("dntc_d4_vs_d6", f"Δlog2 abundance\nvs {CONTROL_NAME} (d4–d6)", "fig2e_fit_v1_p9_vs_ntcratio_d6")
print("DONE ->", OUT, flush=True)
