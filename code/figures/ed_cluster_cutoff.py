#!/usr/bin/env python
"""Extended Data Fig 4 c-d: the Fig 2g consensus clusters, from the co-clustering run they come from (70 % cell
subsampling, k re-chosen by the silhouette rule in every subsample; code/variant_clusters/cluster_stability.py).
  c  …_coclustering.pdf  the co-clustering matrix of the gated variant x day profiles in consensus-tree order, the
                         clusters (every pair together in >= t = 0.9 of the subsamples) outlined and numbered as in
                         Fig 2g, checked against its assignments
  d  …_threshold.pdf     profiles in clusters of two or more vs the threshold t (+ …_threshold_sweep.tsv)
-> ed4c-d_cluster_cutoff/ed4c-d_cluster_cutoff_{coclustering,threshold}.pdf at exact size (c 58 x 45.5 mm,
d 56 x 67 mm; the axes 25 % above the bottom, 70 % of the height).
Light (small TSVs): python code/figures/ed_cluster_cutoff.py (after fig2e_data_clusters.py)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, INK, RED,
                         GREEN, GREY_D, WHITE, consensus_clusters, panel_dir, panel_file, CLUSTER_DAYS)

apply_manuscript_style()
B = output_base()
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed_cluster_cutoff')}"
os.makedirs(OUT, exist_ok=True)
CONSENSUS = 0.9                                                     # Fig 2g's threshold t
STABDIR = f"{B}/variant_clusters/cluster_coclustering_kstar_70pct"  # the 70 % cell-subsampling co-clustering
G_ASSIGN = (f"{B}/{PANELS_SUBDIR}/{panel_dir('fig2e_data_clusters')}/"
            "fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv")   # Fig 2g's clusters
FH = 45.5                                                           # mm: height of c
WA, WB, HB = 58.0, 56.0, 67.0                                       # mm: width of c | width, height of d
LEFT, RIGHT = 12.0, 1.5                                             # mm: y label + ticks | right margin (d)
fmt = lambda v: f"{v:g}".replace("-", "−")

# the gated profiles (BH-significant in a program), sorted, as Fig 2g passes them to the linkage
df = pd.read_csv(f"{B}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv", sep="\t")
df = df[df["day"].isin(CLUSTER_DAYS)].copy()
df["pd"] = df["perturbation"].astype(str) + "|" + df["day"].astype(str)
df = df[df["pd"].isin(set(df.loc[df["pvalue_adj_bh"] < 0.05, "pd"]))]
keys = list(df.pivot_table(index="pd", columns="program", values="beta", aggfunc="mean").index)
ri = pd.read_csv(f"{STABDIR}/run_info.tsv", sep="\t").iloc[0]
C = pd.read_csv(f"{STABDIR}/coclustering.tsv", sep="\t", index_col=0)
if set(C.index) != set(keys) or ri["k_rule"] != "silhouette":
    sys.exit(f"{STABDIR} does not match this panel's profiles (or k was not re-chosen per subsample)")
C = C.loc[keys, keys]
order, lab = consensus_clusters(C, CONSENSUS)
multi = sorted(int(c) for c in set(lab) if (lab == c).sum() > 1)
if pd.read_csv(G_ASSIGN, sep="\t").set_index("profile")["cluster"].reindex(keys).tolist() != lab.tolist():
    sys.exit(f"these consensus clusters differ from Fig 2g's ({G_ASSIGN})")
print(f"{len(keys)} profiles; consensus clusters at t = {CONSENSUS:g}, {round(100 * ri['fraction'])} % subsamples: "
      + "; ".join(f"{c}: {', '.join(k for k, l_ in zip(keys, lab) if l_ == c)}" for c in multi), flush=True)

# ── c: the co-clustering matrix, consensus-tree order, the Fig 2g clusters outlined and numbered right of their block;
# square, 25 % above the bottom and 70 % of the height ───────────────────────────────────────────────────────────────
Cm, labl = C.values[np.ix_(order, order)], lab[order]
nn = len(labl)
fig = plt.figure(figsize=(WA * MM, FH * MM))
fw, fh = WA * MM, FH * MM
side = 0.70 * FH * MM
L, Bm = 3.0 * MM, 0.25 * FH * MM
ax = fig.add_axes([L / fw, Bm / fh, side / fw, side / fh])
im = ax.imshow(Cm, cmap=LinearSegmentedColormap.from_list("coclust", [WHITE, GREEN], N=256),   # similarity hue
               vmin=0, vmax=1, interpolation="nearest")
starts = np.r_[0, np.flatnonzero(np.diff(labl)) + 1]
ends = np.r_[starts[1:], nn] - 1
for a_, b_ in zip(starts, ends):
    if int(labl[a_]) in multi:
        ax.add_patch(Rectangle((a_ - 0.5, a_ - 0.5), b_ - a_ + 1, b_ - a_ + 1, fill=False, ec=INK, lw=0.75, ls="-"))
    if b_ > a_:                                                     # cluster number right of its block
        ax.text(b_ + 0.9, (a_ + b_) / 2, str(labl[a_]), ha="left", va="center", fontsize=FONT_SIZE, color=INK)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():                                       # full frame (rcParams hide top/right)
    sp.set_visible(True); sp.set_edgecolor(GREY_D); sp.set_linewidth(0.4)
cx = L + side + 6.5 * MM
cbh = side * 0.6
cy = Bm + (side - cbh) / 2
cax = fig.add_axes([(cx - 0.8 * MM) / fw, cy / fh, 1.6 * MM / fw, cbh / fh])
cb = fig.colorbar(im, cax=cax, ticks=[]); cb.outline.set_linewidth(0.3)
fig.text(cx / fw, (cy + cbh + 0.5 * MM) / fh, "1", ha="center", va="bottom", fontsize=FONT_SIZE)
fig.text(cx / fw, (cy - 0.5 * MM) / fh, "0", ha="center", va="top", fontsize=FONT_SIZE)
fig.text((cx + 1.4 * MM) / fw, (cy + cbh / 2) / fh, "Co-clustering", rotation=90, ha="left", va="center",
         fontsize=FONT_SIZE)
save_pdf(fig, f"{OUT}/cluster_cutoff_coclustering.pdf", exact=True)

# ── d: profiles in clusters of two or more vs the threshold t ───────────────────────────────────────────────────────
TS = np.round(np.arange(0.5, 1.0 + 1e-9, 0.01), 2)
sw = []
for t_ in TS:
    sz = pd.Series(consensus_clusters(C, t_)[1]).value_counts()
    sw.append((t_, int(sz[sz > 1].sum()), int((sz > 1).sum())))
sw = pd.DataFrame(sw, columns=["t", "profiles_in_clusters", "clusters"])
sw.to_csv(panel_file(f"{OUT}/threshold_sweep.tsv"), sep="\t", index=False)   # (folder-matched name, as the PDFs)
fig = plt.figure(figsize=(WB * MM, HB * MM))
ax = fig.add_axes([LEFT / WB, 0.25, (WB - LEFT - RIGHT) / WB, 0.70])
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
ax.plot(sw["t"], sw["profiles_in_clusters"], drawstyle="steps-post", color=INK, lw=1.0, zorder=3)
ax.axvline(CONSENSUS, color=RED, lw=0.6, ls=(0, (2.5, 1.5)), zorder=1)
ax.set_xlim(0.5, 1.0); ax.set_ylim(0, len(keys))
ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fmt(round(v, 1))))
ax.set_xlabel("Threshold t")
ax.set_ylabel("Profiles in clusters")
save_pdf(fig, f"{OUT}/cluster_cutoff_threshold.pdf", exact=True)
print("DONE ->", OUT, flush=True)
