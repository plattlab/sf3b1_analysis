#!/usr/bin/env python
"""Fig 2g: correlation of the β profiles of the significant variant-day pairs, with their consensus clusters.

Matrix: Pearson r between the β profiles (β of the 15 programs; nb6 regression, approach 1, KO cells) of the
variant|day pairs (d4, d6, d9) with at least one BH-significant program (q < 0.05). Rows, columns and the dendrogram
(left) follow the consensus tree of the 70 % cell-subsampling co-clustering (code/variant_clusters/cluster_stability.py
-> variant_clusters/cluster_coclustering_kstar_70pct): complete linkage on 1 - co-clustering, cut at 1 - 0.9, so every
pair of profiles in a cluster is clustered together in at least 90 % of the subsamples. Clusters of two or more
profiles are outlined and numbered 1, 2, ... left to right (brackets above the matrix); variant names at the bottom,
the day as a grey strip under each column; the r colour bar and the day key on the right.

Outputs (<figures>/fig2g_data_clusters/): fig2g_dataclusters_gated_consensus0.9_70pct_square_mono_compact_daystrip_btop.pdf
and fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv (profile -> cluster, cluster size, min / mean pairwise
co-clustering of its cluster), which the later cluster panels and the silhouette read.
Run: python code/figures/fig2e_data_clusters.py (slurm/submit_figures.sh). Reads TSVs only.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, leaves_list, fcluster, dendrogram

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, DAYCOL, CMAP_SIM
from panel_style import FONT_SIZE, INK, LAB_R_BETA, CLUSTER_DAYS, panel_dir, panel_file, subsample_tag

apply_manuscript_style()
B = output_base()
REG = f"{B}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv"
STABDIR = f"{B}/variant_clusters/cluster_coclustering_kstar_70pct"   # the 70 % cell-subsampling co-clustering
CONSENSUS = 0.9                       # co-clustering cut-off of the consensus clusters
SUBPCT = subsample_tag(STABDIR)       # '_70pct'
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('fig2e_data_clusters')}"
os.makedirs(OUT, exist_ok=True)
DAYS = CLUSTER_DAYS
ALPHA = 0.05                          # BH q of a significant program
CELL_MM, TICK_FS = 2.363, 7.0         # matrix cell (mm), variant names (pt)
LW_MAIN = 2.0                         # cluster outline
DS = 2.0 * MM                         # vertical room taken by the day strip
BTOP_H = 4.4 * MM                     # the bracket band above the matrix

# ── β-profile correlation of the significant profiles ───────────────────────────────
df = pd.read_csv(REG, sep="\t")
df = df[df["day"].isin(DAYS)].copy()
df["pd"] = df["perturbation"].astype(str) + "|" + df["day"].astype(str)
PROGS = sorted(df["program"].unique())
sig = set(df.loc[df["pvalue_adj_bh"] < ALPHA, "pd"])
bm = (df[df["pd"].isin(sig)].pivot_table(index="pd", columns="program", values="beta", aggfunc="mean")
      .reindex(columns=PROGS).fillna(0.0))
corr0 = bm.T.corr()                   # Pearson between variant|day beta profiles
keys0 = list(corr0.index)
n = len(keys0)

# ── consensus clusters, rows and tree from the co-clustering matrix ─────────────────
co = pd.read_csv(f"{STABDIR}/coclustering.tsv", sep="\t", index_col=0)
if (set(co.index) != set(keys0)
        or pd.read_csv(f"{STABDIR}/run_info.tsv", sep="\t").at[0, "k_rule"] != "silhouette"):
    sys.exit(f"{STABDIR} does not match this panel's profiles (or k was not re-chosen per subsample)")
C = co.loc[keys0, keys0].values
dc = 1.0 - C
np.fill_diagonal(dc, 0.0)
Z = linkage(squareform(dc, checks=False), method="complete")   # cut at 1 - t: every pair >= t
order = leaves_list(Z)
raw = fcluster(Z, 1.0 - CONSENSUS + 1e-9, criterion="distance")
first = list(dict.fromkeys(raw[order]))                # cluster ids left to right
ids_lr = [c for c in first if (raw == c).sum() > 1] + [c for c in first if (raw == c).sum() == 1]
lab = np.array([ids_lr.index(c) + 1 for c in raw])     # multi-member clusters numbered 1, 2, ... left to right
assert all(np.ptp(np.flatnonzero(lab[order] == c)) == (lab == c).sum() - 1 for c in np.unique(lab))
co_stats = {}                                          # cluster -> (min, mean) pairwise co-clustering
for c in np.unique(lab):
    i_ = np.flatnonzero(lab == c)
    if len(i_) > 1:
        v = C[np.ix_(i_, i_)][np.triu_indices(len(i_), 1)]
        co_stats[int(c)] = (float(v.min()), float(v.mean()))
tag = f"consensus{CONSENSUS:g}{SUBPCT}"

sizes = pd.Series(lab).value_counts()
corr = corr0.values[np.ix_(order, order)]
keys = [keys0[i] for i in order]
lab_ord = lab[order]
labels = [k.split('|')[0] for k in keys]               # variant names; the day is the strip under the column

# ── layout (inches): dendrogram | matrix | colour bar + day key; brackets above, names below ──
cw = CELL_MM * MM
HM = n * cw
DENDW = 7 * MM
LEFT_in = DENDW + 1.5 * MM
_f = plt.figure(); _r = _f.canvas.get_renderer()       # bottom margin: the longest (rotated) name
_t = [_f.text(0, 0, l, fontsize=TICK_FS, rotation=90) for l in labels]
lab_h = max(t.get_window_extent(_r).height for t in _t) / _f.dpi
plt.close(_f)
RIGHT = 9 * MM
TOP, BOT = 1 * MM + BTOP_H, (0.6 + 1.0) * MM + DS + lab_h
fw = LEFT_in + HM + RIGHT
fh = BOT + HM + TOP
fig = plt.figure(figsize=(fw, fh))

axh = fig.add_axes([LEFT_in / fw, BOT / fh, HM / fw, HM / fh])
im = axh.imshow(corr, cmap=CMAP_SIM, vmin=-1, vmax=1, aspect="auto", interpolation="nearest")   # similarity
axh.set_xlim(-0.5, n - 0.5); axh.set_ylim(n - 0.5, -0.5)
axh.set_yticks([]); axh.set_xticks(range(n))
axh.set_xticklabels(labels, rotation=90, fontsize=TICK_FS)
axh.tick_params(axis="x", length=1.5, width=0.4)
for sp in axh.spines.values():
    sp.set_visible(False)

# clusters of two or more profiles (leaf-contiguous): a square outline on the diagonal ...
pos_of = {}
for p in range(n):
    pos_of.setdefault(lab_ord[p], []).append(p)
drawn = {c: (min(ps), max(ps)) for c, ps in pos_of.items() if sizes[c] >= 2}   # cluster -> first, last position
for c, (a, b) in drawn.items():
    axh.add_patch(Rectangle((a - 0.5, a - 0.5), b - a + 1, b - a + 1, fill=False, edgecolor=INK,
                            linewidth=LW_MAIN, linestyle="-", zorder=6))
# ... and a numbered bracket above the matrix
trb = blended_transform_factory(axh.transData, axh.transAxes)
y0, yt = 1 + 0.9 * MM / HM, 1 + 0.2 * MM / HM             # bracket bar / end-tick tops (axes fraction)
for c, (a, b) in drawn.items():
    a, b = a - 0.35, b + 0.35
    axh.plot([a, a, b, b], [yt, y0, y0, yt], transform=trb, color=INK, linewidth=0.8, linestyle="-",
             clip_on=False, solid_joinstyle="miter")
    axh.text((a + b) / 2, y0 + 0.5 * MM / HM, f"{c}", transform=trb, ha="center", va="bottom",
             fontsize=FONT_SIZE, clip_on=False)
axh.tick_params(axis="x", length=0, pad=(0.6 * MM + DS) * 72)   # names start below the day strip

# the day of each profile, right under its column
_tr = blended_transform_factory(axh.transData, axh.transAxes)
for p_, k in enumerate(keys):
    axh.add_patch(Rectangle((p_ - 0.5, -(0.3 * MM + 1.5 * MM) / HM), 1.0, 1.5 * MM / HM, transform=_tr,
                            facecolor=DAYCOL[k.split('|')[1]], edgecolor="white", lw=0.2, clip_on=False))

# dendrogram of the consensus tree, left
axd = fig.add_axes([0.08 / fw, BOT / fh, (DENDW - 0.10 * MM) / fw, HM / fh])
dendrogram(Z, orientation="left", ax=axd, no_labels=True, link_color_func=lambda nid: "#231F20")
axd.set_ylim(10 * n, 0); axd.axis("off")

# vertical r bar right of the matrix, top-aligned (max above, min below, label beside), day key under it
cx_ = LEFT_in + HM + 2.8 * MM                          # bar centre
top_y = BOT + HM - 2.6 * MM
cax = fig.add_axes([(cx_ - 0.8 * MM) / fw, (top_y - 16 * MM) / fh, 1.6 * MM / fw, 16 * MM / fh])
cb = fig.colorbar(im, cax=cax, ticks=[]); cb.outline.set_linewidth(0.3)
fig.text(cx_ / fw, (top_y + 0.5 * MM) / fh, "1", ha="center", va="bottom", fontsize=FONT_SIZE)
fig.text(cx_ / fw, (top_y - 16.5 * MM) / fh, "−1", ha="center", va="top", fontsize=FONT_SIZE)
fig.text((cx_ + 1.4 * MM) / fw, (top_y - 8 * MM) / fh, LAB_R_BETA, ha="left", va="center", fontsize=FONT_SIZE,
         rotation=90)
for i_, d_ in enumerate([d for d in DAYCOL if d in DAYS]):   # only the days clustered
    ky = BOT + HM - 2.6 * MM - 16 * MM - (6.5 + i_ * 2.3) * MM
    fig.patches.append(Rectangle(((LEFT_in + HM + 2.0 * MM) / fw, ky / fh), 1.6 * MM / fw, 1.8 * MM / fh,
                                 transform=fig.transFigure, facecolor=DAYCOL[d_], edgecolor="none"))
    fig.text((LEFT_in + HM + 4.1 * MM) / fw, (ky + 0.9 * MM) / fh, d_, ha="left", va="center",
             fontsize=FONT_SIZE)

# ── outputs ─────────────────────────────────────────────────────────────────────────
extra = {f"cluster_{s}_coclustering": [round(co_stats[int(c)][j], 3) if int(c) in co_stats else np.nan
                                       for c in lab_ord] for j, s in enumerate(("min", "mean"))}
pd.DataFrame({"position": range(n), "profile": keys, "variant": [k.split('|')[0] for k in keys],
              "day": [k.split('|')[1] for k in keys], "cluster": [int(c) for c in lab_ord],
              "cluster_size": [int(sizes[c]) for c in lab_ord], "core": [""] * n, **extra}).to_csv(
    panel_file(f"{OUT}/fig2g_dataclusters_gated_{tag}_assignments.tsv"), sep="\t", index=False)
save_pdf(fig, f"{OUT}/fig2g_dataclusters_gated_{tag}_square_mono_compact_daystrip_btop.pdf")
print(f"  gated: n={n}, {tag}, {len(drawn)} multi-member clusters", flush=True)
print("  consensus clusters: " + "; ".join(
    f"{c} ({', '.join(keys[p] for p in range(n) if lab_ord[p] == c)}; min {co_stats[c][0]:.2f}, "
    f"mean {co_stats[c][1]:.2f})" for c in sorted(co_stats)), flush=True)
print("DONE ->", OUT, flush=True)
