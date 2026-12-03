#!/usr/bin/env python
"""Extended Data Fig 3 b-c — stability of the cNMF programs across the factorization's replicate runs.

  b  ed3b-c_module_stability_heatmap_third_plabels.pdf: pairwise Euclidean distance between the L2-normalised
     replicate spectra (50 iterations x 15 components), density-filtered (local density < 0.35, as cNMF's consensus).
     Programs p1 -> p15 top to bottom, the components of each program in average-linkage tree order; each block (the
     replicate components merged into one consensus program) outlined and labelled p1 .. p15. Similarity scale:
     green = near-identical, white = the median distance between programs, purple = far. A component's program is
     the consensus spectrum it is closest to (cosine); checked against cNMF's own KMeans.
  c  ed3b-c_module_stability_density.pdf: histogram of the per-component local density, threshold 0.35 marked.

Also writes the programs' block order in the tree, top -> bottom (program_order_stability.tsv) and the distance
cache (_cache/component_dist.npz, float32; the panels are drawn from it).
Reads the cNMF replicate spectra, local-density cache and consensus spectra of the reused factorization (no cNMF
re-run). A compute job (stacks 750 x HVG spectra); slurm/submit_figures.sh runs it in its prep job:
  python code/figures/ed3_module_stability.py
"""
import os
import re
import sys
import glob
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, leaves_list
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.patches import Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, cnmf_base, PANELS_SUBDIR, panel_dir,
                         diag_block_labels, ylabel_left_of, ax_mm, pname, CMAP_SIM, GREY, FONT_SIZE, INK, orient_up)

apply_manuscript_style()

C = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
T = f"{C}/cnmf_tmp"
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('ed3_module_stability')}"
CACHE = f"{OUT}/_cache/component_dist.npz"
os.makedirs(os.path.dirname(CACHE), exist_ok=True)
K = 15
DT = 0.35                                             # cNMF local-density filtering threshold (dt_0_35)


def load_npz(fn):
    """Load a cNMF save_df_to_npz DataFrame."""
    with np.load(fn, allow_pickle=True) as f:
        return pd.DataFrame(**{k: f[k] for k in f.files})


def compute():
    """Replicate-component distance matrix (density-filtered) + each component's program -> CACHE."""
    files = sorted(glob.glob(f"{T}/cnmf.spectra.k_{K}.iter_*.df.npz"),
                   key=lambda f: int(re.search(r"iter_(\d+)", f).group(1)))
    mats, idx, genes = [], [], None
    for fn in files:
        it = int(re.search(r"iter_(\d+)", fn).group(1))
        df = load_npz(fn)
        genes = df.columns if genes is None else genes
        mats.append(df[genes].values.astype(float))
        idx += [f"iter{it}_topic{j + 1}" for j in range(df.shape[0])]
    S = np.vstack(mats)                               # (n_iter*K) x genes
    Sn = S / np.clip(np.linalg.norm(S, axis=1, keepdims=True), 1e-12, None)   # L2-normalise, as cNMF
    print(f"stacked spectra: {S.shape} from {len(files)} iters", flush=True)

    dens = load_npz(f"{T}/cnmf.local_density_cache.k_{K}.merged.df.npz").reindex(idx)["local_density"].values
    keep = dens < DT                                  # strict, as in cNMF consensus
    print(f"local density: n={len(dens)} | kept (< {DT}): {keep.sum()} | exactly {DT}: {(dens == DT).sum()}",
          flush=True)
    Sk = Sn[keep]

    # program of each kept component = the consensus spectrum it is closest to (cosine). The consensus index
    # (1..K) is cNMF's final component id, ordered by total usage; run_cnmf.py names it program_{id-1}.
    cons = load_npz(f"{T}/cnmf.spectra.k_{K}.dt_0_35.consensus.df.npz").reindex(columns=genes)
    assert not cons.isna().any().any(), "consensus spectra genes do not match the replicate spectra"
    Cn = cons.values / np.linalg.norm(cons.values, axis=1, keepdims=True)
    prog = np.asarray(cons.index.astype(int))[np.argmax(Sk @ Cn.T, axis=1)] - 1
    from sklearn.cluster import KMeans                # cNMF's own clusters, for the check
    from sklearn.metrics import adjusted_rand_score
    km = KMeans(n_clusters=K, n_init=10, random_state=1).fit(Sk)
    print(f"program sizes: {np.bincount(prog, minlength=K).tolist()} | "
          f"ARI vs cNMF KMeans = {adjusted_rand_score(prog, km.labels_):.4f}", flush=True)

    D = squareform(pdist(Sk, metric="euclidean"))
    np.savez_compressed(CACHE, D=D.astype(np.float32), prog=prog, dens=dens)
    print(f"  wrote {CACHE}", flush=True)


def tree_blocks(D, prog):
    """The components in average-linkage tree order, grouped into their programs' blocks (programs ranked by mean leaf
    position) and flipped at the root, if needed, so that the lower program numbers come first. Returns each
    component's leaf position and the programs' block order, top -> bottom."""
    n = len(prog)
    Z = linkage(squareform(D, checks=False), method="average")
    leaf = leaves_list(Z)
    pos = np.empty(n, int); pos[leaf] = np.arange(n)
    rank = pd.Series(pos).groupby(prog).mean().rank().to_dict()     # programs in tree order
    order = np.array(sorted(range(n), key=lambda i: (rank[prog[i]], pos[i])))  # == leaf order if blocks contiguous
    print(f"blocks contiguous in the tree order: {np.array_equal(order, leaf)}", flush=True)
    bp = list(dict.fromkeys(int(p) for p in prog[order]))
    if orient_up(bp) != bp:
        order = order[::-1]
    po = prog[order]
    return pos, [int(po[a]) for a in np.r_[0, np.flatnonzero(np.diff(po)) + 1]]


if not os.path.exists(CACHE):
    compute()
with np.load(CACHE) as z:                              # the panels from the cached (float32) distances
    D, prog, dens = z["D"].astype(float), z["prog"], z["dens"]
print(f"loaded {CACHE}", flush=True)
n = len(prog)


# ── b: component-distance heatmap, programs p1 -> p15 outlined + labelled ──────────────────────────────────────────
pos, blk_tree = tree_blocks(D, prog)
pd.Series(blk_tree).to_csv(f"{OUT}/program_order_stability.tsv", index=False, header=False)  # block order, top->bottom
order = np.array(sorted(range(n), key=lambda i: (prog[i], pos[i])))   # blocks by program id, components in tree order
Dord = D[np.ix_(order, order)]
po = prog[order]
starts = np.r_[0, np.flatnonzero(np.diff(po)) + 1]
ends = np.r_[starts[1:], n] - 1
blk_prog = [int(po[a]) for a in starts]

between = prog[:, None] != prog[None, :]
vc = float(np.median(D[between]))                     # white = median between-program distance
print(f"distance: within-program median {np.median(D[~between & ~np.eye(n, dtype=bool)]):.3f} | "
      f"between median {vc:.3f} (5-95%: {np.percentile(D[between], 5):.3f}-{np.percentile(D[between], 95):.3f}) "
      f"| max {D.max():.3f}", flush=True)
# similarity scale: green = near-identical, white = median between-program distance, purple = far — CMAP_SIM on
# [0, 2*vc] reversed (equal slopes), shown only over the observed range [0, max]
dmax = float(np.ceil(D.max() * 100) / 100)
cmap = ListedColormap(CMAP_SIM(np.linspace(1.0, 1.0 - dmax / (2 * vc), 256)))
norm = Normalize(vmin=0.0, vmax=dmax)

fw, fh = 58 * MM, 55.5 * MM                           # the ED3 row grid: 58 x 55.5-mm panel, the heatmap 43 mm
LM, BM, SIDE = 4.5 * MM, 11 * MM, 43 * MM             # wide at 4.5 mm from the left, 11 mm from the bottom
figA = plt.figure(figsize=(fw, fh))
axA = figA.add_axes([LM / fw, BM / fh, SIDE / fw, SIDE / fh])
imA = axA.imshow(Dord, cmap=cmap, norm=norm, aspect="equal", interpolation="nearest")
axA.set_xticks([]); axA.set_yticks([])
for sp in axA.spines.values():
    sp.set_visible(True); sp.set_edgecolor("#606163"); sp.set_linewidth(0.4)

for a, b in zip(starts, ends):
    axA.add_patch(Rectangle((a - 0.5, a - 0.5), b - a + 1, b - a + 1, fill=False, edgecolor=INK,
                            linewidth=0.75, zorder=5))
u = n / (SIDE / MM)                                   # data units per mm
# 'p7' labels: top-half blocks in a column at the right border, bottom-half blocks at the left border (white boxes,
# thin dashed leaders); gap 2.6 mm: at a >= 42.4-mm side no label moves off its block
labs = diag_block_labels(axA, starts - 0.5, ends + 0.5, (starts + ends) / 2.0, [pname(p) for p in blk_prog],
                         u, u, n, gap_mm=2.6, stub_mm=1.0, run_mm=1.5, pad_mm=0.4, align="columns",
                         x_bounds=(-0.5, n - 0.5), lw=0.3, ls=(0, (2.5, 1.5)))
_ty = [t.get_position()[1] for t in labs]
print(f"p labels: max offset from their block centre {max(abs(a - b) for a, b in zip(sorted(_ty), sorted((starts + ends) / 2.0))) / u:.2f} mm",
      flush=True)
ylabel_left_of(figA, axA, labs, "Replicate components")   # y label clear of labels overflowing the left edge

# narrow vertical colour bar right of the heatmap: max above, 0 below, rotated title (clear of the border labels)
_cx = LM + SIDE + 3.6 * MM
_cbh = SIDE * 0.6
_cy = BM + (SIDE - _cbh) / 2
caxA = figA.add_axes([(_cx - 0.8 * MM) / fw, _cy / fh, 1.6 * MM / fw, _cbh / fh])
cbA = figA.colorbar(imA, cax=caxA, ticks=[])
figA.text(_cx / fw, (_cy + _cbh + 0.5 * MM) / fh, f"{dmax:.2f}", ha="center", va="bottom", fontsize=FONT_SIZE)
figA.text(_cx / fw, (_cy - 0.5 * MM) / fh, "0", ha="center", va="top", fontsize=FONT_SIZE)
figA.text((_cx + 1.4 * MM) / fw, (_cy + _cbh / 2) / fh, "Euclidean distance", rotation=90, ha="left",
          va="center", fontsize=FONT_SIZE)
cbA.outline.set_linewidth(0.3)
save_pdf(figA, f"{OUT}/ed3_module_stability_heatmap_third_plabels.pdf", exact=True)

# ── c: local-density histogram + filtering threshold ────────────────────────────────────────────────────────────────
figB = plt.figure(figsize=(58 * MM, 55.5 * MM))
axB = ax_mm(figB, "12,11,44,43")                      # axes at 'L,B,W,H' mm on the row grid
axB.hist(dens, bins=40, color=GREY, edgecolor="white", linewidth=0.2)
axB.axvline(DT, color="#E1475E", lw=0.8, ls="--")
axB.text(DT + 0.012, axB.get_ylim()[1] * 0.96, f"Threshold {DT}\nkept {int((dens < DT).sum())} / {len(dens)}",
         color=INK, fontsize=FONT_SIZE, ha="left", va="top", linespacing=1.15)
axB.set_xlabel("Local density")
axB.set_ylabel("Replicate components")
for sp in ("top", "right"):
    axB.spines[sp].set_visible(False)
save_pdf(figB, f"{OUT}/ed3_module_stability_density.pdf", exact=True)
print("DONE ->", OUT, flush=True)
