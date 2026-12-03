#!/usr/bin/env python
"""Fig 2a — LDA embedding of the Mixscape KO and control cells of d4, d6 and d9, one colour per variant.

The KO and control cells of the three days (nb3's Mixscape objects) are combined and Mixscape's LDA is refit on all of
them, then neighbours -> UMAP: nb3's combined_lda_variant_by_day.pdf without the day encoding. Variant colours from
panel_style.variant_colors (nonsense variants in the purple family), control cells light grey (keyed top left). The
variants whose cells lie far from the control cloud (median distance > 1.8 x its 90th-percentile radius) are named,
with leaders to their centroids, clear of the cells, the other names and their leaders. 44.5 x 52 mm.

The embedding (loads the three Mixscape h5ads; ~1.5 h on 4 CPUs) is computed once and cached to lda_embedding.npz in
the panel folder; a later run only re-plots.

  python fig2b_combined_lda.py            -> <figure folder>/fig2a_combined_lda/fig2a_combined_lda_per_variant.pdf
  python fig2b_combined_lda.py centered   -> .../fig2a_combined_lda_per_variant_centered.pdf (the alternative panel
                                             of assembly/Fig2_a-centered): drawn radially compressed about the
                                             control centroid, so the far clusters sit closer to the centre
"""
import os
import sys
import warnings
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, panel_dir
from panel_style import GREY_L, variant_colors, variant_class, _seg_hits_box
from panel_style import FONT_SIZE, INK, CONTROL_NAME, cap

if sys.argv[1:] not in ([], ["centered"]):
    sys.exit("usage: fig2b_combined_lda.py [centered]")
RECENTER = sys.argv[1:] == ["centered"]

warnings.filterwarnings("ignore")
apply_manuscript_style()

P3 = f"{output_base()}/3_perturbation_effect_analysis"
OUT = f"{output_base()}/{PANELS_SUBDIR}/{panel_dir('fig2b_combined_lda')}"
os.makedirs(OUT, exist_ok=True)
CACHE = f"{OUT}/lda_embedding.npz"

DAYS = ["d4", "d6", "d9"]
NTC_GREY = GREY_L                                     # the control cells, under the coloured variant cells
STEM = "fig2b_combined_lda_per_variant" + ("_centered" if RECENTER else "")


def variant_of(mc):
    mc = str(mc)
    if mc == "NTC":
        return "intergenic"
    return mc[:-3] if mc.endswith(" KO") else mc


# ── embedding: nb3's Mixscape LDA refit on the combined days, then cached (XY / variant / day) ────────────
if os.path.exists(CACHE):
    z = np.load(CACHE, allow_pickle=True)
    XY, variant = z["XY"], z["variant"].astype(str)
    print(f"loaded cached embedding: {XY.shape[0]} cells", flush=True)
else:
    import inspect
    import scipy.sparse as sp
    import scanpy as sc
    import anndata as ad

    per_day = {}
    for d in DAYS:
        full = sc.read_h5ad(f"{P3}/{d}/mixscape/{d}_moi1_mixscape.h5ad")
        a = full[full.obs["mixscape_class_global"].astype(str).isin(["KO", "NTC"])].copy()
        del full
        a.obs["day"] = d
        per_day[d] = a
        print(f"{d}: {a.n_obs} KO+NTC cells", flush=True)

    comb = ad.concat([per_day[d] for d in DAYS], join="inner", label="_src", keys=DAYS,
                     index_unique="-")
    assert "X_pert" in comb.layers, "X_pert layer lost in concat"
    print(f"combined: {comb.n_obs} cells x {comb.n_vars} genes", flush=True)

    lda_emb = None
    try:
        import pertpy as pt
        ms = pt.tl.Mixscape()
        sig = inspect.signature(ms.lda)
        kw = {"control": "NTC"}
        kw["pert_key" if "pert_key" in sig.parameters else "labels"] = "perturbation"
        if "layer" in sig.parameters:
            kw["layer"] = "X_pert"
        sc.pp.pca(comb, n_comps=50)
        ms.lda(comb, **kw)
        lda_emb = np.asarray(comb.uns["mixscape_lda"])
        if lda_emb.shape[0] != comb.n_obs:
            raise ValueError(f"pertpy lda rows {lda_emb.shape[0]} != {comb.n_obs}")
        print(f"combined LDA via pertpy, shape {lda_emb.shape}", flush=True)
    except Exception as e:
        print(f"pertpy lda unavailable/failed ({e}); PCA->sklearn-LDA fallback", flush=True)
        from sklearn.decomposition import PCA
        from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
        Xp = comb.layers["X_pert"]
        Xp = Xp.toarray() if sp.issparse(Xp) else np.asarray(Xp)
        Xp = np.asarray(Xp, dtype=np.float64)
        y = comb.obs["mixscape_class"].astype(str).values
        pcs = PCA(n_components=50, random_state=0).fit_transform(Xp)
        ncl = len(np.unique(y))
        lda_emb = LinearDiscriminantAnalysis(n_components=min(ncl - 1, 50)).fit_transform(pcs, y)
        print(f"combined LDA via fallback, shape {lda_emb.shape}", flush=True)

    comb.obsm["X_lda"] = lda_emb
    sc.pp.neighbors(comb, use_rep="X_lda")
    sc.tl.umap(comb)
    XY = np.asarray(comb.obsm["X_umap"])[:, :2]
    variant = np.array([variant_of(m) for m in comb.obs["mixscape_class"]])
    day = comb.obs["day"].astype(str).values
    np.savez(CACHE, XY=XY, variant=variant, day=day)
    print(f"cached embedding -> {CACHE}", flush=True)

# ── plot: one colour per variant, variants identified by direct labels; no day encoding ───────────────────────────
is_ntc = np.isin(variant, ["NTC", "intergenic"])     # control (variant_of renames NTC -> intergenic)
uv = sorted(set(variant[~is_ntc]))
XY0 = XY                                              # the embedding as computed (colours and label choice use it)
if RECENTER:
    # display-only radial compression about the control centroid: every cell keeps its direction from the centroid,
    # distances beyond R0 (1.3 x the control cloud's 95th-percentile radius) shrink by half, so the far outlying clusters
    # move in; the view is then centred on the centroid (symmetric limits). Neighbourhoods and directions are kept; only
    # the far distances (which UMAP does not preserve anyway) are drawn shorter.
    _c0 = np.median(XY[is_ntc], 0)
    _d = XY - _c0
    _r = np.linalg.norm(_d, axis=1)
    _R0 = 1.3 * np.percentile(_r[is_ntc], 95)
    _K = 0.5
    _rn = np.where(_r > _R0, _R0 + (_r - _R0) * _K, _r)
    XY = _d * (_rn / np.maximum(_r, 1e-12))[:, None]  # centroid at the origin
    print(f"centered: R0 {_R0:.2f}, K {_K:g}; max radius {_r.max():.2f} -> {_rn.max():.2f}", flush=True)

pt_col = variant_colors(uv, {v: np.median(XY0[variant == v], 0) for v in uv},
                        reds=[v for v in uv if variant_class(v) == "nonsense"])
print("variant colours: " + ", ".join(f"{v} {c}" for v, c in pt_col.items()), flush=True)
print(f"{len(uv)} variants, {int(is_ntc.sum())} NTC cells", flush=True)

fig, ax = plt.subplots(figsize=(44.5 * MM, 52 * MM))
fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)   # the axes fill the figure
ax.scatter(XY[is_ntc, 0], XY[is_ntc, 1], s=1.6, c=NTC_GREY, linewidths=0,
           rasterized=True, zorder=1)
ax.scatter(XY[~is_ntc, 0], XY[~is_ntc, 1], s=1.8,
           c=[pt_col[v] for v in variant[~is_ntc]], linewidths=0,
           rasterized=True, zorder=2)

# labels: the variants far from the control cloud (chosen on the computed embedding)
c0 = np.median(XY[is_ntc], 0)
_c00 = np.median(XY0[is_ntc], 0)
_r900 = np.percentile(np.linalg.norm(XY0[is_ntc] - _c00, axis=1), 90)
lab_v = [v for v in uv if np.median(np.linalg.norm(XY0[variant == v] - _c00, axis=1)) > 1.8 * _r900]
print(f"labelled {len(lab_v)}/{len(uv)} variants: {lab_v}", flush=True)
cen = {v: np.median(XY[variant == v], 0) for v in lab_v}
texts = []
for v in lab_v:
    texts.append(ax.text(float(cen[v][0]), float(cen[v][1]), v, fontsize=FONT_SIZE,
                         color=INK, fontweight="normal", ha="center", va="center", zorder=5))
# start every label just beyond the outermost cells in its variant's direction from the control centroid (radial
# call-outs), then relax; leaders back to the centroids; the control is keyed in a corner, not labelled in the cloud
if RECENTER:                                          # symmetric about the control centroid (the origin)
    _hx, _hy = np.abs(XY[:, 0]).max(), np.abs(XY[:, 1]).max()
    ax.update_datalim([[-_hx, -_hy], [_hx, _hy]])
ax.margins(0.04); ax.autoscale_view()                 # final limits first (placement is in display space)
ang = np.arctan2(XY[:, 1] - c0[1], XY[:, 0] - c0[0])
dist = np.linalg.norm(XY - c0, axis=1)
pad = 0.06 * float(np.ptp(XY[:, 0]))
for t, v in zip(texts, lab_v):
    d = cen[v] - c0
    th = float(np.arctan2(d[1], d[0]))
    wedge = np.abs(np.angle(np.exp(1j * (ang - th)))) < np.deg2rad(8)
    r = max(float(np.percentile(dist[wedge], 99)) if wedge.any() else 0.0,
            float(np.percentile(np.linalg.norm(XY[variant == v] - c0, axis=1), 95)))
    t.set_position(tuple(c0 + (r + pad) * np.array([np.cos(th), np.sin(th)])))
ax.scatter([0.03], [0.97], s=10, c=NTC_GREY, transform=ax.transAxes, clip_on=False, zorder=6)   # control key
key_txt = [ax.text(0.06, 0.97, cap(CONTROL_NAME), transform=ax.transAxes, ha="left", va="center",
                   fontsize=FONT_SIZE, color=INK)]
# deterministic relaxation in display space: labels push each other apart, off cells and off the other labels'
# leaders, never into the key or the UMAP-arrow corner, and stay inside the axes
fig.canvas.draw(); rr = fig.canvas.get_renderer()
Pd = ax.transData.transform(XY)
axbb = ax.get_window_extent(rr)
step, gap = 0.25 * MM * fig.dpi, 0.5 * MM * fig.dpi
static = [(axbb.x0, axbb.y0, axbb.x0 + 0.17 * axbb.width, axbb.y0 + 0.17 * axbb.height)]   # UMAP arrows
kbs = [k.get_window_extent(rr) for k in key_txt]
static.append((axbb.x0, min(b.y0 for b in kbs) - gap, max(b.x1 for b in kbs) + gap, axbb.y1))
pos = np.array([ax.transData.transform(t.get_position()) for t in texts])
cen_d = np.array([ax.transData.transform(cen[v]) for v in lab_v])    # leader ends (display)
for _ in range(1500):
    for t, p_ in zip(texts, pos):
        t.set_position(tuple(ax.transData.inverted().transform(p_)))
    bb = np.array([[b.x0 - gap, b.y0 - gap, b.x1 + gap, b.y1 + gap]
                   for b in (t.get_window_extent(rr) for t in texts)])
    delta = np.zeros_like(pos)
    for i in range(len(texts)):
        x0, y0, x1, y1 = bb[i]
        others = [tuple(bb[j]) for j in range(len(texts)) if j != i] + static
        for (a0, b0, a1, b1) in others:
            if x0 < a1 and a0 < x1 and y0 < b1 and b0 < y1:
                v = pos[i] - np.array([(a0 + a1) / 2, (b0 + b1) / 2])
                delta[i] += v / (np.linalg.norm(v) + 1e-9) * step
        for j in range(len(texts)):                   # off every other label's leader (centroid -> label)
            if j != i and _seg_hits_box(cen_d[j], pos[j], (x0, y0, x1, y1)):
                a_, b_ = cen_d[j], pos[j]
                t_ = np.clip(np.dot(pos[i] - a_, b_ - a_) / max(np.dot(b_ - a_, b_ - a_), 1e-9), 0, 1)
                v = pos[i] - (a_ + t_ * (b_ - a_))
                if np.linalg.norm(v) < 1e-6:
                    v = np.array([-(b_ - a_)[1], (b_ - a_)[0]])
                delta[i] += v / (np.linalg.norm(v) + 1e-9) * 2 * step
        inside = (Pd[:, 0] > x0) & (Pd[:, 0] < x1) & (Pd[:, 1] > y0) & (Pd[:, 1] < y1)
        if inside.any():
            v = pos[i] - Pd[inside].mean(0)
            delta[i] += v / (np.linalg.norm(v) + 1e-9) * step
    if not delta.any():
        break
    pos = pos + delta
    hw, hh = (bb[:, 2] - bb[:, 0]) / 2, (bb[:, 3] - bb[:, 1]) / 2
    pos[:, 0] = np.clip(pos[:, 0], axbb.x0 + hw, axbb.x1 - hw)
    pos[:, 1] = np.clip(pos[:, 1], axbb.y0 + hh, axbb.y1 - hh)


def _segs_cross(p1, p2, q1, q2):                      # do the segments p1-p2 and q1-q2 cross?
    d = lambda a, b, c: (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    return (d(p1, p2, q1) * d(p1, p2, q2) < 0) and (d(q1, q2, p1) * d(q1, q2, p2) < 0)


def _free(i, p_):
    """Can label i sit at p_ (display)? No cells, no other label or leader, its own leader over no other label, inside
    the axes and clear of the key / arrow corner."""
    texts[i].set_position(tuple(ax.transData.inverted().transform(p_)))
    b = texts[i].get_window_extent(rr)
    b = (b.x0 - gap, b.y0 - gap, b.x1 + gap, b.y1 + gap)
    if b[0] < axbb.x0 - 2.0 * MM * fig.dpi or b[1] < axbb.y0 or b[2] > axbb.x1 or b[3] > axbb.y1:
        return False                                   # (left: the margin the UMAP2 label already takes)
    if ((Pd[:, 0] > b[0]) & (Pd[:, 0] < b[2]) & (Pd[:, 1] > b[1]) & (Pd[:, 1] < b[3])).any():
        return False
    for j in range(len(texts)):
        if j == i:
            continue
        o = texts[j].get_window_extent(rr)
        o = (o.x0, o.y0, o.x1, o.y1)
        if (b[0] < o[2] and o[0] < b[2] and b[1] < o[3] and o[1] < b[3]) or _seg_hits_box(cen_d[j], pos[j], b) \
                or _seg_hits_box(cen_d[i], p_, o) or _segs_cross(cen_d[i], p_, cen_d[j], pos[j]):
            return False
    return not any(b[0] < s_[2] and s_[0] < b[2] and b[1] < s_[3] and s_[1] < b[3] for s_ in static)


for i in range(len(texts)):                           # a label still on cells: the nearest free spot (spiral search)
    texts[i].set_position(tuple(ax.transData.inverted().transform(pos[i])))
    b = texts[i].get_window_extent(rr)
    if not ((Pd[:, 0] > b.x0) & (Pd[:, 0] < b.x1) & (Pd[:, 1] > b.y0) & (Pd[:, 1] < b.y1)).any():
        continue
    for rad in np.arange(1.0, 25.0, 0.5) * MM * fig.dpi:     # rings around the variant's centroid, nearest
        hit = next((cen_d[i] + rad * np.array([np.cos(a_), np.sin(a_)])   # first: the shortest leader
                    for a_ in np.deg2rad(np.arange(0, 360, 6))
                    if _free(i, cen_d[i] + rad * np.array([np.cos(a_), np.sin(a_)]))), None)
        if hit is not None:
            print(f"  moved {lab_v[i]} off cells: {rad / (MM * fig.dpi):.1f} mm from its centroid", flush=True)
            pos[i] = hit
            break
    texts[i].set_position(tuple(ax.transData.inverted().transform(pos[i])))
bb = [t.get_window_extent(rr) for t in texts]         # report any label still on another label's leader
bad = [(lab_v[i], lab_v[j]) for i in range(len(texts)) for j in range(len(texts))
       if i != j and _seg_hits_box(cen_d[j], pos[j], (bb[i].x0, bb[i].y0, bb[i].x1, bb[i].y1))]
print(f"labels on another label's leader: {bad or 'none'}", flush=True)
for t, v, p_ in zip(texts, lab_v, pos):               # final labels with a leader to the variant's centroid
    t.remove()
    ax.annotate(v, xy=tuple(cen[v]), xytext=tuple(ax.transData.inverted().transform(p_)), textcoords="data",
                ha="center", va="center", fontsize=FONT_SIZE,
                fontweight="normal", zorder=5,
                bbox=dict(boxstyle="square,pad=0.1", fc="none", ec="none"),   # (a bbox: the leader starts at the
                arrowprops=dict(arrowstyle="-", color="#606163", lw=0.5, shrinkA=0.5, shrinkB=1.5))   # text's edge)

ax.set_xticks([]); ax.set_yticks([])
for s in ax.spines.values():
    s.set_visible(False)

# small UMAP axis arrows in the bottom-left corner (embedding orientation cue)
_ax0, _ay0, _aL = 0.02, 0.02, 0.12
ax.annotate("", (_ax0 + _aL, _ay0), (_ax0, _ay0), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9))
ax.annotate("", (_ax0, _ay0 + _aL), (_ax0, _ay0), xycoords="axes fraction",
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9))
_o = 0.03                                             # keeps the two axis labels apart
ax.text(_ax0 + _aL / 2 + _o, _ay0 - 0.012, "UMAP1", transform=ax.transAxes, ha="center", va="top",
        fontsize=FONT_SIZE, color=INK)
ax.text(_ax0 - 0.012, _ay0 + _aL / 2 + _o, "UMAP2", transform=ax.transAxes, ha="right", va="center",
        fontsize=FONT_SIZE, color=INK, rotation=90)
save_pdf(fig, f"{OUT}/{STEM}.pdf")
print("DONE ->", OUT, flush=True)
