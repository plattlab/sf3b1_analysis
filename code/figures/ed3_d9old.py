#!/usr/bin/env python
"""Extended Data Fig 4 a, b, e — the held-out d9 replicate library ('d9old', 35,147 cells): projected onto the fixed
cNMF spectra with cNMF's own preprocessing (raw counts / training gene SD; project_biol_replicate.py) and regressed
on the KO cells as at d9 (8_d9old_validation.ipynb), against the main d9 results.
  a  ed4abe_d9old_scatter.pdf         beta(d9) vs beta(replicate) for every variant x program pair tested in both;
                                      filled = BH < 0.05 at d9, ringed red = also BH < 0.05 in the replicate with the
                                      same sign (replicated), ringed blue = a d9 hit whose sign flipped; identity line.
  b  ed4abe_d9old_per_program.pdf     per-program Pearson r between the d9 and replicate betas across the shared
                                      variants, programs p1 -> p15. Descriptive: no significance test.
  e  ed4abe_d9old_similarity.pdf      variant similarity in both libraries: Pearson r between the variants' 15-program
                                      beta profiles, lower triangle = d9, upper triangle = replicate (same variant
                                      order: average linkage on the mean of the two similarity matrices), diagonal =
                                      the same variant across the libraries; agreement of the triangles = Mantel r
                                      (label permutation).
  + TSVs of the labelled points, the sign flips, the per-program r and the similarity matrix.
Panels a and b are 76 x 45.5 mm, e 63 x 58 mm, their axes on the ED4 row grid (AX, mm). Reads small TSVs (nb6
approach-1 regression, nb8 replicate regression):
  python code/figures/ed3_d9old.py      (SF3B1_PANELS_SUBDIR = the figure folder)
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import pearsonr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, panel_dir, panel_file,
                         FONT_SIZE, INK, ax_mm, pname, prog_order, CMAP_SIM, BLUE, RED, GREY, LAB_R_BETA,
                         LAB_R_BETA_REP)

apply_manuscript_style()
B = output_base()
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed3_d9old')}"
os.makedirs(OUT, exist_ok=True)
# ED4 row grid: panels a and b are FW x FH mm, e is MW x MH mm, each with its axes at AX[<panel>] = 'L,B,W,H' mm (all
# with bottom 14.5 mm), saved at exact size so that the rows line up when assembled
FW, FH = 76.0, 45.5
MW, MH = 63.0, 58.0
AX = {"scatter": "13,14.5,29,29", "bars": "11,14.5,62,29", "match": "16,14.5,39,39"}


def panel(key):
    fig = plt.figure(figsize=((MW if key == "match" else FW) * MM, (MH if key == "match" else FH) * MM))
    return fig, ax_mm(fig, AX[key])


ALPHA = 0.05

d9 = pd.read_csv(f"{B}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv", sep="\t")
d9 = d9[d9["day"] == "d9"]
old = pd.read_csv(f"{B}/8_d9old_validation/regression/d9old_regression.tsv", sep="\t")
m = d9.merge(old, on=["perturbation", "program"], suffixes=("_d9", "_old"))
m["sig_d9"] = m["pvalue_adj_bh_d9"] < ALPHA
m["sig_old"] = m["pvalue_adj_bh_old"] < ALPHA
m["repl"] = m["sig_d9"] & m["sig_old"] & (np.sign(m["beta_d9"]) == np.sign(m["beta_old"]))
r, p = pearsonr(m["beta_d9"], m["beta_old"])
slope = np.polyfit(m["beta_d9"], m["beta_old"], 1)[0]
nh, nrep = int(m["sig_d9"].sum()), int(m["repl"].sum())
flip = m["sig_d9"] & (np.sign(m["beta_d9"]) != np.sign(m["beta_old"]))
print(f"{len(m)} pairs, {m['perturbation'].nunique()} variants: r = {r:.2f} (p = {p:.1e}), slope {slope:.2f}; "
      f"d9 hits {nh}, replicated {nrep}; hits with opposite sign in the replicate {int(flip.sum())} "
      f"(of which BH < 0.05 there: {int((flip & m['sig_old']).sum())})", flush=True)
fmt = lambda v: f"{v:g}".replace("-", "−")

# ── a: scatter ──────────────────────────────────────────────────────────────────────
fig, ax = panel("scatter")
lim = float(np.ceil(max(m["beta_d9"].abs().max(), m["beta_old"].abs().max()) * 2) / 2)
ax.plot([-1.1 * lim, 1.1 * lim], [-1.1 * lim, 1.1 * lim], color=GREY, lw=0.5, ls=(0, (2.5, 1.5)), zorder=0)
ax.axhline(0, color="#D6D7D7", lw=0.5, zorder=0); ax.axvline(0, color="#D6D7D7", lw=0.5, zorder=0)
ns = m[~m["sig_d9"]]
ax.scatter(ns["beta_d9"], ns["beta_old"], s=6, facecolors="none", edgecolors=GREY, linewidths=0.4, zorder=2)
hs = m[m["sig_d9"]]
ax.scatter(hs["beta_d9"], hs["beta_old"], s=7, color=INK, linewidths=0, zorder=3)
rp = m[m["repl"]]
ax.scatter(rp["beta_d9"], rp["beta_old"], s=22, facecolors="none", edgecolors=RED, linewidths=0.6, zorder=4)
fp = hs[np.sign(hs["beta_d9"]) != np.sign(hs["beta_old"])]      # d9 hits whose sign flipped in the replicate
ax.scatter(fp["beta_d9"], fp["beta_old"], s=22, facecolors="none", edgecolors=BLUE, linewidths=0.6, zorder=4)
pad = 0.08 * lim                                               # markers at +/-lim stay whole
ax.set_xlim(-lim - pad, lim + pad); ax.set_ylim(-lim - pad, lim + pad)
ax.set_xticks(np.arange(-lim, lim + 1e-9, 0.5)); ax.set_yticks(np.arange(-lim, lim + 1e-9, 0.5))
ax.set_xlabel("β, d9"); ax.set_ylabel("β, d9 replicate")
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fmt(v)))
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fmt(v)))
rh = pearsonr(hs["beta_d9"], hs["beta_old"])[0]               # correlation on the d9 hits only
print(f"d9 hits: r = {rh:.2f} (n = {len(hs)})", flush=True)
ax.text(1.04, 1.0, f"r = {rh:.2f}\nd9 hits\n(n = {len(hs)})", transform=ax.transAxes, ha="left", va="top",
        fontsize=FONT_SIZE, linespacing=1.1)
ax.legend(handles=[Line2D([0], [0], marker="o", ls="none", color=INK, ms=2.6, label=f"d9 hit\n({nh})"),
                   Line2D([0], [0], marker="o", ls="none", mfc="none", mec=RED, ms=4.2, mew=0.6,
                          label=f"Replicated\n({nrep})"),
                   Line2D([0], [0], marker="o", ls="none", mfc="none", mec=BLUE, ms=4.2, mew=0.6,
                          label=f"Sign flip\n({len(fp)})")],
          loc="lower left", bbox_to_anchor=(1.02, 0.0), frameon=False, fontsize=FONT_SIZE, handlelength=0.8,
          handletextpad=0.4, borderaxespad=0.0, labelspacing=0.6)    # right of the axes, clear of the data
for s in ("top", "right"):
    ax.spines[s].set_visible(False)


def _seg_hits_box(x0_, y0_, x1_, y1_, q, n=16):
    t_ = np.linspace(0, 1, n)
    xs, ys = x0_ + t_ * (x1_ - x0_), y0_ + t_ * (y1_ - y0_)
    return bool(np.any((xs > q[0]) & (xs < q[2]) & (ys > q[1]) & (ys < q[3])))


def place_labels(ax, pts, texts, obstacles, radii=(1.6, 2.4, 3.2, 4.2, 5.4, 6.8, 8.4, 10.2, 12.2, 14.4), step=15,
                 margin=0.4, taken=()):
    """Greedy in-axes label placement in mm space: for each point (in priority order) try anchors on rings around it
    and keep the one whose text box stays inside the axes, covers the fewest points, never overlaps a placed label
    and has the shortest leader; a thin leader is drawn when the label sits away from its point."""
    fig = ax.figure
    fig.canvas.draw()
    r_ = fig.canvas.get_renderer()
    ppm = fig.dpi / 25.4
    bb = ax.get_window_extent(r_)
    W, H = bb.width / ppm, bb.height / ppm
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    mm = lambda x, y: ((x - x0) / (x1 - x0) * W, (y - y0) / (y1 - y0) * H)
    dat = lambda u, v: (x0 + u / W * (x1 - x0), y0 + v / H * (y1 - y0))
    O = np.array([mm(x, y) for x, y in obstacles])
    boxes, out = [], []
    for t_ in taken:                                   # labels already placed by hand: occupied space
        e_ = t_.get_window_extent(r_)
        boxes.append(((e_.x0 - bb.x0) / ppm - 0.3, (e_.y0 - bb.y0) / ppm - 0.3,
                      (e_.x1 - bb.x0) / ppm + 0.3, (e_.y1 - bb.y0) / ppm + 0.3))
    box_style = dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.75)
    for (px, py), txt in zip(pts, texts):
        t = ax.text(0, 0, txt, fontsize=FONT_SIZE)
        e = t.get_window_extent(r_); t.remove()
        tw, th = e.width / ppm, e.height / ppm
        pu, pv = mm(px, py)
        best = None
        for rad in radii:
            for ang in range(0, 360, step):
                a = np.deg2rad(ang)
                au, av = pu + rad * np.cos(a), pv + rad * np.sin(a)
                ha = "left" if np.cos(a) > 0.35 else ("right" if np.cos(a) < -0.35 else "center")
                va = "bottom" if np.sin(a) > 0.35 else ("top" if np.sin(a) < -0.35 else "center")
                l = au if ha == "left" else (au - tw if ha == "right" else au - tw / 2)
                b = av if va == "bottom" else (av - th if va == "top" else av - th / 2)
                if l < margin or b < margin or l + tw > W - margin or b + th > H - margin:
                    continue
                if any(not (l + tw < q[0] or l > q[2] or b + th < q[1] or b > q[3]) for q in boxes):
                    continue
                inside = ((O[:, 0] > l - 0.6) & (O[:, 0] < l + tw + 0.6) & (O[:, 1] > b - 0.6) & (O[:, 1] < b + th + 0.6))
                # points the leader would pass close to (excluding its own point)
                seg = np.linspace(0.15, 1.0, 12)[:, None] * np.array([au - pu, av - pv])[None, :] + np.array([pu, pv])
                dmin = np.sqrt(((O[:, None, :] - seg[None, :, :]) ** 2).sum(-1)).min(1)
                own = np.hypot(O[:, 0] - pu, O[:, 1] - pv) < 0.3
                near = ((dmin < 0.9) & ~own).sum()
                if any(not (max(pu, au) < q[0] or min(pu, au) > q[2] or max(pv, av) < q[1] or min(pv, av) > q[3])
                       and _seg_hits_box(pu, pv, au, av, q) for q in boxes):
                    continue
                cost = 20.0 * inside.sum() + 10.0 * near + rad
                if best is None or cost < best[0]:
                    best = (cost, au, av, ha, va, (l - 0.3, b - 0.3, l + tw + 0.3, b + th + 0.3), rad)
            if best is not None and best[0] < rad + 1e-9:          # a clean spot at this radius: stop widening
                break
        if best is None:
            print(f"  ! no spot for label {txt}", flush=True)
            continue
        _, au, av, ha, va, box, rad = best
        boxes.append(box)
        ax.text(*dat(au, av), txt, ha=ha, va=va, fontsize=FONT_SIZE, color=INK, zorder=7, bbox=box_style)
        if rad > 1.2:                                              # leader from the marker edge to the label
            du, dv = au - pu, av - pv
            n_ = np.hypot(du, dv)
            ax.plot(*zip(dat(pu + du / n_ * 0.9, pv + dv / n_ * 0.9), dat(au - du / n_ * 0.15, av - dv / n_ * 0.15)),
                    color=INK, lw=0.3, zorder=6, solid_capstyle="butt")
        out.append((txt, round(best[0] - rad, 1)))
    return out


# annotate: the strongest replicated effects, the largest d9 hit that did not replicate, and every d9 hit whose sign
# flipped in the replicate
lab = hs.assign(lbl=hs["perturbation"] + " " + hs["program"].map(pname),
                minabs=np.minimum(hs["beta_d9"].abs(), hs["beta_old"].abs()),
                flip=np.sign(hs["beta_d9"]) != np.sign(hs["beta_old"]))
_cand, _keep = lab[lab["repl"]].sort_values("minabs", ascending=False), []
for _i, _r in _cand.iterrows():                                  # skip points sitting on a chosen one (ambiguous)
    if all(np.hypot(_r["beta_d9"] - _cand.at[k, "beta_d9"], _r["beta_old"] - _cand.at[k, "beta_old"]) > 0.15
           for k in _keep):
        _keep.append(_i)
    if len(_keep) == 3:
        break
strong = _cand.loc[_keep]
same_nr = lab[~lab["repl"] & ~lab["flip"]]
worst = same_nr.loc[[(same_nr["beta_d9"].abs() - same_nr["beta_old"].abs()).idxmax()]]
flips = lab[lab["flip"]]
big_flip = flips.loc[[flips["beta_d9"].abs().idxmax()]]
ann = pd.concat([strong.assign(kind="strongest replicated"), worst.assign(kind="largest not replicated"),
                 big_flip.assign(kind="largest sign flip")])
flips.assign(kind="sign flipped")[["kind", "perturbation", "program", "beta_d9", "beta_old", "pvalue_adj_bh_d9",
                                   "pvalue_adj_bh_old"]].to_csv(panel_file(f"{OUT}/ed3_d9old_scatter_sign_flips.tsv"), sep="\t",
                                                                 index=False)
ann[["kind", "perturbation", "program", "beta_d9", "beta_old", "pvalue_adj_bh_d9", "pvalue_adj_bh_old"]].to_csv(
    panel_file(f"{OUT}/ed3_d9old_scatter_labels.tsv"), sep="\t", index=False)
# hand placement for the final figure (label anchor in data units, alignment); anything not listed falls back to the
# greedy placer. Re-check if the data change.
MANUAL = {"A1076V p10": (0.30, 0.99, "right", "center", None), "T358A p9": (-0.05, 0.76, "right", "center", None),
          "K741E p12": (-0.30, -0.96, "left", "center", None), "R387W p4": (-1.05, 0.09, "left", "bottom", (-0.61, 0.09)),
          "T358A p10": (0.47, -0.47, "left", "center", None)}           # last item: leader end if not the anchor
box_style = dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.75)
auto, man_txt = [], []
for _, r_ in ann.iterrows():
    if r_["lbl"] not in MANUAL:
        auto.append(r_)
        continue
    lx, ly, ha_, va_, lend = MANUAL[r_["lbl"]]
    man_txt.append(ax.text(lx, ly, r_["lbl"], ha=ha_, va=va_, fontsize=FONT_SIZE, color=INK, zorder=7, bbox=box_style))
    px_, py_ = r_["beta_d9"], r_["beta_old"]
    ex, ey = lend if lend is not None else (lx, ly)
    d = np.hypot(ex - px_, ey - py_)
    sx, sy = px_ + (ex - px_) / d * 0.065, py_ + (ey - py_) / d * 0.065   # start at the marker edge
    ax.plot([sx, ex], [sy, ey], color=INK, lw=0.3, zorder=6, solid_capstyle="butt")
if auto:
    res = place_labels(ax, [(r_["beta_d9"], r_["beta_old"]) for r_ in auto], [r_["lbl"] for r_ in auto],
                       list(zip(m["beta_d9"], m["beta_old"])), taken=man_txt)
    print("scatter labels placed automatically:", res, flush=True)
save_pdf(fig, f"{OUT}/ed3_d9old_scatter.pdf", exact=True)

# ── b: per-program replication: Pearson r across the shared variants (descriptive) ─────────────────────────────────
Xb = m.pivot(index="perturbation", columns="program", values="beta_d9")
Yb = m.pivot(index="perturbation", columns="program", values="beta_old").reindex(index=Xb.index, columns=Xb.columns)
Xs = ((Xb - Xb.mean()) / Xb.std(ddof=0)).values
Ys = ((Yb - Yb.mean()) / Yb.std(ddof=0)).values
r_obs = (Xs * Ys).mean(0)                                        # Pearson r per program
pr = pd.DataFrame({"p": [int(c.split("_")[1]) for c in Xb.columns], "r": r_obs}).set_index("p")
pr = pr.loc[[p_ for p_ in prog_order() if p_ in pr.index]].reset_index()   # programs p1 -> p15
pr.to_csv(panel_file(f"{OUT}/ed3_d9old_per_program.tsv"), sep="\t", index=False)
print(f"b: {len(Xb)} variants; per-program r {pr['r'].min():.2f} to {pr['r'].max():.2f} (mean {r_obs.mean():.2f})",
      flush=True)
fig, ax = panel("bars")                                          # programs on x, p1 -> p15
x = np.arange(len(pr))
ax.bar(x, pr["r"], color=INK, width=0.7, zorder=2)
n_under = max(1, int(round(0.32 * len(pr))))                     # headroom when the bars at both ends (a third of the
top = 1.0 if min(pr["r"].iloc[:n_under].max(), pr["r"].iloc[-n_under:].max()) <= 0.8 else 1.15   # axis) pass 0.8
ax.set_xticks(x); ax.set_xticklabels([pname(p_) for p_ in pr["p"]], rotation=90, fontsize=FONT_SIZE)
ax.axhline(0, color=INK, lw=0.4, zorder=3)
ax.set_xlim(-0.6, len(pr) - 0.4)
ax.set_ylim(min(-0.3, pr["r"].min() - 0.05), top)
ax.set_yticks([0, 0.5, 1])                                       # short tick labels keep the y title inside the grid
ax.set_ylabel(LAB_R_BETA_REP)
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: fmt(v)))
ax.tick_params(axis="x", length=0, pad=1.5)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
save_pdf(fig, f"{OUT}/ed3_d9old_per_program.pdf", exact=True)

# ── e: variant-similarity structure: lower triangle d9, upper triangle replicate, diagonal = same variant ─────────
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

A = m.pivot(index="perturbation", columns="program", values="beta_d9")
Bo = m.pivot(index="perturbation", columns="program", values="beta_old").reindex(index=A.index, columns=A.columns)
nv = len(A)
Ca, Cb = np.corrcoef(A.values), np.corrcoef(Bo.values)          # variant x variant, within each library
Cx = np.corrcoef(A.values, Bo.values)[:nv, nv:]                 # d9 profile vs replicate profile
iu = np.triu_indices(nv, 1)
mantel = pearsonr(Ca[iu], Cb[iu])[0]
rng = np.random.default_rng(0)
null = []
for _ in range(20000):
    q = rng.permutation(nv)
    null.append(pearsonr(Ca[iu], Cb[np.ix_(q, q)][iu])[0])
pm = (np.sum(np.array(null) >= mantel) + 1) / (len(null) + 1)
same = float(np.diag(Cx).mean())
o = leaves_list(linkage(squareform(1 - (Ca + Cb) / 2, checks=False), method="average"))
var = [A.index[i] for i in o]
M = np.full((nv, nv), np.nan)
for i in range(nv):
    for j in range(nv):
        M[i, j] = Ca[o[i], o[j]] if i > j else (Cb[o[i], o[j]] if i < j else Cx[o[i], o[i]])
pd.DataFrame(M, index=var, columns=var).to_csv(panel_file(f"{OUT}/ed3_d9old_similarity.tsv"), sep="\t")
print(f"similarity structure: Mantel r = {mantel:.2f} (label permutation p = {pm:.1e}, 55 variant pairs); "
      f"same variant across libraries mean r = {same:.2f}", flush=True)

fig, ax = panel("match")
fw, fh = MW * MM, MH * MM
LM, BM, side = (float(v) * MM for v in AX["match"].split(",")[:3])
im = ax.imshow(M, cmap=CMAP_SIM, vmin=-1, vmax=1, interpolation="nearest", aspect="auto")   # similarity
for i in range(nv):                                              # diagonal = same variant, d9 vs replicate
    ax.add_patch(plt.Rectangle((i - 0.5, i - 0.5), 1, 1, fill=False, ec=INK, lw=0.6))
ax.set_xticks(range(nv)); ax.set_xticklabels(var, rotation=90, fontsize=FONT_SIZE)
ax.set_yticks(range(nv)); ax.set_yticklabels(var, fontsize=FONT_SIZE)
ax.tick_params(length=0, pad=1)
ax.set_ylabel("d9", labelpad=1.5)                                # the triangles named on the axes they touch:
ax.text(0.5, 1.0 + 1.0 * MM / ax.get_position().height / fh, "Replicate", transform=ax.transAxes,   # lower = d9
        ha="center", va="bottom", fontsize=FONT_SIZE)                # (left), upper = replicate (top)
ax.set_xlabel(f"Mantel r = {mantel:.2f}, " + ("p < 0.001" if pm < 0.001 else f"p = {pm:.3f}"), labelpad=1.5)
for sp in ax.spines.values():
    sp.set_edgecolor("#A8A9AA"); sp.set_linewidth(0.4)
cx = (LM + side + 2.6 * MM)
cbh = side * 0.6
cy = BM + (side - cbh) / 2
cax = fig.add_axes([(cx - 0.8 * MM) / fw, cy / fh, 1.6 * MM / fw, cbh / fh])
cb = fig.colorbar(im, cax=cax, ticks=[]); cb.outline.set_linewidth(0.3)
fig.text(cx / fw, (cy + cbh + 0.5 * MM) / fh, "1", ha="center", va="bottom", fontsize=FONT_SIZE)
fig.text(cx / fw, (cy - 0.5 * MM) / fh, fmt(-1), ha="center", va="top", fontsize=FONT_SIZE)
fig.text((cx + 1.4 * MM) / fw, (cy + cbh / 2) / fh, LAB_R_BETA, ha="left", va="center", fontsize=FONT_SIZE,
         rotation=90)
save_pdf(fig, f"{OUT}/ed3_d9old_similarity.pdf", exact=True)
print("DONE ->", OUT, flush=True)
