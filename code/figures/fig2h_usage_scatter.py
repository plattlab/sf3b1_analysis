#!/usr/bin/env python
"""Extended Data Fig 4g — per-cell usage shifts of the cluster programs in the three Fig 2h clusters.

Rows: programs p8, p9, p10; columns: the Fig 2g consensus clusters (t = 0.9 in the 70 % cell-subsampling
co-clustering) named by a member — G241*|d4, K700E|d4, A1076V|d6 (clusters 1 | 5 | 2) — each in the colour of its
program (p9 purple, p8 green, p10 blue). Thin lines: each variant-day profile of the cluster, the quantiles 5 %, 10 %,
..., 95 % of the usage of its Mixscape KO cells minus those of the same day's control (intergenic) cells; thick line:
their median. Usage = the per-cell cNMF usage proportion (rows renormalised to 1).

Inputs: the cNMF usage (usage.k_15.dt_0_35.tsv), the cells' obs (nb3 h5ad, backed='r', no expression load), the Fig 2g
assignments. Outputs (<figure folder>/ed4g_usage_shift/): the PDF; fig2h_usage_shift_clusters_<ids>_linear_J_summary.tsv
(per cluster and program: KO cells, mean usage vs the controls re-weighted to the cluster's day mix, fraction of the
cluster's cells above the controls' 90th percentile) and ..._profiles.tsv (per profile: mean / median usage difference
vs the same-day controls).

  python code/figures/fig2h_usage_scatter.py
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, panels_base, cnmf_base, PANELS_SUBDIR,
                         PROGRAM_LABEL, FONT_SIZE, GREY_D, GREEN, PURPLE, BLUE, pname, panel_dir)

apply_manuscript_style()
CN = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
ADATA = f"{output_base()}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad"
V = f"{panels_base()}/{PANELS_SUBDIR}"
OUT = f"{V}/{panel_dir('fig2h_usage_scatter')}"
os.makedirs(OUT, exist_ok=True)

ASSIGN = f"{V}/{panel_dir('fig2e_data_clusters')}/fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv"
ANCH = ["G241*|d4", "K700E|d4", "A1076V|d6"]          # the clusters, named by a member profile (ids are arbitrary)
PROGS = [7, 8, 9]                                     # rows: p8, p9, p10 (cNMF's 0-based ids)
PW, PH = 56.0, 116.0                                  # panel size, mm
PROG_COL = {7: GREEN, 8: PURPLE, 9: BLUE}

# ── data ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
import scanpy as sc
usage = pd.read_csv(f"{CN}/usage.k_15.dt_0_35.tsv", sep="\t", index_col=0)
usage = usage.div(usage.sum(1), axis=0)                        # per-cell proportions (no-op if already normalised)
obs = sc.read_h5ad(ADATA, backed="r").obs.copy()
common = obs.index.intersection(usage.index)
obs, usage = obs.loc[common], usage.loc[common]
day = obs["day"].astype(str).values
pert = obs["perturbation"].astype(str).values
ntc = obs["perturbation_type"].astype(str).values == "NTC"
ko = obs["mixscape_class_global"].astype(str).values == "KO"

A = pd.read_csv(ASSIGN, sep="\t")
cid = A.set_index("profile")["cluster"]
CLUST = [int(cid[a]) for a in ANCH]
CCOL = {c: PROG_COL[p] for c, p in zip(CLUST, (8, 7, 9))}      # each cluster in its program's colour: p9 | p8 | p10
cells = {}
for c in CLUST:
    m = np.zeros(len(obs), bool)
    for r in A[A["cluster"] == c].itertuples():
        m |= ko & (pert == r.variant) & (day == r.day)
    cells[c] = m
    print(f"cluster {c}: {m.sum()} SP cells from {', '.join(A[A['cluster'] == c]['profile'])}", flush=True)
DAYS = sorted(set(day[np.any([cells[c] for c in CLUST], axis=0)]))
ctrl = ntc & np.isin(day, DAYS)
print(f"controls: {ctrl.sum()} intergenic cells on {DAYS}", flush=True)
PROF = {c: [(r.profile, ko & (pert == r.variant) & (day == r.day), r.day) for r in A[A["cluster"] == c].itertuples()]
        for c in CLUST}


def ctrl_weights(c):
    """Control-cell weights matching cluster c's day mix: f_cluster(day) / f_control(day)."""
    dc = pd.Series(day[ctrl]).value_counts(normalize=True)
    dk = pd.Series(day[cells[c]]).value_counts(normalize=True)
    return pd.Series(day[ctrl]).map(lambda d: dk.get(d, 0.0) / dc[d]).values


U = {p: usage[f"program_{p}"].values for p in PROGS}

# ── summary ───────────────────────────────────────────────────────────────────────────────────────────────────────────
rows = []
for c in CLUST:
    w = ctrl_weights(c)
    for p in PROGS:
        uc, uk = U[p][ctrl], U[p][cells[c]]
        o = np.argsort(uc); cw = np.cumsum(w[o]) / w.sum()
        q90 = uc[o][np.searchsorted(cw, 0.9)]
        rows.append(dict(cluster=c, program=pname(p), n=int(cells[c].sum()), mean_cluster=uk.mean(),
                         mean_ctrl_daymatched=np.average(uc, weights=w), frac_above_ctrl_q90=(uk > q90).mean()))
S = pd.DataFrame(rows)
print(S.to_string(index=False, float_format=lambda x: f"{x:.4f}"), flush=True)
prow = []                                                       # per profile: mean difference vs same-day controls
for c in CLUST:
    for name, m, d in PROF[c]:
        for p in PROGS:
            v = U[p]
            prow.append(dict(cluster=c, profile=name, program=pname(p), n=int(m.sum()),
                             diff_mean=v[m].mean() - v[ctrl & (day == d)].mean(),
                             diff_median=np.median(v[m]) - np.median(v[ctrl & (day == d)])))
PS = pd.DataFrame(prow)
print(PS.to_string(index=False, float_format=lambda x: f"{x:+.4f}"), flush=True)
STEM = f"{OUT}/fig2h_usage_shift_clusters_{'_'.join(map(str, CLUST))}_linear_J"
PS.to_csv(f"{STEM}_profiles.tsv", sep="\t", index=False)
S.to_csv(f"{STEM}_summary.tsv", sep="\t", index=False)

QS = np.linspace(0.05, 0.95, 19)                                # quantiles of the shift curves


def shifts(p, c):
    """Each variant-day profile of cluster c: usage quantiles QS minus those of its own day's controls."""
    return [np.quantile(U[p][m], QS) - np.quantile(U[p][ctrl & (day == d)], QS) for _, m, d in PROF[c]]


# ── figure: programs (rows) x clusters (columns) ──────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(PW * MM, PH * MM))
nr, nc = len(PROGS), len(CLUST)
LM, RM, TM, BM, G = 8.5 * MM, 2.0 * MM, 8.0 * MM, 9 * MM, 2.5 * MM
RG = 8.0 * MM                                                   # between rows: x ticks + the next row's program title
fw, fh = PW * MM, PH * MM
cw_ = (fw - LM - RM - G * (nc - 1)) / nc
ch_ = (fh - TM - BM - RG * (nr - 1)) / nr
SHIFT_YL = {}
for p in PROGS:                                                 # one y range per program row
    dd = [d_ for c in CLUST for d_ in shifts(p, c)]
    lo, hi = np.min(dd), np.max(dd); pad = 0.06 * (hi - lo)
    SHIFT_YL[p] = (lo - pad, hi + pad)
for i, p in enumerate(PROGS):
    for j, c in enumerate(CLUST):
        ax = fig.add_axes([(LM + j * (cw_ + G)) / fw, (fh - TM - (i + 1) * ch_ - i * RG) / fh, cw_ / fw, ch_ / fh])
        D_ = shifts(p, c)
        for d_ in D_:
            ax.plot(QS, d_, color=CCOL[c], lw=0.4, alpha=0.5)
        ax.plot(QS, np.median(D_, 0), color=CCOL[c], lw=1.2)
        ax.axhline(0, color=GREY_D, lw=0.5, zorder=0)
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"])
        _tl = ax.get_xticklabels(); _tl[0].set_ha("left"); _tl[-1].set_ha("right")
        ax.set_ylim(*SHIFT_YL[p])
        if j:
            ax.set_yticklabels([])
        ax.tick_params(labelsize=FONT_SIZE, length=1.5, pad=1)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        if i == 0:                                              # cluster names above the first row's program title
            ax.text(0.5, 1.0 + 4.2 * MM / ch_, f"Cluster {c}", transform=ax.transAxes, ha="center", va="bottom",
                    fontsize=FONT_SIZE, color=CCOL[c])
        if j == 0:                                              # program title over the row, left-aligned
            ax.text(0.0, 1.0 + 0.8 * MM / ch_, f"{pname(p)} · {PROGRAM_LABEL[p]}", transform=ax.transAxes, ha="left",
                    va="bottom", fontsize=FONT_SIZE, color=PROG_COL[p])
        if i == nr - 1:
            ax.set_xlabel("Quantile", fontsize=FONT_SIZE, labelpad=1)
        if j == 0:
            ax.set_ylabel("Δ usage", fontsize=FONT_SIZE, labelpad=1)
save_pdf(fig, f"{STEM}.pdf")
print("DONE ->", OUT, flush=True)
