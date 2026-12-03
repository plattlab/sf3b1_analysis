#!/usr/bin/env python
"""Fig 2h and Extended Data Fig 4f — program genes across the members of three Fig 2g clusters.

Columns: the variant-day profiles of the Fig 2g consensus clusters (t = 0.9 in the 70 % cell-subsampling
co-clustering; fig2e_data_clusters.py) named by a member — G241*|d4, K700E|d4, A1076V|d6 (clusters 1 | 5 | 2) — in the
cluster heatmap's left-to-right order, with the day as a colour strip under each column. Blocks top -> bottom: programs
p9, p8, p10. Colour = the Wilcoxon log2 fold change (LFC) of the profile's Mixscape KO cells vs that day's controls
(5_DE_analysis/sc_effect_sizes/sc_de_mixscape_ko_only_<day>_lfc_wide.tsv).

  Fig 2h: one row per gene set — each program's first 5 significant (q < 0.05) positive-NES gene sets of the program
    annotation (preranked GSEA; GO / Reactome non-redundant, Hallmark; by FDR, then NES, then name); value = the median
    LFC of the set's top 10 leading-edge genes by gene_spectra_score.
  ED4 f: one row per gene — each program's top 12 genes by gene_spectra_score; a dot where the gene is differentially
    expressed in that profile (Wilcoxon vs the day's controls, BH over genes, adjusted p < 0.05; ..._padj_wide.tsv).

Outputs: <figure folder>/fig2h_signature_heatmap/ and ed4f_top_genes/: the PDF and <stem>_rows.tsv (the rows with their
genes, spectra rank and significant sets); ED4 f also <stem>_de_padj.tsv (the adjusted p values behind the dots).

  python code/figures/fig2_signature_heatmap.py          # Fig 2h
  python code/figures/fig2_signature_heatmap.py ed4f     # ED4 f
"""
import os
import sys
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from matplotlib.transforms import blended_transform_factory

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import (apply_manuscript_style, MM, save_pdf, output_base, panels_base, cnmf_base, PANELS_SUBDIR,
                         PROGRAM_LABEL, DAYCOL, score_annot_base, term_label, CMAP_EFFECT, pname, FONT_SIZE, INK,
                         CONTROL_NAME, panel_dir, panel_file)

if sys.argv[1:] not in ([], ["ed4f"]):
    sys.exit("usage: fig2_signature_heatmap.py [ed4f]")
ED4F = sys.argv[1:] == ["ed4f"]                       # ED4 f: gene rows with DE dots; Fig 2h: gene-set rows
apply_manuscript_style()
CN = f"{cnmf_base()}/cnmf_module_analysis_d4d6d9/cnmf"
V = f"{panels_base()}/{PANELS_SUBDIR}"
TAG = "consensus0.9_70pct"                            # the Fig 2g consensus clusters (t = 0.9, 70 % subsamples)
ASSIGN = f"{V}/{panel_dir('fig2e_data_clusters')}/fig2g_dataclusters_gated_{TAG}_assignments.tsv"
ANCHORS = ["G241*|d4", "K700E|d4", "A1076V|d6"]       # the clusters, named by a member profile (ids are arbitrary)
OUT = f"{V}/{panel_dir('fig2_signature_heatmap_ed4f' if ED4F else 'fig2_signature_heatmap')}"
os.makedirs(OUT, exist_ok=True)
DAYS = ["d4", "d6", "d9"]
BLK = [(p, "top" if ED4F else "setlvl") for p in (8, 7, 9)]   # blocks top -> bottom: p9, p8, p10 (cNMF's 0-based ids)
BP = [p for p, _ in BLK]
BIDX = list(range(len(BLK)))
NGENE = 12                                            # ED4 f: genes per program
LE_NSETS, LE_PER = 5, 10                              # Fig 2h: sets per program, leading-edge genes per set
SETLAB_MM, SETLAB_WRAP = 25.0, 21                     # Fig 2h: width of the set names (mm), their line length
PW, PH = (57.0, 111.5) if ED4F else (68.0, 106.0)     # panel size, mm
DE_FDR = 0.05 if ED4F else 0.0                        # ED4 f: DE dots at adjusted p < DE_FDR

W = pd.read_csv(f"{CN}/spectra_scores.k_15.dt_0_35.tsv", sep="\t", index_col=0)
W.index = [int(str(i).replace("program_", "")) for i in W.index]
# Per program, the significant (q < 0.05) positive-NES non-redundant gene sets that name a part of its label in
# Supplementary Table 4 (column in_label_sets of the ED4 f rows table):
#   p8 'ISR/AA metabolism': ISR = the GO ISR term, stress-induced transcription (ATF4/DDIT3/ATF3), starvation (GO,
#      Reactome; Reactome's GCN2 set is pruned into it), HRI; AA metabolism = AA metabolic process, AA import / transport
#      (GO, Reactome), regulation of AA transport, tRNA aminoacylation, serine biosynthesis.
#   p9 'TGF-β/chromatin regulation': TGF-β = Hallmark TGF-β, Reactome BMP; chromatin = protein (histone) demethylase,
#      H3K4 methyltransferase, dosage compensation, DNA-methylation-dependent heterochromatin, WDR5 complexes, HDMs.
#   p10 'morphogenesis': the morphogenesis sets.
LABEL_TERMS = {
    7: ["GOBP_INTEGRATED_STRESS_RESPONSE_SIGNALING", "GOBP_REGULATION_OF_DNA_TEMPLATED_TRANSCRIPTION_IN_RESPONSE_TO_STRESS",
        "GOBP_RESPONSE_TO_STARVATION", "REACTOME_CELLULAR_RESPONSE_TO_STARVATION",
        "REACTOME_RESPONSE_OF_EIF2AK1_HRI_TO_HEME_DEFICIENCY",
        "GOBP_AMINO_ACID_METABOLIC_PROCESS", "GOBP_AMINO_ACID_IMPORT_ACROSS_PLASMA_MEMBRANE",
        "GOBP_REGULATION_OF_AMINO_ACID_TRANSPORT", "REACTOME_TRNA_AMINOACYLATION",
        "REACTOME_AMINO_ACID_TRANSPORT_ACROSS_THE_PLASMA_MEMBRANE", "REACTOME_SERINE_BIOSYNTHESIS"],
    8: ["HALLMARK_TGF_BETA_SIGNALING", "REACTOME_SIGNALING_BY_BMP",
        "GOMF_PROTEIN_DEMETHYLASE_ACTIVITY", "GOMF_HISTONE_H3K4_METHYLTRANSFERASE_ACTIVITY", "GOBP_DOSAGE_COMPENSATION",
        "GOBP_REGULATION_OF_DNA_METHYLATION_DEPENDENT_HETEROCHROMATIN_FORMATION",
        "REACTOME_FORMATION_OF_WDR5_CONTAINING_HISTONE_MODIFYING_COMPLEXES", "REACTOME_HDMS_DEMETHYLATE_HISTONES"],
    9: ["GOBP_EMBRYONIC_HINDLIMB_MORPHOGENESIS", "GOBP_BODY_MORPHOGENESIS", "GOBP_EMBRYONIC_FORELIMB_MORPHOGENESIS"],
}


def top_genes(p, n):
    return [g for g in W.loc[p].sort_values(ascending=False).index if not g.startswith("DEPRECATED_")][:n]


def sig_sets(p):
    """[(library, term, FDR, NES, leading-edge genes by score)] of program p's significant positive-NES sets (GO /
    Reactome non-redundant, Hallmark), ordered by FDR, then larger NES, then name."""
    A_ = score_annot_base()
    out = []
    for lib, f in (("GO", "go_fgsea/go_fgsea_all_programs_score_pruned.tsv"),
                   ("Hallmark", "hallmark_fgsea/hallmark_fgsea_all_programs_score.tsv"),
                   ("Reactome", "reactome_fgsea/reactome_fgsea_all_programs_score_pruned.tsv")):
        t = pd.read_csv(f"{A_}/{f}", sep="\t")
        t = t[(t["program"] == f"program_{p}") & (t["NES"] > 0) & (t["FDR q-val"] < 0.05)]
        for r in t.itertuples():
            le = [g for g in str(r.Lead_genes).split(";") if g in W.columns and not g.startswith("DEPRECATED_")]
            out.append((lib, r.Term, float(r._6), float(r.NES), sorted(le, key=lambda g: -W.at[p, g])))
    return sorted(out, key=lambda s: (s[2], -s[3], s[1]))


def short_term(t):
    """Display name of a set (Fig 2h rows): term_label with long phrases shortened (<= 2 lines at 7 pt)."""
    s = term_label(t)
    for a, b in (("endoplasmic reticulum", "ER"), ("Endoplasmic reticulum", "ER"), ("regulation of", "reg. of"),
                 ("Regulation of", "Reg. of"), ("DNA templated", "DNA-templated"), ("signaling pathway", "signaling"),
                 ("across the plasma membrane", "across PM"), ("across plasma membrane", "across PM"),
                 ("transmembrane transporter activity", "transporter activity"),
                 ("DNA-templated transcription", "transcription"),
                 ("1 phosphatidylinositol 3 kinase", "PI3K"), ("1-phosphatidylinositol-3-kinase", "PI3K"),
                 ("DNA binding transcription repressor", "Transcription repressor"),
                 ("DNA-binding transcription repressor", "Transcription repressor"),
                 ("Intrinsic apoptotic signaling in response to ER stress", "ER stress-induced apoptotic signaling")):
        s = s.replace(a, b)
    return s


SGRP = {}                                             # Fig 2h: per block [(set term, its top LE_PER genes)]
if ED4F:
    GENES = {b: top_genes(p, NGENE) for b, p in enumerate(BP)}
else:
    GENES = {}
    for b, p in enumerate(BP):
        SGRP[b] = [(s[1], s[4][:LE_PER]) for s in sig_sets(p)[:LE_NSETS]]   # (sets may share genes)
        GENES[b] = [short_term(t) for t, _ in SGRP[b]]                        # rows = sets
        print(f"  {pname(p)}:setlvl: " + "; ".join(f"{short_term(t)} ({', '.join(gs)})" for t, gs in SGRP[b]),
              flush=True)
A = pd.read_csv(ASSIGN, sep="\t")
_cid = A.set_index("profile")["cluster"]
CLUSTERS = [int(_cid[a]) for a in ANCHORS]
print(f"anchors -> clusters {CLUSTERS}", flush=True)
A = A[A["cluster"].isin(CLUSTERS)].copy()
A["grp"] = pd.Categorical(A["cluster"], CLUSTERS, ordered=True)
A = A.sort_values(["grp", "position"])                 # clusters in the anchors' order, members left -> right
cols = [(int(r.cluster), r.variant, r.day) for r in A.itertuples()]   # one column per profile: (cluster, variant, day)
print(A[["cluster", "profile"]].to_string(index=False), flush=True)

_LFC = {d: pd.read_csv(f"{output_base()}/5_DE_analysis/sc_effect_sizes/sc_de_mixscape_ko_only_{d}_lfc_wide.tsv",
                       sep="\t", index_col=0) for d in sorted({c[2] for c in cols})}


def _lfc(g, v, d):
    return _LFC[d].at[g, v] if (g in _LFC[d].index and v in _LFC[d].columns) else np.nan


M = {b: np.array([[_lfc(g, v, d) for _, v, d in cols] for g in GENES[b]] if ED4F else
                 [[np.nanmedian([_lfc(g, v, d) for g in gs]) for _, v, d in cols] for _, gs in SGRP[b]], dtype=float)
     for b in BIDX}
print("LFC range per block: " + ", ".join(f"{pname(BP[b])}:{BLK[b][1]} {np.nanmin(M[b]):.2f}..{np.nanmax(M[b]):.2f}"
                                           for b in BIDX), flush=True)
lim = float(np.ceil(np.nanpercentile(np.abs(np.concatenate([M[b].ravel() for b in BIDX])), 98) * 10) / 10)
ncol = len(cols)
if ED4F:                                              # Wilcoxon DE of each profile's KO cells vs that day's controls
    _PADJ = {d: pd.read_csv(f"{output_base()}/5_DE_analysis/sc_effect_sizes/sc_de_mixscape_ko_only_{d}_padj_wide.tsv",
                            sep="\t", index_col=0) for d in sorted({c[2] for c in cols})}

    def _pa(g, v, d):
        return _PADJ[d].at[g, v] if (g in _PADJ[d].index and v in _PADJ[d].columns) else np.nan
    PADJ = {b: np.array([[_pa(g, v, d) for _, v, d in cols] for g in GENES[b]], dtype=float) for b in BIDX}
    print(f"DE dots (FDR < {DE_FDR:g}): " + ", ".join(f"{pname(BP[b])}:{BLK[b][1]} {int((PADJ[b] < DE_FDR).sum())} of "
                                                       f"{PADJ[b].size}" for b in BIDX), flush=True)

LM, RM = 14 * MM, 7.0 * MM                            # gene names | program label (2 lines)
TMH, GAP = 5.0 * MM, 2.0 * MM                         # cluster brackets on top | between the blocks
if not ED4F:                                          # set names instead of gene names left of the heatmap
    LM += SETLAB_MM * MM - 14 * MM
_f = plt.figure(); _r = _f.canvas.get_renderer()      # bottom = day strip + rotated variant names + colour bar
lab_h = max(_f.text(0, 0, c[1], fontsize=FONT_SIZE, rotation=90).get_window_extent(_r).height for c in cols) / _f.dpi
plt.close(_f)
BM = 2.3 * MM + lab_h + 7.5 * MM
fw, fh = PW * MM, PH * MM
pw = fw - LM - RM
GAPS = {b: GAP for b in BIDX[1:]}                     # gap above block b
if ED4F:                                              # blocks of equal height
    hh = (fh - BM - TMH - sum(GAPS.values())) / len(BIDX)
    HH = {b: hh for b in BIDX}
else:                                                 # blocks sized by their row count: one row height throughout
    _rh = (fh - BM - TMH - sum(GAPS.values())) / sum(len(GENES[b]) for b in BIDX)
    HH = {b: _rh * len(GENES[b]) for b in BIDX}
_y0, _y = {}, BM                                      # block bottoms, from the bottom block up
for b in BIDX[::-1]:
    _y0[b] = _y
    _y += HH[b] + GAPS.get(b, 0.0)
fig = plt.figure(figsize=(fw, fh))
axes = {b: fig.add_axes([LM / fw, _y0[b] / fh, pw / fw, HH[b] / fh]) for b in BIDX}
bounds = [k for k in range(1, ncol) if cols[k][0] != cols[k - 1][0]]
for b, ax in axes.items():
    p = BP[b]                                         # (the block's program)
    im = ax.imshow(M[b], cmap=CMAP_EFFECT, vmin=-lim, vmax=lim, aspect="auto", interpolation="nearest")   # vs control
    if ED4F:                                          # differentially expressed genes (dots as Fig 2d)
        ys_, xs_ = np.where(PADJ[b] < DE_FDR)
        ax.scatter(xs_, ys_, s=6, marker=".", color=INK, linewidths=0, zorder=5)
        ax.set_xlim(-0.5, ncol - 0.5); ax.set_ylim(len(GENES[b]) - 0.5, -0.5)
    ax.set_xticks([]); ax.set_yticks(range(len(GENES[b])))
    ax.set_yticklabels(GENES[b] if ED4F else [textwrap.fill(t_, SETLAB_WRAP) for t_ in GENES[b]],
                       fontsize=FONT_SIZE, fontstyle="italic" if ED4F else "normal", linespacing=1.0)
    ax.tick_params(length=0, pad=1.5)
    for k in range(1, ncol):
        ax.axvline(k - 0.5, color="white", lw=0.4)
    for k in bounds:
        ax.axvline(k - 0.5, color=INK, lw=0.8)
    for sp in ax.spines.values():
        sp.set_edgecolor("#606163"); sp.set_linewidth(0.4)
    ax.text(1.0 + 1.0 * MM / pw, 0.5, f"{pname(p)}\n{PROGRAM_LABEL[p]}", transform=ax.transAxes, rotation=270,
            ha="center", va="bottom", fontsize=FONT_SIZE, linespacing=1.2, rotation_mode="anchor", color=INK)

top, bot = axes[BIDX[0]], axes[BIDX[-1]]
tr = blended_transform_factory(top.transData, top.transAxes)
hh = HH[BIDX[0]]                                      # (brackets: the top block's height)
yb = 1.0 + 1.2 * MM / hh                              # cluster brackets above the top heatmap, numbered
k = 0
while k < ncol:
    j = k
    while j + 1 < ncol and cols[j + 1][0] == cols[k][0]:
        j += 1
    a, b = k - 0.5 + 0.15, j + 0.5 - 0.15
    top.plot([a, a, b, b], [yb - 0.6 * MM / hh, yb, yb, yb - 0.6 * MM / hh], transform=tr, color=INK, lw=0.6,
             clip_on=False)
    top.text((a + b) / 2, yb + 0.4 * MM / hh, f"{cols[k][0]}", transform=tr, ha="center", va="bottom",
             fontsize=FONT_SIZE)
    k = j + 1
top.text(-0.5 - 1.0 * MM / (pw / ncol), yb + 0.4 * MM / hh, "Cluster", transform=tr, ha="right", va="bottom",
         fontsize=FONT_SIZE)                          # the word once, left of the brackets
trb = blended_transform_factory(bot.transData, bot.transAxes)
hh = HH[BIDX[-1]]                                     # (day strip and names: the bottom block's height)
for k, c in enumerate(cols):                          # day strip + variant name under each column
    bot.add_patch(Rectangle((k - 0.5, -(0.3 * MM + 1.5 * MM) / hh), 1.0, 1.5 * MM / hh, transform=trb,
                            facecolor=DAYCOL[c[2]], edgecolor="white", lw=0.2, clip_on=False))
    bot.text(k, -2.3 * MM / hh, c[1], transform=trb, ha="center", va="top", rotation=90, fontsize=FONT_SIZE)
CBY, CBT = 2.0 * MM, 2.7 * MM                         # colour-bar row: bar bottom | its label
cax = fig.add_axes([(LM + pw - 15 * MM) / fw, CBY / fh, 15 * MM / fw, 1.4 * MM / fh])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-lim, 0, lim],
                  format=FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−")))
cb.ax.tick_params(labelsize=FONT_SIZE, width=0.4, length=1.5, pad=1); cb.outline.set_linewidth(0.3)
cbl = fig.text((LM + pw - 16.5 * MM) / fw, CBT / fh, f"LFC vs {CONTROL_NAME}", ha="right", va="center",
               fontsize=FONT_SIZE)
if ED4F:
    # the day strip's key: under the gene names beside the variant names, ending ~1.5 mm left of the heatmap, its first
    # line 5 mm under the heatmap's bottom edge, one day per line
    _kx = LM - 7.0 * MM
    for k, d_ in enumerate(DAYS):
        _yk = BM - 5.0 * MM - 2.9 * MM * k
        fig.patches.append(Rectangle((_kx / fw, (_yk - 0.75 * MM) / fh), 1.6 * MM / fw, 1.5 * MM / fh,
                                     transform=fig.transFigure, facecolor=DAYCOL[d_], edgecolor="none"))
        fig.text((_kx + 2.2 * MM) / fw, _yk / fh, d_, ha="left", va="center", fontsize=FONT_SIZE)
    # the DE-dot key under the colour bar, starting 1 mm left of the bar's label; the key dot as large as the cells' dots
    # (scatter s = 6 is markersize √6)
    fig.canvas.draw()
    KX = cbl.get_window_extent(fig.canvas.get_renderer()).x0 / fig.dpi - 1.0 * MM
    KEY_TX = KX + (3.0 * MM - 1.9 * MM)
    _yf = CBY - 1.7 * MM
    fig.add_artist(Line2D([KX / fw], [_yf / fh], marker=".", linestyle="none", color=INK, markersize=6 ** 0.5,
                          transform=fig.transFigure))
    fig.text(KEY_TX / fw, _yf / fh, f"FDR < {DE_FDR:g}", ha="left", va="center", fontsize=FONT_SIZE)
STEM = (f"{OUT}/fig2_signature_clusters_{'_'.join(map(str, CLUSTERS))}_" + "_".join(f"{pname(p)}{x}" for p, x in BLK)
        + (f"_top{NGENE}" if ED4F else f"_s{LE_NSETS}x{LE_PER}") + "_labelsv2" + ("_dedots" if ED4F else "")
        + f"_lfc_{TAG}")
if ED4F:                                              # the adjusted p values behind the dots (n_de / n_genes: empty)
    pd.DataFrame([dict(program=pname(BP[b]), genes=BLK[b][1], gene=g, member=BLK[b][1],
                       spectra_rank=int(W.loc[BP[b]].rank(ascending=False)[g]), profile=f"{c[1]}|{c[2]}", cluster=c[0],
                       padj=PADJ[b][i, k], n_de="", n_genes="")
                  for b in BIDX for i, g in enumerate(GENES[b]) for k, c in enumerate(cols)]).to_csv(
        panel_file(f"{STEM}_de_padj.tsv"), sep="\t", index=False)
_rows = []                                            # rows: genes, spectra rank, significant sets, the label's sets
for b in BIDX:
    p = BP[b]
    _rk = W.loc[p].rank(ascending=False)
    _ss = sig_sets(p)
    for i, g in enumerate(GENES[b]):
        gs = [g] if ED4F else SGRP[b][i][1]
        _rows.append(dict(program=pname(p), block=BLK[b][1], row=g, group="", genes=", ".join(gs),
                          spectra_rank=(int(_rk[g]) if ED4F else ""),
                          n_sig_sets=(sum(g in s[4] for s in _ss) if ED4F else ""),
                          in_label_sets=(";".join(t for t in LABEL_TERMS[p] if any(s[1] == t and g in s[4] for s in _ss))
                                         if ED4F else ""),
                          sig_sets=("; ".join(s[1] for s in _ss if g in s[4]) if ED4F else ""),
                          mean_row=float(np.nanmean(M[b][i]))))
pd.DataFrame(_rows).to_csv(panel_file(f"{STEM}_rows.tsv"), sep="\t", index=False)
save_pdf(fig, f"{STEM}.pdf")
print(f"  {ncol} columns, colour ±{lim}", flush=True)
print("DONE ->", OUT, flush=True)
