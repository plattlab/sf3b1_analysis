#!/usr/bin/env python
"""Table of the Fig 2g consensus clusters (Extended Data, no figure slot): per cluster of two or more profiles its
profiles, the weakest pair and the mean co-clustering inside, and the profile outside that most often falls into the
same cluster as one of its members. From the 70 % cell-subsampling co-clustering run Fig 2g uses
(code/variant_clusters/cluster_stability.py) and Fig 2g's assignments (fig2e_data_clusters.py).
-> EDx_cluster_table/EDx_cluster_table_consensus0.9_70pct.{tsv,pdf} (booktabs, 7 pt, 180 mm wide).
Light (small TSVs): python code/figures/ed_cluster_stability_table.py (after fig2e_data_clusters.py)
"""
import os
import sys
import textwrap

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_style import apply_manuscript_style, MM, save_pdf, output_base, PANELS_SUBDIR, FONT_SIZE, INK
from panel_style import panel_dir, panel_file

apply_manuscript_style()
B = output_base()
CONSENSUS = 0.9                                                     # Fig 2g's threshold t
STABDIR = f"{B}/variant_clusters/cluster_coclustering_kstar_70pct"  # the 70 % cell-subsampling co-clustering
ASSIGN = (f"{B}/{PANELS_SUBDIR}/{panel_dir('fig2e_data_clusters')}/"
          "fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv")   # Fig 2g's clusters
OUT = f"{B}/{PANELS_SUBDIR}/{panel_dir('ed_cluster_stability_table')}"
os.makedirs(OUT, exist_ok=True)


def profiles(members):
    """'K700E d4, d6, d9; ...': the members grouped by variant, variants in their Fig 2g (leaf) order"""
    by = {}
    for m in members.split(", "):
        v, d = m.split("|")
        by.setdefault(v, []).append(d)
    return "; ".join(f"{v} {', '.join(sorted(ds))}" for v, ds in by.items())


def wrap_variants(s_, width=62):
    """lines of at most width characters, broken only between variants ('; ')"""
    lines = []
    for part in s_.split("; "):
        if lines and len(lines[-1]) + 2 + len(part) <= width:
            lines[-1] += "; " + part
        else:
            lines.append(part)
    return [ln + (";" if i < len(lines) - 1 else "") for i, ln in enumerate(lines)]


def typeset(cols, cells, notes, path, wrap_key="profiles", line=3.0, padr=1.1, w=180.0):
    """booktabs table, 7 pt, w mm wide: cols = [(header, x_mm, key)], cells = [{key: str | [lines]}], notes below"""
    heights = [max(len(c[wrap_key]), 1) * line + padr for c in cells]
    h = 2 * line + padr + sum(heights) + 1.5 + len(notes) * line
    fig = plt.figure(figsize=(w * MM, h * MM))
    txt = lambda x, y, s_: fig.text(x / w, 1 - y / h, s_, fontsize=FONT_SIZE, color=INK, va="top", ha="left",
                                    linespacing=1.0)
    rule = lambda y, lw: fig.add_artist(plt.Line2D([0, 1], [1 - y / h] * 2, color=INK, lw=lw))
    rule(0.15, 0.8)
    for name, x, _ in cols:
        txt(x, 0.6, name)
    y = 2 * line + padr
    rule(y - 0.3, 0.5)
    for c, hh in zip(cells, heights):
        for _, x, key in cols:
            txt(x, y + 0.4, "\n".join(c[key]) if isinstance(c[key], list) else c[key])
        y += hh
    rule(y, 0.8)
    for i, ln in enumerate(notes):
        txt(0, y + 1.0 + i * line, ln)
    save_pdf(fig, path)


A = pd.read_csv(ASSIGN, sep="\t").sort_values("position")
keys = A["profile"].tolist()
ri = pd.read_csv(f"{STABDIR}/run_info.tsv", sep="\t").iloc[0]
C = pd.read_csv(f"{STABDIR}/coclustering.tsv", sep="\t", index_col=0)
if set(C.index) != set(keys) or ri["k_rule"] != "silhouette":
    sys.exit(f"{STABDIR} does not match the Fig 2g profiles (or k was not re-chosen per subsample)")
C = C.loc[keys, keys]
FR = float(ri["fraction"])
kd = pd.read_csv(f"{STABDIR}/k_distribution.tsv", sep="\t").set_index("k")["n_subsamples"]
rows = []
for c, g in A[A["cluster_size"] > 1].groupby("cluster", sort=True):
    m_ = g["profile"].tolist()
    o_ = [k for k in keys if k not in m_]
    v_ = C.loc[m_, m_].values[np.triu_indices(len(m_), 1)]
    row = dict(cluster=int(c), n_profiles=len(m_), profiles=profiles(", ".join(m_)),
               min_inside=round(float(v_.min()), 3), mean_inside=round(float(v_.mean()), 3), members=", ".join(m_))
    out_ = C.loc[m_, o_]
    j = out_.max(axis=0).idxmax()
    row["strongest_outside"], row["strongest_outside_coclustering"] = j, round(float(out_[j].max()), 3)
    rows.append(row)
T = pd.DataFrame(rows)
if T["min_inside"].min() < CONSENSUS - 1e-9:
    sys.exit(f"{ASSIGN}: a cluster has a pair below t = {CONSENSUS:g} in {STABDIR} (not these consensus clusters)")
T.to_csv(panel_file(f"{OUT}/cluster_table_consensus0.9_70pct.tsv"), sep="\t", index=False)
print(T.drop(columns=["members"]).to_string(index=False), flush=True)
COLS = [("Cluster", 0, "cluster"), ("n", 13, "n"), ("Profiles (variant, days)", 18, "profiles"),
        ("Weakest pair\ninside", 108, "weakest"), ("Mean\ninside", 128, "mean"),
        ("Strongest link\noutside", 146, "outside")]
cells = [dict(cluster=str(r["cluster"]), n=str(r["n_profiles"]), profiles=wrap_variants(r["profiles"]),
              weakest=f"{r['min_inside']:.2f}", mean=f"{r['mean_inside']:.2f}",
              outside=f"{r['strongest_outside'].replace('|', ' ')} ({r['strongest_outside_coclustering']:.2f})")
         for r in rows]
single = A.loc[A["cluster_size"] == 1, "profile"].str.replace("|", " ").tolist()
notes = textwrap.wrap(
    f"Co-clustering: fraction of {int(ri['nboot']):,} random subsamples ({round(100 * FR)} % of each profile's perturbed cells "
    f"and of each day's control cells, without replacement) in which two profiles fall into the same cluster. Each "
    f"subsample repeats the regression, the correlation tree and its cut, with the number of clusters re-chosen by "
    f"the highest mean silhouette width (k = {kd.index.min()}–{kd.index.max()} across subsamples). Clusters: "
    f"complete linkage on 1 − co-clustering cut at {1 - CONSENSUS:g}, so every pair of members falls into the same "
    f"cluster in at least {round(100 * CONSENSUS)} % of the subsamples. Strongest link outside: the profile outside the "
    f"cluster that most often falls into the same cluster as one of its members. The other {len(single)} profiles form "
    f"single-profile clusters.", 150)
typeset(COLS, cells, notes, f"{OUT}/cluster_table_consensus0.9_70pct.pdf")
print("DONE ->", OUT, flush=True)
