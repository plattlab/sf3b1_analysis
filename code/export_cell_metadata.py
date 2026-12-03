#!/usr/bin/env python
"""Per-cell metadata table for the data deposit: one row per cell that passed QC.

Collects, per cell, the labels the downstream analyses use, so the deposited cNMF usage matrix and the GEO count
files can be used without re-running nb1-nb3:

  nb1   1_QC_processing/combined/combined_qc_processed.h5ad             all QC-passed cells (4 libraries, any MOI):
                                                                         library, geomux guide call, cell-cycle
                                                                         phase and scores, QC metrics
  nb3   3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad
                                                                         the MOI = 1 set and its Mixscape call
  cNMF  <cnmf_base>/cnmf_module_analysis_d4d6d9/cnmf/usage.k_15.dt_0_35.tsv
                                                                         rows = the cNMF training cells
  d9old cnmf_module_analysis_d4d6d9_with_d9old/cnmf/projected_cells.tsv  cells projected onto the programs
  raw_root/metadata/pegRNA_names.csv                                     pegRNA -> protein change (cross-check)
  raw_root/output/gex_<library>/counts/output.filt.h5ad                  the GEO count files (barcode cross-check)

Reads obs tables and cell-ID indices only (h5py + anndata's read_elem), never X or layers. Every structural check
must pass before anything is written. Output (refused if it exists), <output_notebooks>/cell_metadata/:
  cell_metadata.tsv.gz         the table (gzip with a fixed header, so identical inputs give identical bytes)
  cell_metadata_columns.tsv    column descriptions
  cell_metadata_counts.tsv     cells per library and set
  cell_metadata_checks.tsv     the cross-checks and their results

  bash slurm/submit_cell_metadata.sh        (or, with slurm/config.sh sourced: python code/export_cell_metadata.py)
"""
import gzip
import hashlib
import os
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

try:
    from anndata.io import read_elem                    # anndata >= 0.11
except ImportError:                                     # pragma: no cover
    from anndata.experimental import read_elem

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sc_paths import load_paths  # noqa: E402

P = load_paths()
OUT = P.output_notebooks / os.environ.get("CELL_META_NAME", "cell_metadata")
NB1 = P.output_notebooks / "1_QC_processing" / "combined" / "combined_qc_processed.h5ad"
NB3 = P.output_notebooks / "3_perturbation_effect_analysis" / "combined_moi1_with_mixscape_annotations.h5ad"
USAGE = P.cnmf_base / "cnmf_module_analysis_d4d6d9" / "cnmf" / "usage.k_15.dt_0_35.tsv"
PROJ = P.output_notebooks / "cnmf_module_analysis_d4d6d9_with_d9old" / "cnmf" / "projected_cells.tsv"
PEG = P.raw_root / "metadata" / "pegRNA_names.csv"
LIBS = ["d4", "d6", "d9", "d9old"]
GEX = {lib: P.raw_root / "output" / f"gex_{'d9_old' if lib == 'd9old' else lib}" / "counts" / "output.filt.h5ad"
       for lib in LIBS}
# GEO GSE351846 sample accessions per library: (gene expression, guide capture)
GEO = {"d4": ("GSM10145038", "GSM10145039"), "d6": ("GSM10145040", "GSM10145041"),
       "d9": ("GSM10145042", "GSM10145043"), "d9old": ("GSM10145044", "GSM10145045")}

COLUMNS = [
    ("cell_id", "Cell ID in the analysis objects and row name of the cNMF usage matrix (usage.k_15.dt_0_35.tsv): "
                "<barcode>-<library>."),
    ("barcode", "Cell barcode as in this library's GEO count file (output.filt.h5ad) and guide-assignment file."),
    ("library", "d4, d6, d9: the three timepoints; d9old: an independent day-9 library, held out of the cNMF "
                "training and used as a biological replicate (GEO: day 9, second run)."),
    ("geo_gex_sample", "GEO sample (GSE351846) holding this library's gene-expression counts."),
    ("geo_guide_sample", "GEO sample (GSE351846) holding this library's guide assignments."),
    ("moi", "Number of pegRNAs assigned to the cell (geomux via cyto: >= 5 guide UMIs, FDR < 0.05)."),
    ("n_umi_guide", "Guide-capture UMIs of the cell, as reported by geomux."),
    ("guide_assignment", "Assigned pegRNA ID(s), '|'-separated; empty if none."),
    ("perturbation_type", "targeting: one SF3B1 pegRNA; NTC: intergenic control pegRNA(s) only; multi_guide: "
                          "more than one pegRNA; unassigned: none."),
    ("moi1_set", "True for cells with exactly one pegRNA (MOI = 1): the cells used for Mixscape, the E-test, "
                 "cNMF and the program regression."),
    ("pegrna", "The cell's pegRNA ID (MOI = 1 cells only)."),
    ("variant", "Protein change installed by the pegRNA (e.g. K700E; nonsense variants end in *); NTC = control "
                "(intergenic pegRNA). MOI = 1 cells only."),
    ("variant_class", "missense, synonymous, nonsense or control. MOI = 1 cells only."),
    ("mixscape_class_global", "Mixscape call (MOI = 1 cells): KO = perturbed (the variant's expression signature "
                              "detected), NP = not perturbed, NTC = control cell."),
    ("mixscape_class", "Mixscape call with the variant name ('<variant> KO', '<variant> NP', 'NTC'). 'NP' without a "
                       "name: the cells of a variant-day that Mixscape did not classify one by one (too few genes "
                       "differentially expressed vs control); they count as not perturbed."),
    ("mixscape_p_ko", "Mixscape posterior probability that the cell is perturbed (as stored by Mixscape)."),
    ("cnmf_training", "True for the cNMF training cells (MOI = 1, libraries d4, d6, d9): the rows of the usage "
                      "matrix."),
    ("d9old_projected", "True for the d9old cells (MOI = 1) projected onto the 15 programs for the held-out "
                        "replicate."),
    ("cell_cycle_phase", "G1, S or G2M from scanpy score_genes_cell_cycle (Tirosh et al. S and G2/M genes); "
                         "Unknown if not scored."),
    ("S_score", "S-phase score (score_genes_cell_cycle)."),
    ("G2M_score", "G2/M score (score_genes_cell_cycle)."),
    ("total_counts", "Gene-expression UMIs of the cell."),
    ("n_genes_by_counts", "Genes detected in the cell."),
    ("pct_counts_mt", "Percentage of UMIs from mitochondrial genes."),
]


def read_obs(path):
    with h5py.File(path, "r") as f:
        return read_elem(f["obs"])


def obs_index(path):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        return pd.Index(obs[obs.attrs.get("_index", "_index")].asstr()[:])


def variant_class(v):
    """As panel_style.variant_class, with the control named 'control'."""
    if v == "NTC":
        return "control"
    m = re.match(r"^([A-Za-z])(\d+)([A-Za-z*])$", v)
    if not m:
        return "missense"
    return "nonsense" if m.group(3) == "*" else ("synonymous" if m.group(1).upper() == m.group(3).upper()
                                                 else "missense")


checks = []


def check(name, ok, detail="", hard=True):
    """hard: a failure stops the export before anything is written; soft: reported only."""
    checks.append({"check": name, "ok": bool(ok), "hard": hard, "detail": str(detail)})
    tag = "ok" if ok else ("FAILED" if hard else "differs")
    print(f"[{tag}] {name}" + (f"  ({detail})" if detail else ""), flush=True)


if OUT.exists():
    sys.exit(f"refusing: {OUT} exists")
print(f"paths: {P.config_file}\n  nb1 {NB1}\n  nb3 {NB3}\n  usage {USAGE}\n  projected {PROJ}", flush=True)

o1 = read_obs(NB1)
o3 = read_obs(NB3)
ids = pd.Series(o1.index, index=o1.index)
lib = o1["day"].astype(str)
moi = o1["moi"].astype(int)

# --- structure: IDs, libraries, the MOI = 1 set -----------------------------------------------------------------
check("QC cell IDs unique", o1.index.is_unique, f"{len(o1):,} cells")
check("libraries are d4/d6/d9/d9old", set(lib) == set(LIBS), sorted(set(lib)))
check("cell_id = <barcode>-<library>", (ids.str.rsplit("-", n=1).str[1] == lib).all())
barcode = ids.str.rsplit("-", n=1).str[0]
for L in LIBS:
    geo = obs_index(GEX[L])
    hit = barcode[lib == L].isin(geo)
    check(f"{L}: every barcode is in the GEO count file", hit.all(),
          f"{int(hit.sum()):,} of {int((lib == L).sum()):,} cells; file has {len(geo):,}")
in3 = o1.index.isin(o3.index)
check("MOI = 1 objects' cells are QC cells", o3.index.isin(o1.index).all(), f"{len(o3):,} cells")
check("MOI = 1 set == QC cells with moi == 1", set(o3.index) == set(o1.index[moi == 1]),
      f"{int((moi == 1).sum()):,} QC cells with moi == 1")
for c in ["day", "moi", "guide_assignment", "S_score", "G2M_score", "total_counts", "pct_counts_mt"]:
    diff = int((o1.loc[o3.index, c].astype(str).values != o3[c].astype(str).values).sum())
    check(f"nb1 and nb3 agree on {c}", diff == 0, f"{diff} cells differ" if diff else "",
          hard=c in ("day", "moi", "guide_assignment"))      # the table reports nb1's values

# --- pegRNA, variant, class --------------------------------------------------------------------------------------
peg = pd.read_csv(PEG, sep=";", dtype=str).apply(lambda s: s.str.strip())
aa = dict(zip(peg["target_name"], peg["aa_name"]))
cat = dict(zip(peg["target_name"], peg["category"]))
peg3 = o3["guide_assignment"].astype(str)
var3 = o3["perturbation"].astype(str)
check("MOI = 1 cells carry one pegRNA ID", (~peg3.str.contains(r"\|")).all() and peg3.isin(peg["target_name"]).all())
expect = peg3.map(lambda g: "NTC" if g.startswith("intergenic") else aa[g])
check("variant == pegRNA_names.csv protein change", (expect == var3).all(), f"{int((expect != var3).sum())} differ")
cls3 = var3.map(variant_class)
csv_cls = peg3.map(lambda g: {"nonsynonymous": "missense", "NTC": "control"}.get(cat[g], cat[g]))
check("variant_class == pegRNA_names.csv category", (cls3 == csv_cls).all(), f"{int((cls3 != csv_cls).sum())} differ")

# --- Mixscape ----------------------------------------------------------------------------------------------------
glob3 = o3["mixscape_class_global"].astype(str)
mcls3 = o3["mixscape_class"].astype(str)
pko3 = pd.to_numeric(o3["mixscape_class_p_ko"].astype(str), errors="coerce")
check("Mixscape global call is KO/NP/NTC", glob3.isin(["KO", "NP", "NTC"]).all(), glob3.value_counts().to_dict())
check("NTC call <=> control pegRNA", ((glob3 == "NTC") == (var3 == "NTC")).all())
nonntc = glob3 != "NTC"
bare_np = mcls3 == "NP"                                 # pertpy's label for a variant-day it did not classify
named = nonntc & ~bare_np
check("Mixscape class is '<variant> KO|NP', bare 'NP' or 'NTC'",
      (mcls3[named] == var3[named] + " " + glob3[named]).all() and (glob3[bare_np] == "NP").all()
      and (mcls3[~nonntc] == "NTC").all(), f"bare 'NP': {int(bare_np.sum()):,} cells")
per = (pd.DataFrame({"lib": o3["day"].astype(str), "var": var3, "bare": bare_np})[nonntc]
       .groupby(["lib", "var"])["bare"].agg(["all", "any"]))
mixed = per[per["any"] & ~per["all"]]
check("bare 'NP' always covers a whole variant-day", mixed.empty,
      f"{int(per['all'].sum())} of {len(per)} variant-days are all bare 'NP'; {len(mixed)} mixed", hard=False)
check("posterior in [0, 1] for every KO/NP cell", pko3[nonntc].between(0, 1).all(),
      f"non-numeric per call: {pko3.isna().groupby(glob3).sum().to_dict()}")

# --- cNMF training cells and the d9old projection ------------------------------------------------------------------
usage_ids = pd.read_csv(USAGE, sep="\t", usecols=[0]).iloc[:, 0].astype(str)
train_expect = o3.index[o3["day"].astype(str).isin(["d4", "d6", "d9"])]
check("cNMF training cells == MOI = 1 cells of d4/d6/d9", set(usage_ids) == set(train_expect),
      f"usage rows {len(usage_ids):,}; expected {len(train_expect):,}")
proj = pd.read_csv(PROJ, sep="\t", usecols=["barcode"])["barcode"].astype(str)
proj_expect = o3.index[o3["day"].astype(str) == "d9old"]
check("projected cells == MOI = 1 cells of d9old", set(proj) == set(proj_expect),
      f"projected {len(proj):,}; expected {len(proj_expect):,}")

failed = [c["check"] for c in checks if c["hard"] and not c["ok"]]
if failed:
    sys.exit(f"{len(failed)} check(s) failed, nothing written: {failed}")

# --- the table ---------------------------------------------------------------------------------------------------
T = pd.DataFrame(index=o1.index)
T.index.name = "cell_id"
T["barcode"] = barcode
T["library"] = lib
T["geo_gex_sample"] = lib.map(lambda L: GEO[L][0])
T["geo_guide_sample"] = lib.map(lambda L: GEO[L][1])
T["moi"] = moi
T["n_umi_guide"] = o1["n_umi_guide"].astype(int)
T["guide_assignment"] = o1["guide_assignment"].astype(str)
T["perturbation_type"] = o1["perturbation_type"].astype(str)
T["moi1_set"] = in3
for col, s in (("pegrna", peg3), ("variant", var3), ("variant_class", cls3),
               ("mixscape_class_global", glob3), ("mixscape_class", mcls3)):
    T[col] = pd.Series(pd.NA, index=T.index, dtype="string")
    T.loc[o3.index, col] = s.values
T["mixscape_p_ko"] = np.nan
T.loc[o3.index, "mixscape_p_ko"] = pko3.values
T["cnmf_training"] = T.index.isin(usage_ids)
T["d9old_projected"] = T.index.isin(proj)
T["cell_cycle_phase"] = o1["cell_cycle_phase"].astype(str)
for c in ["S_score", "G2M_score", "total_counts", "n_genes_by_counts", "pct_counts_mt"]:
    T[c] = o1[c].values
assert list(T.reset_index().columns) == [c for c, _ in COLUMNS]

OUT.mkdir(parents=True)
data = T.reset_index().to_csv(sep="\t", index=False, lineterminator="\n").encode()
gz_path = OUT / "cell_metadata.tsv.gz"
with open(gz_path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9) as gz:
    gz.write(data)
pd.DataFrame(COLUMNS, columns=["column", "description"]).to_csv(OUT / "cell_metadata_columns.tsv", sep="\t",
                                                                 index=False)
call = T["mixscape_class_global"].fillna("")
counts = pd.DataFrame({
    "qc_cells": lib.value_counts(),
    "moi_0": lib[moi == 0].value_counts(),
    "moi_1": lib[moi == 1].value_counts(),
    "moi_2_or_more": lib[moi >= 2].value_counts(),
    "mixscape_KO": lib[call == "KO"].value_counts(),
    "mixscape_NP": lib[call == "NP"].value_counts(),
    "mixscape_NTC": lib[call == "NTC"].value_counts(),
    "cnmf_training": lib[T["cnmf_training"]].value_counts(),
    "d9old_projected": lib[T["d9old_projected"]].value_counts(),
}).reindex(LIBS).fillna(0).astype(int)
counts.loc["total"] = counts.sum()
counts.index.name = "library"
counts.to_csv(OUT / "cell_metadata_counts.tsv", sep="\t")
pd.DataFrame(checks).to_csv(OUT / "cell_metadata_checks.tsv", sep="\t", index=False)
print(counts.to_string(), flush=True)
print(f"wrote {gz_path} ({gz_path.stat().st_size / 1e6:.1f} MB, {len(T):,} rows x {T.shape[1] + 1} columns)")
print(f"md5 table {hashlib.md5(gz_path.read_bytes()).hexdigest()}  uncompressed {hashlib.md5(data).hexdigest()}")
print("ALL_DONE")
