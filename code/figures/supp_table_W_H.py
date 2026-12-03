#!/usr/bin/env python
"""Supplementary Tables 3 and 5: the cNMF k = 15 matrices W and H, as Excel workbooks (Helvetica 10, A4).

ST3  W = cNMF gene_spectra_score (spectra_scores.k_15.dt_0_35.tsv): all genes x p1-p15, the gene x program matrix the
         paper shows as W (Fig. 2c) and the ranking every program annotation used (Supplementary Table 4). Printed
         x 10^3 (the raw scores are ~1e-3; '0.00' at x 10^3 keeps 15 programs within an A4 landscape page at 10 pt).
         Genes A-Z.
ST5  H per variant: the per-cell usage matrix (88,443 cells x 15) is far too large for a printed table, so H is given
         per perturbation and day as the regression effect the paper uses: beta of OLS usage_z ~ 1 + perturbed +
         total_counts (usage z-scored per program across cells; the variant's Mixscape perturbed cells vs that day's
         control cells), one fit per variant, day and program (6_cnmf_module_analysis_d4d6d9_15/regression/
         approach1_per_day_per_pert.tsv), with the residual df (n_perturbed + n_control - 3) and the 95 % CI of beta,
         derived from the table's own columns and checked against its p values.

Both read existing outputs only (no recomputation; paths from code/sc_paths). Output: <output tree>/
supplementary_tables/ST3_W/ and ST5_H/, each with its workbook ("Supp Table 3.xlsx", "Supp Table 5.xlsx": the data
sheet first, the README last) and one TSV per sheet; refused if a folder exists.

    python code/figures/supp_table_W_H.py
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

_here = Path(__file__).resolve()
for _c in [_here, *_here.parents]:
    if (_c / "code" / "sc_paths.py").exists():
        sys.path.insert(0, str(_c / "code"))
        break
sys.path.insert(0, str(_here.parent))
from sc_paths import load_paths
from supp_xlsx import readme_sheet, write_workbook

P = load_paths()
SCORES = P.cnmf_base / "cnmf_module_analysis_d4d6d9" / "cnmf" / "spectra_scores.k_15.dt_0_35.tsv"
BETAS = P.output_notebooks / "6_cnmf_module_analysis_d4d6d9_15" / "regression" / "approach1_per_day_per_pert.tsv"
ST = P.output_notebooks / "supplementary_tables"
OUT3, OUT5 = ST / "ST3_W", ST / "ST5_H"
W_SCALE = 1e3
PROGS = [f"p{n}" for n in range(1, 16)]
CELLS = "perturbed cells"                             # the variant's Mixscape perturbed cells
for o in (OUT3, OUT5):
    if o.exists():
        sys.exit(f"refusing: {o} exists (never overwrite)")


def pname(program):                                   # "program_7" -> "p8"
    return f"p{int(str(program).split('_')[1]) + 1}"


def write(out, stem, sheets, num):
    """One TSV per sheet, then the workbook "Supp Table <num>.xlsx": data sheet(s) first, README last."""
    out.mkdir(parents=True)
    for sp in sheets:
        sp["df"].replace("\n", "; ", regex=True).to_csv(out / f"{stem}_{sp['name']}.tsv", sep="\t", index=False)
    sheets = [s for s in sheets if s["name"] != "README"] + [s for s in sheets if s["name"] == "README"]
    write_workbook(out / f"Supp Table {num}.xlsx", sheets)
    print("DONE ->", out, flush=True)


# ---------------- ST3: W ----------------
S = pd.read_csv(SCORES, sep="\t", index_col=0)
assert S.shape[0] == 15 and all(str(i).startswith("program_") for i in S.index), S.index[:3]
S.index = [pname(i) for i in S.index]
W = S.loc[PROGS].T
assert W.index.is_unique, "duplicate gene names"
W = W.loc[sorted(W.index, key=lambda g: (g.upper(), g))]
Wd = pd.DataFrame({"gene": W.index}).join((W * W_SCALE).reset_index(drop=True))
n_depr = int(W.index.str.startswith("DEPRECATED_").sum())
print(f"ST3 W: {W.shape[0]} genes x {W.shape[1]} programs ({n_depr} DEPRECATED_ probe features)", flush=True)
readme3 = pd.DataFrame({"item": ["Contents", "Values", "Scale", "Rows", "Columns", "Source"], "description": [
    "Matrix W of the consensus non-negative matrix factorization (cNMF; k = 15 programs, density threshold 0.35): "
    "the association of every gene with each gene-expression program (Fig. 2c).",
    "cNMF gene-spectra score: with the per-cell program usages (H) fixed, each gene's z-scored expression (TPM) is "
    "regressed on the usages by ordinary least squares; the coefficient is the gene's score for that program. Signed "
    "and comparable across genes; high positive = expressed specifically with the program. This score ranks the genes "
    "for the program annotation (Supplementary Table 4).",
    "Scores are listed x 10^3 (multiply by 10^-3 for cNMF's own units). Full precision is stored; two decimals shown.",
    f"All {W.shape[0]:,} genes measured, alphabetical. {n_depr} features carry the prefix DEPRECATED_: retired "
    "10x Flex probes.",
    "p1-p15: one column per program.",
    "cNMF output gene_spectra_score (k = 15, dt 0.35), via code/figures/supp_table_W_H.py."]})
write(OUT3, "ST3_cNMF_W", [
    readme_sheet(readme3),
    {"name": "W", "df": Wd, "orientation": "landscape", "freeze": "B2", "text_cols": ["gene"],
     "widths": {"gene": 19, **{p: 6 for p in PROGS}}, "numfmt": {p: "0.00" for p in PROGS}},
], 3)

# ---------------- ST5: H per variant ----------------
B = pd.read_csv(BETAS, sep="\t")
need = {"day", "perturbation", "program", "beta", "stderr", "tvalue", "pvalue", "n_ko_cells", "n_ntc_cells",
        "pvalue_adj_bh"}
assert need <= set(B.columns), set(B.columns)
B["program"] = B["program"].map(pname)


def var_key(v):                                       # protein position, then name (not a hand-picked order)
    m = re.match(r"^[A-Z*](\d+)", str(v))
    return (0, int(m.group(1)), str(v)) if m else (1, 0, str(v))


B["_v"] = B["perturbation"].map(var_key)
B["_d"] = B["day"].str.extract(r"(\d+)", expand=False).astype(int)
B["_p"] = B["program"].str[1:].astype(int)
B = B.sort_values(["_v", "_d", "_p"], kind="mergesort")
dup = B.duplicated(["perturbation", "day", "program"])
assert not dup.any(), "duplicate variant x day x program rows"
profiles = B.drop_duplicates(["perturbation", "day"])
assert (B.groupby(["perturbation", "day"]).size() == 15).all(), "a profile without all 15 programs"
long = pd.DataFrame({"variant": B["perturbation"], "day": B["day"], "program": B["program"],
                     "beta": B["beta"], "SE": B["stderr"], "t": B["tvalue"], "p": B["pvalue"],
                     "q (BH)": B["pvalue_adj_bh"], CELLS: B["n_ko_cells"],
                     "control cells": B["n_ntc_cells"]}).reset_index(drop=True)
# The fit (6_cnmf_module_analysis_cov.ipynb) is sm.OLS(usage_z, [1, KO, total_counts]) on all KO + control cells,
# no rows dropped, so the residual df is n_KO + n_control - 3 and the 95 % CI is beta +- t(0.975, df) * SE, which
# is exactly statsmodels' conf_int(). The df is checked against the table itself: p recomputed from t and df must
# reproduce the stored OLS p.
dfr = long[CELLS] + long["control cells"] - 3
ok = long["t"].notna()
p_re = 2 * stats.t.sf(long.loc[ok, "t"].abs(), dfr[ok])
rel = np.abs(p_re - long.loc[ok, "p"]) / np.maximum(long.loc[ok, "p"], 1e-300)
assert (rel < 1e-6).all(), f"df check failed: max rel. p difference {rel.max():.2e}"
assert np.allclose(long.loc[ok, "beta"] / long.loc[ok, "SE"], long.loc[ok, "t"], rtol=1e-9), "t != beta / SE"
half = stats.t.ppf(0.975, dfr) * long["SE"]
long.insert(long.columns.get_loc("SE") + 1, "CI 95% low", long["beta"] - half)
long.insert(long.columns.get_loc("CI 95% low") + 1, "CI 95% high", long["beta"] + half)
long.insert(long.columns.get_loc("t") + 1, "df", dfr.astype(int))
print(f"ST5 CI: df {dfr.min()}-{dfr.max()}; p recomputed from t and df matches the OLS p (max rel. diff "
      f"{rel.max():.1e}, {int(ok.sum())} fits)", flush=True)
nsig = int((long["q (BH)"] < 0.05).sum())
print(f"ST5 H: {len(profiles)} profiles ({B.perturbation.nunique()} variants), {len(long)} fits, {nsig} at q < 0.05",
      flush=True)
readme5 = pd.DataFrame({"item": ["Contents", "Why per variant", "Model", "beta", "Significance", "Rows", "Source"],
                        "description": [
    "Program usage (matrix H of the cNMF factorization, k = 15) summarised per variant and day as the effect of the "
    "variant on each program's usage.",
    "H itself is one row per cell (88,443 cells x 15 programs); the table gives the per-variant effects estimated "
    "from it.",
    "For each variant, day and program: ordinary least squares usage_z ~ 1 + perturbed + total_counts, on the "
    "variant's Mixscape perturbed cells (perturbed = 1) and all control cells of that day (perturbed = 0). "
    "usage_z = the program's per-cell usage, z-scored across all cells; total_counts = UMIs per cell "
    "(sequencing-depth covariate).",
    f"Change in program usage of {CELLS} relative to control cells, in standard deviations of that program's per-cell "
    "usage.",
    f"p from the OLS t-test (two-sided) with df = {CELLS} + control cells - 3 (intercept, perturbed, total_counts); "
    f"95% CI = beta +- t(0.975, df) x SE; q = Benjamini-Hochberg adjusted p over all {len(long)} fits "
    f"({nsig} at q < 0.05).",
    f"One row per fit: {len(profiles)} variant x day profiles ({B.perturbation.nunique()} variants) x 15 "
    f"programs = {len(long)} rows, ordered by protein position, then day, then program. Columns: beta, standard "
    "error (SE), lower and upper bound of the 95% confidence interval of beta, t, residual degrees of freedom "
    "(df), p, q, numbers of perturbed and control cells.",
    "6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv, via "
    "code/figures/supp_table_W_H.py."]})
write(OUT5, "ST5_cNMF_H_per_variant", [readme_sheet(readme5)] + [
    {"name": "regression", "df": long, "orientation": "portrait", "freeze": "D2",
     "text_cols": ["variant", "day", "program"],
     # (the wide cell-count header takes the room of variant names, <= 6 characters, and df)
     "widths": {"variant": 7, "day": 5, "program": 7, "beta": 7, "SE": 7, "CI 95% low": 7, "CI 95% high": 7, "t": 7,
                "df": 4, "p": 9, "q (BH)": 9, CELLS: 9, "control cells": 8},
     "numfmt": {"beta": "0.000", "SE": "0.000", "CI 95% low": "0.000", "CI 95% high": "0.000", "t": "0.00",
                "df": "0", "p": "0.00E+00", "q (BH)": "0.00E+00", CELLS: "0", "control cells": "0"}}], 5)
