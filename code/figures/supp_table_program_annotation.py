#!/usr/bin/env python
"""Supplementary Table 4: gene-set enrichment of the 15 cNMF programs, the output of the program annotation from which
the program labels were chosen — one row per program and non-redundant, positively enriched gene set.

Reads, without recomputing anything, the preranked GSEA tables of the program annotation (nb6 §8-12,
6_cnmf_module_analysis_d4d6d9_15_score_annotation_gsea/): every gene set with FDR q < 0.05 and NES > 0, GO (BP + MF)
and Reactome as kept by the hierarchy-aware redundancy removal (*_pruned.tsv), Hallmark as tested (no hierarchy).
Rows ordered by program; library (GO, Hallmark, Reactome); FDR, then larger |NES|, then unadjusted p, then name.

Output: <output tree>/supplementary_tables/ST4_program_annotation/: "Supp Table 4.xlsx" (sheet enrichment, then the
README; Helvetica 10, A4) and one TSV per sheet; refused if the folder exists.

    python code/figures/supp_table_program_annotation.py
"""
import sys
from pathlib import Path

import pandas as pd

_here = Path(__file__).resolve()
for _c in [_here, *_here.parents]:
    if (_c / "code" / "sc_paths.py").exists():
        sys.path.insert(0, str(_c / "code"))
        break
sys.path.insert(0, str(_here.parent))
from sc_paths import load_paths
from supp_xlsx import readme_sheet, write_workbook

P = load_paths()
ANNOT = P.output_notebooks / "6_cnmf_module_analysis_d4d6d9_15_score_annotation_gsea"
OUT = P.output_notebooks / "supplementary_tables" / "ST4_program_annotation"
FDR_ALPHA = 0.05
LIBS = {  # library -> (every tested gene set, the non-redundant ones: GO / Reactome after the redundancy removal)
    "GO": (ANNOT / "go_fgsea" / "go_fgsea_all_programs_score.tsv",
           ANNOT / "go_fgsea" / "go_fgsea_all_programs_score_pruned.tsv"),
    "Hallmark": (ANNOT / "hallmark_fgsea" / "hallmark_fgsea_all_programs_score.tsv",
                 ANNOT / "hallmark_fgsea" / "hallmark_fgsea_all_programs_score.tsv"),
    "Reactome": (ANNOT / "reactome_fgsea" / "reactome_fgsea_all_programs_score.tsv",
                 ANNOT / "reactome_fgsea" / "reactome_fgsea_all_programs_score_pruned.tsv"),
}
if OUT.exists():
    sys.exit(f"refusing: {OUT} exists (never overwrite)")


def pnum(program):            # "program_7" -> 8
    return int(str(program).split("_")[1]) + 1


def library(term, lib):       # GO terms by their collection
    if lib == "GO":
        return {"GOBP": "GO BP", "GOMF": "GO MF"}.get(term.split("_")[0], "GO")
    return lib


parts = []
for i, (lib, (f_all, f_kept)) in enumerate(LIBS.items()):
    d = pd.read_csv(f_all, sep="\t")
    d = d[d["FDR q-val"] < FDR_ALPHA].copy()
    k = pd.read_csv(f_kept, sep="\t")
    k = k[k["FDR q-val"] < FDR_ALPHA]
    kept = set(zip(k["program"].map(pnum), k["Term"]))
    d["n"] = d["program"].map(pnum)
    d["program"] = d["n"].map(lambda n: f"p{n}")
    d["library"] = [library(t, lib) for t in d["Term"]]
    d["_lib"] = i
    d["non_redundant"] = [(n, t) in kept for n, t in zip(d["n"], d["Term"])]
    d["_dir"] = (d["NES"] < 0).astype(int)
    d["_absnes"] = -d["NES"].abs()
    assert d["non_redundant"].sum() == len(k), (lib, d["non_redundant"].sum(), len(k))
    parts.append(d)
a = pd.concat(parts, ignore_index=True).sort_values(
    ["n", "_lib", "_dir", "FDR q-val", "_absnes", "NOM p-val", "Term"], kind="mergesort")
a = a[(a["NES"] > 0) & a["non_redundant"]]
lead = a["Lead_genes"].fillna("").astype(str)
at = pd.DataFrame({
    "program": a["program"], "library": a["library"], "gene set": a["Term"], "NES": a["NES"],
    "FDR q": a["FDR q-val"], "n LE": lead.map(lambda s: len(s.split(";")) if s else 0),
    "leading-edge genes": lead.str.replace(";", ", ")}).reset_index(drop=True)
nlab = {s_: int(((at["library"].str.startswith("GO") if s_ == "GO" else at["library"] == s_)).sum())
        for s_ in ("GO", "Hallmark", "Reactome")}
print(f"enrichment: {len(at)} rows (non-redundant, positive NES)", flush=True)

readme = pd.DataFrame({"item": ["Contents", "Rows", "Ranking for GSEA", "GSEA", "Redundancy removal", "Order",
                                "Columns", ""], "description": [
    "Gene-set enrichment of the 15 consensus NMF (cNMF) gene-expression programs (Fig. 2c, Extended "
    "Data Fig. 3d): the output of the annotation pipeline, from which the program labels were chosen.",
    f"One row per program and gene set for every non-redundant positively enriched gene set at FDR q < "
    f"{FDR_ALPHA} ({len(at):,} rows: GO {nlab['GO']:,}, Hallmark {nlab['Hallmark']:,}, Reactome "
    f"{nlab['Reactome']:,}).",
    "Genes ranked by cNMF gene-spectra score (signed, scale-free association of each gene with the "
    "program; Supplementary Table 3).",
    "Preranked GSEA (GSEApy) against MSigDB v2023.2 GO Biological Process (BP) + Molecular Function "
    "(MF), Hallmark and Reactome: score-weighted, no gene cutoff, 1,000 permutations, gene-set size "
    "5-500.",
    "GO and Reactome: a term was removed if a more significant retained term was hierarchically "
    "connected to it and covered >= 80% of its leading-edge genes. Hallmark: no removal (no hierarchy).",
    "Program; library (GO, Hallmark, Reactome); FDR, then NES, then unadjusted p.",
    "gene set: MSigDB v2023.2 name; library: GO BP / GO MF / Hallmark / Reactome. NES: normalized "
    "enrichment score; FDR q: GSEA FDR q-value (permutation-based, floor ~0.001).",
    "n LE / leading-edge genes: the leading-edge subset of the gene set, highest gene-spectra score "
    "first."]})

OUT.mkdir(parents=True)
at.to_csv(OUT / "ST_program_annotation_enrichment.tsv", sep="\t", index=False)
readme.to_csv(OUT / "ST_program_annotation_README.tsv", sep="\t", index=False)
widths = {"program": 5, "library": 8, "gene set": 40, "NES": 5, "FDR q": 6, "n LE": 4}
widths["leading-edge genes"] = (1046 - sum(int(w * 7 + 5) for w in widths.values()) - 5) // 7   # the rest of A4
write_workbook(OUT / "Supp Table 4.xlsx", [
    {"name": "enrichment", "df": at, "orientation": "landscape", "freeze": "D2",
     "text_cols": ["program", "library", "gene set", "leading-edge genes"],
     "wrap_cols": ["gene set", "leading-edge genes"], "widths": widths,
     "numfmt": {"NES": "0.00", "FDR q": "0.000", "n LE": "0"}},
    readme_sheet(readme)])
print("DONE ->", OUT, flush=True)
