# Prime-editing SF3B1 variant screen — single-cell analysis

Analysis code for a pooled prime-editing screen of 86 SF3B1 variants (66 missense, 17 synonymous, 3 nonsense) and 10
intergenic control pegRNAs, profiled by single-cell RNA-seq (10x Genomics Flex, probe-based) with pegRNA capture at
three timepoints (d4, d6, d9), plus an independent d9 library (d9old) used as a held-out biological replicate.

Starting from the `cyto` count matrices and guide calls, the code covers:

- QC and the selection of cells with exactly one assigned pegRNA (called MOI = 1 here and in the code);
- Mixscape classification of perturbed cells, and a per-variant E-test;
- consensus NMF (cNMF) gene programs and each variant's effect on their usage (β);
- the clustering of the variants' β profiles, and the check on the held-out replicate;
- the single-cell panels of Fig 2 and Extended Data Figs 2–4, and Supplementary Tables 3–5.

```
code/              notebooks nb1–nb8; scripts for cNMF, the E-test, the d9old projection and the variant clusters;
                   figures/ (figure and table scripts); conf/ (configs)
slurm/             submit_pipeline.sh (the whole chain) and one script per step; notebooks/ (one job per notebook);
                   cyto/ (counting from the FASTQs); config.sh (site settings)
metadata/          the pegRNA → variant table and the cyto inputs (probe set, barcode whitelist, pegRNA library)
environment.yml    the conda environment
```

## Inputs

| Input | Source | Where the code expects it |
|---|---|---|
| Count matrices and guide calls (d4, d6, d9, d9_old) | GEO [GSE351846](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351846): processed files, `GSE351846_RAW.tar` ([GEO files](#geo-files)); or re-run `cyto` ([Upstream](#upstream-only-to-redo-the-counting)) | `$SF3B1_DATA/output/gex_<lib>/counts/output.filt.h5ad`, `$SF3B1_DATA/output/crispr_<lib>/assignments/output.assignments.tsv` |
| `cyto` mapping statistics (ED2 b only) | not on GEO: re-run `cyto` on the FASTQs ([Upstream](#upstream-only-to-redo-the-counting)) | `$SF3B1_DATA/output/{gex,crispr}_<lib>/stats/mapping_map.json` (d4, d6, d9) |
| FASTQs (only to re-run `cyto`) | SRA, deposited through GEO GSE351846 (BioProject PRJNA1549123) | `data/` in the repository ([Upstream](#upstream-only-to-redo-the-counting)) |
| pegRNA → variant table, `cyto` inputs | this repository | `metadata/` (the notebooks read `$SF3B1_DATA/metadata/`) |
| cNMF factorization (d4 + d6 + d9, K = 15) | GEO GSE351846: `cnmf_factorization_d4d6d9_k15.tar.gz` ([cNMF factorization and per-cell table](#cnmf-factorization-and-per-cell-table)); or a re-run ([Re-running cNMF](#re-running-cnmf)) | `$SF3B1_CNMF/cnmf_module_analysis_d4d6d9/cnmf/` |
| Gene sets and term hierarchies | MSigDB v2023.2 human gene sets `c5.go.bp`, `c5.go.mf`, `h.all` and `c2.cp.reactome`, saved as `GO_Biological_Process_2023`, `GO_Molecular_Function_2023`, `MSigDB_Hallmark_2020` and `Reactome_2022` (`<name>.human.gmt`); Gene Ontology `go-basic.obo` of release 2023-07-27 (as `go-basic_2023-07-27.obo`); Reactome release 86 `ReactomePathways.txt` and `ReactomePathwaysRelation.txt` (as `*_v86.txt`) | `$SF3B1_GMT/` |

`slurm/submit_pipeline.sh` checks that every input except the FASTQs is in place, the mapping statistics included,
before it submits anything.

### GEO files

GEO names each processed file after its sample and its `cyto` path, with `_` for `/`:
`GSM10145038_output_gex_d4_counts_output.filt.h5ad` is `output/gex_d4/counts/output.filt.h5ad`. The assignment tables
come gzipped, and the tar also holds `cyto`'s guide count matrices, which the analysis does not use. To put the files
in place, run this in the folder `SF3B1_DATA` points to (by default the repository):

```bash
tar -xf GSE351846_RAW.tar
for f in GSM*_output_*; do
  p=$(echo "$f" | sed -E 's#^GSM[0-9]+_output_(gex|crispr)_(d4|d6|d9|d9_old)_(counts|assignments)_#output/\1_\2/\3/#')
  [ "$p" != "$f" ] && mkdir -p "$(dirname "$p")" && mv "$f" "$p"
done
gunzip output/crispr_*/assignments/output.assignments.tsv.gz
```

### cNMF factorization and per-cell table

Two more GEO files belong to the Series as a whole (GEO adds the prefix `GSE351846_`).
`cnmf_factorization_d4d6d9_k15.tar.gz` holds every file the analysis reads from the factorization: its input counts,
the overdispersed genes, the consensus spectra and usages, the k-selection statistics and the 50 replicate spectra at
K = 15. Unpack it into the folder `SF3B1_CNMF` points to (by default `cnmf/` in the repository):

```bash
mkdir -p cnmf && tar -xzf GSE351846_cnmf_factorization_d4d6d9_k15.tar.gz -C cnmf
```

`cell_metadata.tsv.gz` has one row per QC-passed cell of the four libraries (guide call, Mixscape call, cell-cycle
phase, QC metrics, cNMF membership), its columns described in `cell_metadata_columns.tsv.gz`. The pipeline writes the
same table (`cell_metadata/`); it is not an input.

## Setup

```bash
conda env create -f environment.yml          # -> sc_env_310 (Python 3.10, all versions pinned)
```

`slurm/config.sh` holds every site setting with a default; put yours in `slurm/config.local.sh` (not tracked), for
example

```bash
CONDA_SH=$HOME/miniforge3/etc/profile.d/conda.sh
SF3B1_CNMF=/data/sf3b1/cnmf_deposit          # holds cnmf_module_analysis_d4d6d9/
SF3B1_GMT=/data/sf3b1/gmt
SF3B1_OUT=/data/sf3b1/run_1                  # a new folder per run
SLURM_ACCOUNT=my_account
SLURM_PART_SHORT=short
SLURM_PART_LONG=long
SLURM_CONSTRAINT=<one CPU type>
```

| Variable | Meaning | Default |
|---|---|---|
| `CONDA_SH`, `CONDA_ENV` | conda's shell hook and the environment | `~/miniforge3/etc/profile.d/conda.sh`, `sc_env_310` |
| `JUPYTER_KERNEL` | kernel the notebooks run in | `python3` (the environment's own) |
| `SF3B1_DATA` | folder holding `output/` (cyto) and `metadata/` | the repository |
| `SF3B1_CNMF` | folder holding `cnmf_module_analysis_d4d6d9/` | `./cnmf` |
| `SF3B1_GMT` | gene sets and term hierarchies | `./gmt` |
| `SF3B1_OUT` | output folder of a run (never overwritten) | `./output_notebooks` |
| `SLURM_ACCOUNT`, `SLURM_PART_SHORT`, `SLURM_PART_LONG` | account; partitions for jobs up to 4 h and up to 24 h | cluster defaults |
| `SLURM_CONSTRAINT` | node feature selecting one CPU type (see [Reproducibility](#reproducibility)) | none |

No GPU is needed; the largest jobs request 32 cores (nb1: 320 GB of memory, the other notebooks up to 192 GB).

## Running

From the repository root,

```bash
bash slurm/submit_pipeline.sh
```

checks the inputs and submits the whole chain into `$SF3B1_OUT` (refused if it exists). The cNMF factorization is read
from `$SF3B1_CNMF`, not re-run. Slurm logs go to `output/`, those of the d9old projection to `logs/`.

```
nb1  1_QC_processing                 QC, gene harmonisation, normalisation, guide calls, cell-cycle phases
 ├─ nb2  2_cell_cycle_analysis       cell cycle before MOI filtering (supporting)
 └─ nb3  3_perturbation_effect_…     MOI = 1 cells, Mixscape (perturbed vs not), per-variant LDA
     ├─ nb4  4_perturbation_time_series_analysis    guide abundance over days, relative to control (fitness)
     ├─ 5_2  5_2_perturbation_cell_cycle_ncounts_…   cell-cycle composition and counts per variant
     ├─ 5_DE 5_DE_analysis           per-variant Wilcoxon DE vs control (fold changes in Fig 2h, ED4 f)
     │    ├─ 5_3  5_3_perturbation_cluster_umaps    (supporting)
     │    └─ 5_4  5_4_K700E_splicing_signature      (supporting)
     ├─ nb6  6_cnmf_module_analysis_cov             program usage regression (β), program annotation (preranked GSEA)
     │    ├─ nb7  7_cnmf_module_visualization       (supporting)
     │    ├─ variant clusters: co-clustering under 70 % cell subsampling (Fig 2g consensus clusters)
     │    └─ Supplementary Tables 3–5
     ├─ E-test per day (code/scperturb_etest.py)
     └─ d9old projection (code/project_biol_replicate.py) → nb8 8_d9old_validation
figures (slurm/submit_figures.sh) → silhouette of the Fig 2g clusters (Results)
per-cell table (slurm/submit_cell_metadata.sh)
```

Every step also runs on its own once its inputs exist, from the repository root:
`sbatch slurm/notebooks/submit_<notebook>.sh` for a notebook, and `bash slurm/submit_<step>.sh` for
`figures`, `supp_tables`, `cluster_stability`, `cluster_silhouette`, `cell_metadata` and `d9old_projection`. Each
refuses to overwrite existing results.

### Re-running cNMF

`bash slurm/submit_cnmf.sh` re-runs the factorization of the d4, d6 and d9 MOI = 1 cells
(`code/conf/cnmf.yaml`: 16 values of k, 50 iterations, seed 42, 5,000 genes) into a new `$SF3B1_CNMF`
(prepare → factorize → combine → k selection → consensus at K = 15, density threshold 0.35; logs in `logs/`). It needs
nb3's output.

### Upstream (only to redo the counting)

The `slurm/cyto/` scripts run [`cyto`](https://arcinstitute.org/tools/cyto)
0.4.0 (Arc Institute), which calls `geomux` for the guide assignment (versions 0.5.1–0.5.5 give identical calls).
Neither is in `environment.yml`; install both on your `PATH`. Download the 16 FASTQs from SRA (BioProject
PRJNA1549123) and save them in `data/` under the names they were submitted with,
`MG_{GEX,CRISPR}_{D4,D6,D9,D9_old}_SF3B1_S1_L001_R{1,2}_001.fastq.gz` (R1: cell barcode and UMI; R2: probe or guide
read). Then, from the repository root, for each library (d4, d6, d9, d9_old):

```bash
mkdir -p output
sbatch slurm/cyto/cyto_gex_d4.sh             # add your --account / --partition
sbatch slurm/cyto/cyto_crispr_d4.sh
```

The jobs (64 cores and 512 GB each) write `output/gex_<lib>/` (counts) and `output/crispr_<lib>/` (guide calls), each
with its mapping statistics in `stats/`, using the probe set, pegRNA library and barcode whitelist in `metadata/`.
Guides are assigned with at least 5 guide UMIs per cell and FDR < 0.05 (`cyto`'s defaults).

## Outputs

`$SF3B1_OUT/` holds one folder per notebook (`1_QC_processing/` …, with the executed notebook), and:

| Folder | Content |
|---|---|
| `6_cnmf_module_analysis_d4d6d9_15/` | β regression (`regression/approach1_per_day_per_pert.tsv`) |
| `6_cnmf_module_analysis_d4d6d9_15_score_annotation_gsea/` | program annotation |
| `scperturb_etest/` | E-test per day |
| `cnmf_module_analysis_d4d6d9_with_d9old/` | usage matrix with the projected d9old cells |
| `variant_clusters/` | 70 % co-clustering of the β profiles, silhouette of the Fig 2g clusters |
| `manuscript_figures/` | one folder per panel; `assembly/`: Fig 2 (also a version with panel a centred on the control cells), ED2, ED3 and ED4 as PDF + PNG |
| `supplementary_tables/` | `ST3_W/`, `ST4_program_annotation/`, `ST5_H/` (Excel + one TSV per sheet) |
| `cell_metadata/` | per-cell table |

### Figure panels

Panel folders are named by their slot; the scripts are in `code/figures/` and share `panel_style.py` (colours, text
sizes, program names, folder names). Each script makes its panel as published, with no settings to pass;
`slurm/submit_figures.sh` runs them in order.

| Panel | Content | Script |
|---|---|---|
| Fig 2a | LDA of the perturbed cells per variant | `fig2b_combined_lda.py` |
| Fig 2b | analysis overview | `fig2_overview_schematic.py` |
| Fig 2c | program gene loadings (W, top 50 genes) | `fig2_W_blocks.py` |
| Fig 2d | β per variant, day and program | `fig2c_module_beta_heatmap.py` |
| Fig 2e | program β vs fitness (cell abundance relative to control) | `fig2d_apoptosis_fitness.py` |
| Fig 2f | cell-cycle program β vs G1 fraction of the perturbed cells | `fig2d_cell_cycle.py` |
| Fig 2g | consensus clusters of the β profiles | `fig2e_data_clusters.py` |
| Fig 2h | fold changes of the programs' gene sets in the members of selected clusters | `fig2_signature_heatmap.py` |
| ED2 b | mapping rates | `ed2_mapping_rate.py` |
| ED2 c–e | QC distributions and cut-offs | `ed2_qc_dist.py` (data: `ed2_qc_extract.py`) |
| ED2 f | guides per cell (MOI) | `ed2_moi_distribution.py` |
| ED2 g | cells per guide | `ed2_cells_per_guide.py` |
| ED3 a | choice of K | `ed3_kselection.py` |
| ED3 b–c | stability of the programs across iterations | `ed3_module_stability.py` |
| ED3 d | program gene loadings, all programs | `fig2_W_heatmap.py` |
| ED3 e | program usage of the perturbed cells | `fig2_usage_matrix.py` |
| ED3 f | cell-cycle composition | `ed2_cellcycle_composition.py` (data: `ed2_cellcycle_extract.py`) |
| ED4 a, b, e | d9old replicate | `ed3_d9old.py` |
| ED4 c–d | co-clustering and cut-off of the consensus clusters | `ed_cluster_cutoff.py` |
| ED4 f | top genes per program (fold changes) | `fig2_signature_heatmap.py` |
| ED4 g | per-cell usage shifts | `fig2h_usage_scatter.py` |
| — | cluster table (`EDx_cluster_table/`) | `ed_cluster_stability_table.py` |
| assemblies | Fig 2, ED2–ED4 | `fig2_layout_preview.py`, `ed_layout_preview.py` |

Supplementary Tables 3–5: `supp_table_W_H.py` (ST3, ST5) and `supp_table_program_annotation.py` (ST4), run by
`slurm/submit_supp_tables.sh`.

## Reproducibility

Two runs give identical outputs when:

- every random step is seeded (Mixscape's nearest neighbours `random_state = 0`, per-permutation E-test seeds, cNMF
  seed 42, gseapy seed 42, the co-clustering and silhouette seeds) — fixed in the code;
- Python's hash seed is fixed (`PYTHONHASHSEED=0`) and PDFs carry a fixed date (`SOURCE_DATE_EPOCH=0`) — `slurm/config.sh`;
- all jobs run on one CPU type (`SLURM_CONSTRAINT`): numba compiles the nearest-neighbour search of Mixscape and of
  the Fig 2a embedding for the host CPU, so near-tied neighbours, and with them borderline Mixscape calls, can differ
  between CPU types.

## Conventions

- Libraries and days: `d4`, `d6`, `d9` and `d9old`, an independent d9 library left out of the cNMF training and
  projected onto the programs (nb8). Its `cyto` folders and GEO files are named `d9_old` (GEO samples GSM10145044 and
  GSM10145045).
- cNMF programs are `program_0` … `program_14` in the data and p1–p15 in figures and tables.
- Variants are named by their protein change (`K700E`, `T358A`, …); nonsense variants end in `*` (`G241*`, `G330*`,
  `R318*`). The control (intergenic pegRNAs) is `NTC` in the data and "control" in figures.
- Some script names predate the final figure numbering (e.g. `fig2b_combined_lda.py` makes Fig 2a); the table under
  [Figure panels](#figure-panels) maps each panel to its script.

## Licence

MIT (`LICENSE`).
