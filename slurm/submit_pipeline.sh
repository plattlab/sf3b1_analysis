#!/usr/bin/env bash
# submit_pipeline.sh — the single-cell analysis of the paper, from the cyto outputs (GEO GSE351846) to the figures,
# Supplementary Tables 3-5 and the per-cell table: one chain of Slurm jobs writing the output tree SF3B1_OUT (refused if
# it exists). The cNMF factorization is read from SF3B1_CNMF (the data deposit) and not re-run
# (slurm/submit_cnmf.sh would re-run it). Settings: slurm/config.sh / slurm/config.local.sh.
#
#   nb1  QC, guide assignment, cell-cycle phases
#    ├─ nb2  cell cycle before MOI filtering                                         (supporting)
#    └─ nb3  MOI-1 cells, Mixscape
#        ├─ nb4  time series · 5_2  cell cycle and counts · 5_DE  differential expression
#        │       └─ 5_3  cluster UMAPs (supporting) · 5_4  K700E splicing signature (supporting)
#        ├─ nb6  cNMF program usage regression (beta) and program annotation
#        │       ├─ nb7  program visualization (supporting; also after 5_DE)
#        │       ├─ co-clustering of the variant profiles, 70 % cell subsampling (submit_cluster_stability.sh)
#        │       └─ Supplementary Tables 3-5 (submit_supp_tables.sh)
#        ├─ E-test per day, d4 / d6 / d9 (code/scperturb_etest.py, seeded permutations)
#        └─ d9old projection (submit_d9old_projection.sh) ─ nb8 (also after nb6)
#   figures (submit_figures.sh, after all of the above) ─ silhouette of the Fig 2g clusters (submit_cluster_silhouette.sh)
#   per-cell table (submit_cell_metadata.sh, after nb1, nb3 and the projection)
#
# Identical re-runs: every random step is seeded, PYTHONHASHSEED and SOURCE_DATE_EPOCH are fixed (slurm/config.sh), and all
# jobs should run on one CPU type (SLURM_CONSTRAINT): numba compiles the nearest-neighbour search of Mixscape and of the
# Fig 2a embedding for the host CPU, so borderline Mixscape calls can differ between CPU types.
#
#   bash slurm/submit_pipeline.sh       [FIG_ROOT=manuscript_figures]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
export FIG_ROOT=${FIG_ROOT:-manuscript_figures}

# ── inputs (README: where each comes from) ───────────────────────────────────────────────────────────────────────────
[ -e "${SF3B1_OUT}" ] && { echo "refusing: ${SF3B1_OUT} exists (never overwrite; set SF3B1_OUT to a new folder)" >&2; exit 1; }
MISS=0
need() { [ -e "$1" ] || { echo "missing input: $1" >&2; MISS=1; }; }
for L in d4 d6 d9 d9_old; do
  need "${SF3B1_DATA}/output/gex_${L}/counts/output.filt.h5ad"
  need "${SF3B1_DATA}/output/crispr_${L}/assignments/output.assignments.tsv"
done
for L in d4 d6 d9; do
  need "${SF3B1_DATA}/output/gex_${L}/stats/mapping_map.json"
  need "${SF3B1_DATA}/output/crispr_${L}/stats/mapping_map.json"
done
need "${SF3B1_DATA}/metadata/pegRNA_names.csv"
need "${SF3B1_CNMF}/cnmf_module_analysis_d4d6d9/cnmf/usage.k_15.dt_0_35.tsv"
need "${SF3B1_CNMF}/cnmf_module_analysis_d4d6d9/cnmf/cnmf_tmp"
for f in GO_Biological_Process_2023.human.gmt GO_Molecular_Function_2023.human.gmt MSigDB_Hallmark_2020.human.gmt \
         Reactome_2022.human.gmt go-basic_2023-07-27.obo ReactomePathways_v86.txt ReactomePathwaysRelation_v86.txt; do
  need "${SF3B1_GMT}/${f}"
done
[ "${MISS}" = 0 ] || exit 1
mkdir -p "${SF3B1_OUT}"
echo "output tree ${SF3B1_OUT}   (cNMF ${SF3B1_CNMF}; CPU constraint: ${SLURM_CONSTRAINT:-none})"

ids() { local IFS=:; echo "$*"; }                                    # the non-empty job ids, joined by ':'
nb() {    # nb <afterok ids or ""> <wrapper>: a notebook; resources from the wrapper's #SBATCH lines
  sbatch --parsable ${PART_LONG} ${1:+--dependency=afterok:$1} "$2"
}
job() {   # job <afterok ids or ""> <name> <cpus> <MB per cpu> <time> <partition option> <command>
  sbatch --parsable $6 ${1:+--dependency=afterok:$1} --job-name="$2" --cpus-per-task="$3" --mem-per-cpu="$4" \
    --time="$5" --output="output/slurm_$2_%j.out" --error="output/slurm_$2_%j.err" --wrap="${CONDA} && $7"
}
got() { sed -n "s/^Submitted $1 job: //p" | tail -1; }               # the id a submit_*.sh script prints

# ── notebooks ────────────────────────────────────────────────────────────────────────────────────────────────────────
J1=$(nb  ""                    slurm/notebooks/submit_1_QC_processing.sh)
J2=$(nb  "${J1}"               slurm/notebooks/submit_2_cell_cycle_analysis.sh)
J3=$(nb  "${J1}"               slurm/notebooks/submit_3_perturbation_effect_analysis.sh)
J4=$(nb  "${J3}"               slurm/notebooks/submit_4_perturbation_time_series.sh)
JDE=$(nb "${J3}"               slurm/notebooks/submit_5_DE_analysis.sh)
J52=$(nb "${J3}"               slurm/notebooks/submit_5_2_perturbation_cell_cycle_ncounts_analysis.sh)
J53=$(nb "$(ids ${J3} ${JDE})" slurm/notebooks/submit_5_3_perturbation_cluster_umaps.sh)
J54=$(nb "${JDE}"              slurm/notebooks/submit_5_4_K700E_splicing_signature.sh)
J6=$(nb  "${J3}"               slurm/notebooks/submit_6_cnmf_module_analysis.sh)
J7=$(nb  "$(ids ${J6} ${JDE})" slurm/notebooks/submit_7_cnmf_module_visualization.sh)
echo "notebooks: nb1 ${J1} | nb2 ${J2} | nb3 ${J3} | nb4 ${J4} | 5_DE ${JDE} | 5_2 ${J52} | 5_3 ${J53} | 5_4 ${J54} | nb6 ${J6} | nb7 ${J7}"

# ── E-test per day (scPerturb energy-distance test, seeded permutations) ─────────────────────────────────────────────
JET=""
for D in d4 d6 d9; do
  JET=$(ids ${JET} $(job "${J3}" "etest_${D}" 8 8000 06:00:00 "${PART_LONG}" "DAY=${D} ETEST_SEED=0 python code/scperturb_etest.py"))
done
echo "E-test: ${JET}"

# ── variant clusters: co-clustering of the profiles under 70 % cell subsampling ───────────────────────────────────
JCS=$(AFTER_OK="${J6}" bash slurm/submit_cluster_stability.sh | got "cluster stability")
echo "clusters: co-clustering ${JCS}"

# ── d9old replicate: projection onto the programs, then nb8 ─────────────────────────────────────────────────────────
JPROJ=$(PROJ_AFTER_OK="${J3}" bash slurm/submit_d9old_projection.sh | got "d9old projection")
J8=$(nb "$(ids ${JPROJ} ${J6})" slurm/notebooks/submit_8_d9old_validation.sh)
echo "d9old: projection ${JPROJ} | nb8 ${J8}"

# ── tables ───────────────────────────────────────────────────────────────────────────────────────────────────────────
JST=$(AFTER_OK="${J6}" bash slurm/submit_supp_tables.sh | got "supplementary tables")
JCM=$(AFTER_OK="$(ids ${J1} ${J3} ${JPROJ})" bash slurm/submit_cell_metadata.sh | got "cell metadata")
echo "tables: supplementary ${JST} | per-cell ${JCM}"

# ── figures, then the silhouette of the Fig 2g clusters (it checks them against the figures' assignments) ────────────
ALL=$(ids ${J1} ${J2} ${J3} ${J4} ${JDE} ${J52} ${J53} ${J54} ${J6} ${J7} ${JET} ${JCS} ${JPROJ} ${J8})
FIG=$(AFTER_OK="${ALL}" bash slurm/submit_figures.sh)
echo "${FIG}" | grep -v "^Submitted" || true
JF2=$(echo "${FIG}" | got "Fig 2 panels")
JSIL=$(AFTER_OK="${JF2}" bash slurm/submit_cluster_silhouette.sh | got "cluster silhouette")
echo "silhouette: ${JSIL}"
echo "all submitted; results in ${SF3B1_OUT}, logs in output/slurm_*"
