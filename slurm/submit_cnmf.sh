#!/usr/bin/env bash
# submit_cnmf.sh — the cNMF factorization (Kotliar et al. 2019; cnmf 1.7.1) of the MOI-1 cells of d4, d6 and
# d9. The d9old replicate is held out and projected afterwards (submit_d9old_projection.sh).
#   settings  code/conf/cnmf.yaml (k grid, 50 iterations, seed 42, 5,000 highly variable genes)
#   input     nb3's combined_moi1_with_mixscape_annotations.h5ad in SF3B1_OUT (code/conf/data/moi1_d4d6d9.yaml)
#   output    ${SF3B1_CNMF}/cnmf_module_analysis_d4d6d9/cnmf/ (refused if cnmf_module_analysis_d4d6d9 exists)
# Five chained steps of code/run_cnmf.py: prepare -> factorize (array job, one task per iteration x k) -> combine ->
# k_selection (stability and error per k, ED3 a) -> consensus at the chosen K = 15, density threshold 0.35.
#
# The manuscript's factorization is deposited on Zenodo (README); the pipeline reads it from SF3B1_CNMF and never runs
# this script. The prepare / factorize / combine resources are those of the original run; k_selection and consensus
# were run by hand there.
#
#   bash slurm/submit_cnmf.sh       [EXTRA='<hydra overrides>']
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
cd "${REPO}"
source slurm/config.sh

CONF_FILE=code/conf/cnmf.yaml
OUT=${SF3B1_CNMF}/cnmf_module_analysis_d4d6d9
[ -e "${OUT}" ] && { echo "refusing: ${OUT} exists (never overwrite; set SF3B1_CNMF to a new folder)" >&2; exit 1; }
LOG_DIR=${REPO_DIR}/logs
mkdir -p "${LOG_DIR}"

# array size = n_iter x number of k values, read from the config
N_ITER=$(awk -F: '/^n_iter:/ {gsub(/[ \t]/, "", $2); print $2}' "${CONF_FILE}")
N_K=$(awk -F'[][]' '/^k_grid:/ {print split($2, a, ",")}' "${CONF_FILE}")
ARRAY_END=$(( N_ITER * N_K - 1 ))
EXTRA=${EXTRA:+ ${EXTRA}}
echo "cNMF d4 + d6 + d9: ${CONF_FILE}, ${N_ITER} iterations x ${N_K} k values (array 0..${ARRAY_END}) -> ${OUT}"

PRE="${CONDA} && export OMP_NUM_THREADS=\${SLURM_CPUS_PER_TASK} MKL_NUM_THREADS=\${SLURM_CPUS_PER_TASK} OPENBLAS_NUM_THREADS=\${SLURM_CPUS_PER_TASK} && cd code"
step() {   # step <name> <dependency or -> <cpus> <mem per cpu> <time> [sbatch options ...] -- <hydra overrides ...>
  local name=$1 dep=$2 cpus=$3 mem=$4 time=$5; shift 5
  local opts=(--output="${LOG_DIR}/cnmf_${name}_%j.out" --error="${LOG_DIR}/cnmf_${name}_%j.err")
  [ "${dep}" != - ] && opts+=(--dependency="${dep}")
  while [ "$1" != -- ]; do opts+=("$1"); shift; done; shift          # later options win (the array's log names)
  sbatch --parsable ${PART_LONG} --job-name="cnmf_${name}" --cpus-per-task="${cpus}" --mem-per-cpu="${mem}" \
    --time="${time}" "${opts[@]}" --wrap="${PRE} && python run_cnmf.py $*${EXTRA}"
}
J1=$(step prepare - 4 100G 01:00:00 -- step=prepare)
J2=$(step factorize "afterok:${J1}" 4 8G 14:00:00 --array="0-${ARRAY_END}" \
       --output="${LOG_DIR}/cnmf_factorize_%A_%a.out" --error="${LOG_DIR}/cnmf_factorize_%A_%a.err" -- step=factorize)
J3=$(step combine "afterany:${J2}" 4 16G 24:00:00 -- step=combine)
J4=$(step kselection "afterok:${J3}" 4 32G 24:00:00 -- step=k_selection)
J5=$(step consensus "afterok:${J4}" 4 32G 12:00:00 -- step=consensus consensus_k=15 density_threshold=0.35)
echo "prepare ${J1} -> factorize ${J2} [0..${ARRAY_END}] -> combine ${J3} -> k_selection ${J4} -> consensus ${J5}"
echo "logs: ${LOG_DIR}/cnmf_*"
