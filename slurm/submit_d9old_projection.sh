#!/usr/bin/env bash
# submit_d9old_projection.sh — projects the held-out d9old replicate onto the d4 + d6 + d9 cNMF
# factorization (code/project_biol_replicate.py; the input of nb8 and ED4 a / b / e). NNLS of the d9old MOI-1 cells on
# the consensus spectra (K = 15, density threshold 0.35), with cNMF's own preprocessing (raw counts scaled by the
# training per-gene SD, read from the factorization's counts_for_cnmf.h5ad).
#   input   nb3's combined_moi1_with_mixscape_annotations.h5ad in SF3B1_OUT; the factorization in SF3B1_CNMF
#   output  ${SF3B1_OUT}/cnmf_module_analysis_d4d6d9_with_d9old/cnmf/usage.k_15.dt_0_35.tsv (training + d9old cells)
#
#   bash slurm/submit_d9old_projection.sh      [PROJ_AFTER_OK=<id:id..>: wait for upstream jobs]
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
cd "${REPO}"
source slurm/config.sh

OUT_DIR=${SF3B1_OUT}/cnmf_module_analysis_d4d6d9_with_d9old
RAW=${SF3B1_OUT}/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad
[ -e "${OUT_DIR}/cnmf/usage.k_15.dt_0_35.tsv" ] && { echo "refusing: ${OUT_DIR} already holds a projection" >&2; exit 1; }
LOG_DIR=${REPO_DIR}/logs
mkdir -p "${LOG_DIR}"

PRE="${CONDA} && export OMP_NUM_THREADS=\${SLURM_CPUS_PER_TASK} MKL_NUM_THREADS=\${SLURM_CPUS_PER_TASK} OPENBLAS_NUM_THREADS=\${SLURM_CPUS_PER_TASK} && cd code"
PYCMD="python project_biol_replicate.py '+projection.days=[d9old]' \
'+projection.consensus_k=15' '+projection.density_threshold=0.35' '+projection.output_dir=${OUT_DIR}' 'data.raw_path=${RAW}'"

JID=$(sbatch --parsable ${PART_SHORT} ${PROJ_AFTER_OK:+--dependency=afterok:${PROJ_AFTER_OK}} \
    --job-name=proj_d9old --cpus-per-task=4 --mem-per-cpu=32G --time=04:00:00 \
    --output="${LOG_DIR}/proj_d9old_%j.out" --error="${LOG_DIR}/proj_d9old_%j.err" \
    --wrap="${PRE} && ${PYCMD}")
echo "Submitted d9old projection job: ${JID}"
echo "  -> ${OUT_DIR}/cnmf/usage.k_15.dt_0_35.tsv"
