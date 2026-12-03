#!/usr/bin/env bash
# submit_cluster_stability.sh — co-clustering of the Fig 2g variant|day profiles under cell subsampling
# (code/variant_clusters/cluster_stability.py, one light job): 1,000 random subsamples keep 70 % of each variant-day
# profile's perturbed cells and of each day's control cells; each subsample repeats the regression and the clustering
# of Fig 2g (k re-chosen by the silhouette rule), and every pair of profiles gets the fraction of subsamples in which it
# falls into one cluster: the input of the Fig 2g consensus clusters (t = 0.9), Fig 2h, ED4 c-d and the cluster table.
# Needs nb6 (submit_pipeline.sh runs it first). Single-threaded BLAS, fixed seed: identical re-runs.
# Writes ${SF3B1_OUT}/variant_clusters/cluster_coclustering_kstar_70pct/ (refused if it already holds results).
#
#   bash slurm/submit_cluster_stability.sh      [AFTER_OK=<id:id..>]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
OUT=${SF3B1_OUT}/variant_clusters/cluster_coclustering_kstar_70pct
[ -e "${OUT}/coclustering.tsv" ] && { echo "refusing: ${OUT} already holds results" >&2; exit 1; }
A1=${SF3B1_OUT}/6_cnmf_module_analysis_d4d6d9_15/regression/approach1_per_day_per_pert.tsv
[ -n "${AFTER_OK:-}" ] || [ -f "${A1}" ] || { echo "missing ${A1} (run nb6 first)" >&2; exit 1; }
J=$(sbatch --parsable ${PART_SHORT} ${AFTER_OK:+--dependency=afterok:${AFTER_OK}} --job-name=cluster_stability \
      --cpus-per-task=2 --mem-per-cpu=4000 --time=01:00:00 \
      --output=output/slurm_cluster_stability_%j.out --error=output/slurm_cluster_stability_%j.err \
      --wrap="${CONDA} && export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 && python code/variant_clusters/cluster_stability.py")
echo "-> ${OUT}"
echo "Submitted cluster stability job: ${J}"
