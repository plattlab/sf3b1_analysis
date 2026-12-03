#!/usr/bin/env bash
# submit_cluster_silhouette.sh — mean silhouette width of the Fig 2g consensus clusters (t = 0.9, 70 % co-clustering)
# against 10,000 random groupings of the same sizes (code/variant_clusters/cluster_silhouette.py; the Results'
# 0.64 versus -0.19, p < 0.0001). One light job (small TSVs). Needs nb6, the 70 % co-clustering
# (submit_cluster_stability.sh) and the figures (submit_figures.sh): its clusters are checked against Fig 2g's
# assignments in <FIG_ROOT>. Writes ${SF3B1_OUT}/variant_clusters/cluster_silhouette_consensus0.9_70pct/ (refused if it
# already holds results).
#
#   bash slurm/submit_cluster_silhouette.sh     [AFTER_OK=<id:id..>] [FIG_ROOT=manuscript_figures]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
FIG_ROOT=${FIG_ROOT:-manuscript_figures}
ASSIGN=${SF3B1_OUT}/${FIG_ROOT}/fig2g_data_clusters/fig2g_dataclusters_gated_consensus0.9_70pct_assignments.tsv
OUT=${SF3B1_OUT}/variant_clusters/cluster_silhouette_consensus0.9_70pct
[ -e "${OUT}/silhouette_summary.tsv" ] && { echo "refusing: ${OUT} already holds results" >&2; exit 1; }
[ -n "${AFTER_OK:-}" ] || [ -f "${ASSIGN}" ] || { echo "missing ${ASSIGN} (submit_figures.sh first)" >&2; exit 1; }
J=$(sbatch --parsable ${PART_SHORT} ${AFTER_OK:+--dependency=afterok:${AFTER_OK}} --job-name=cluster_silhouette \
      --cpus-per-task=1 --mem-per-cpu=4000 --time=00:20:00 \
      --output=output/slurm_cluster_silhouette_%j.out --error=output/slurm_cluster_silhouette_%j.err \
      --wrap="${CONDA} && export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SF3B1_PANELS_SUBDIR=${FIG_ROOT} && python code/variant_clusters/cluster_silhouette.py")
echo "-> ${OUT}"
echo "Submitted cluster silhouette job: ${J}"
