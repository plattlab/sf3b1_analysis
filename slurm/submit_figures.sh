#!/usr/bin/env bash
# submit_figures.sh — the manuscript figures: Fig 2 and Extended Data Figs 2-4. Every panel is rendered at its final
# size and style, then the figures are assembled. Five Slurm jobs write <SF3B1_OUT>/<FIG_ROOT>/ (default
# manuscript_figures; refused if it exists):
#
#   prep      QC / guide / cell-cycle extracts (_qc_cache); ED3 b-c (distances between the cNMF replicate components);
#             Fig 2a and its version centred on the control cells (the first run computes the LDA embedding)
#   fig2      Fig 2b-h, ED4 c-d / f / g, the cluster table (EDx_cluster_table)
#   ed        ED2 b-g, ED3 a / d / f, ED4 a / b / e
#   ed3e      ED3 e (reads the cells)
#   assembly  assembly/Fig2, Fig2_a-centered (panel a centred on the control cells), ED2, ED3, ED4 (PDF + PNG)
#
# Inputs: the notebooks nb1-nb8, the E-test and the 70 % co-clustering (submit_cluster_stability.sh) in SF3B1_OUT;
# submit_pipeline.sh runs this after them (AFTER_OK=<job ids>). Each panel's folder is named by its figure slot
# (fig2a_..., ed2b_..., ed4abe_...; panel_style._PANEL_DIR).
#
#   bash slurm/submit_figures.sh     [FIG_ROOT=<name>] [AFTER_OK=<id:id..>]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh

FIG_ROOT=${FIG_ROOT:-manuscript_figures}
V=${SF3B1_OUT}/${FIG_ROOT}
export FIG_ROOT

STAGE=${1:-submit}
if [ "${STAGE}" = submit ]; then
  [ -e "${V}" ] && { echo "refusing: ${V} exists (never overwrite)" >&2; exit 1; }
  mkdir -p "${V}"
  sub() {   # sub <stage> <afterok ids, or -> <cpus> <MB per cpu> <time>
    local dep=""
    [ "$2" != - ] && [ -n "$2" ] && dep="--dependency=afterok:$2"
    sbatch --parsable ${PART_SHORT} ${dep} --job-name="fig_$1" --cpus-per-task="$3" --mem-per-cpu="$4" --time="$5" \
      --output="output/slurm_fig_$1_%j.out" --error="output/slurm_fig_$1_%j.err" --wrap="bash slurm/submit_figures.sh $1"
  }
  JP=$(sub prep "${AFTER_OK:--}" 4 12000 03:00:00)
  JF=$(sub fig2 "${JP}" 1 16000 02:00:00)
  JE=$(sub ed "${JP}" 1 8000 01:00:00)
  JU=$(sub ed3e "${JP}" 2 16000 01:00:00)
  JA=$(sub assembly "${JF}:${JE}:${JU}" 1 4000 00:30:00)
  echo "figures -> ${V}: prep ${JP} | fig2 ${JF} | ed ${JE} | ed3e ${JU} | assembly ${JA}"
  echo "Submitted Fig 2 panels job: ${JF}"          # (writes Fig 2g's cluster assignments)
  echo "Submitted figures job: ${JA}"
  exit 0
fi

# ── job side ─────────────────────────────────────────────────────────────────────────────────────────────────────────
set +u; . "${CONDA_SH}"; conda activate "${CONDA_ENV}"; set -u
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export SF3B1_PANELS_SUBDIR=${FIG_ROOT}                                  # the figure folder every script writes into
run() { echo "== $*"; python "code/figures/$1" "${@:2}"; }              # run <script> [arguments]

case "${STAGE}" in
prep)
  run ed3_module_stability.py                                          # ED3 b-c
  run ed2_qc_extract.py                                                # _qc_cache: ED2 c-g
  run ed2_cellcycle_extract.py                                         # _qc_cache: ED3 f
  run fig2b_combined_lda.py                                            # Fig 2a (computes the LDA embedding)
  run fig2b_combined_lda.py centered                                   # Fig 2a centred on the control cells
  ;;
fig2)
  run fig2_overview_schematic.py                                       # 2b
  run fig2_W_blocks.py                                                 # 2c
  run fig2c_module_beta_heatmap.py                                     # 2d
  run fig2d_apoptosis_fitness.py                                       # 2e
  run fig2d_cell_cycle.py                                              # 2f
  run fig2e_data_clusters.py                                           # 2g (its cluster assignments feed the rest)
  run fig2_signature_heatmap.py                                        # 2h
  run ed_cluster_cutoff.py                                             # ED4 c-d
  run ed_cluster_stability_table.py                                    # EDx table
  run fig2_signature_heatmap.py ed4f                                   # ED4 f
  run fig2h_usage_scatter.py                                           # ED4 g
  ;;
ed)
  run ed2_mapping_rate.py                                              # ED2 b
  run ed2_qc_dist.py n_genes                                           # ED2 c
  run ed2_qc_dist.py pct_mt                                            # ED2 d
  run ed2_qc_dist.py total_counts                                      # ED2 e
  run ed2_moi_distribution.py                                          # ED2 f
  run ed2_cells_per_guide.py                                           # ED2 g
  run ed3_kselection.py                                                # ED3 a
  run fig2_W_heatmap.py                                                # ED3 d
  run ed2_cellcycle_composition.py                                     # ED3 f
  run ed3_d9old.py                                                     # ED4 a / b / e
  ;;
ed3e)
  run fig2_usage_matrix.py                                             # ED3 e
  ;;
assembly)
  run fig2_layout_preview.py                                           # assembly/Fig2, Fig2_a-centered
  run ed_layout_preview.py                                             # assembly/ED2, ED3, ED4
  ;;
*) echo "unknown stage ${STAGE}" >&2; exit 1 ;;
esac
echo ALL_DONE
