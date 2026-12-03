#!/usr/bin/env bash
# submit_cell_metadata.sh — the per-cell table of the data deposit (code/export_cell_metadata.py, one job): every QC-passed
# cell of the four libraries with its library, guide call, MOI, Mixscape class, cell-cycle phase, QC metrics and whether
# it is in the cNMF training set or the projected d9old set. Reads only the obs tables of the nb1 / nb3 objects, the
# row names of the cNMF usage matrix and the d9old projection; cross-checks them, also against the barcodes of the
# cyto count files. Writes ${SF3B1_OUT}/cell_metadata/ (refused if it exists).
#
#   bash slurm/submit_cell_metadata.sh      [AFTER_OK=<id:id..>]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
export CELL_META_NAME=${CELL_META_NAME:-cell_metadata}
[ -e "${SF3B1_OUT}/${CELL_META_NAME}" ] && { echo "refusing: ${SF3B1_OUT}/${CELL_META_NAME} exists" >&2; exit 1; }
J=$(sbatch --parsable ${PART_SHORT} ${AFTER_OK:+--dependency=afterok:${AFTER_OK}} --job-name=cell_metadata \
      --cpus-per-task=4 --mem-per-cpu=8000 --time=01:00:00 \
      --output=output/slurm_cell_metadata_%j.out --error=output/slurm_cell_metadata_%j.err \
      --wrap="${CONDA} && python code/export_cell_metadata.py")
echo "-> ${SF3B1_OUT}/${CELL_META_NAME}"
echo "Submitted cell metadata job: ${J}"
