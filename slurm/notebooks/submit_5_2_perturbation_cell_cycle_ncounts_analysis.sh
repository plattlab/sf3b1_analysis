#!/bin/bash
#SBATCH --job-name=pert_cell_cycle_ncounts
#SBATCH --output=output/slurm_pert_cell_cycle_ncounts_%j.out
#SBATCH --error=output/slurm_pert_cell_cycle_ncounts_%j.err
#SBATCH --time=11:59:00
#SBATCH --cpus-per-task=32
#SBATCH --mem-per-cpu=6000
# Executes code/5_2_perturbation_cell_cycle_ncounts_analysis.ipynb with nbconvert; outputs and the executed copy go to <output tree>/5_2_perturbation_cell_cycle_ncounts_analysis/.
# Submit from the repository root, through slurm/submit_pipeline.sh or directly: sbatch [--account=...] [--partition=...] slurm/notebooks/submit_5_2_perturbation_cell_cycle_ncounts_analysis.sh
# (settings: slurm/config.sh).
set -euo pipefail

BASE=${SLURM_SUBMIT_DIR:-$(pwd)}                      # the repository root
[ -f "${BASE}/slurm/config.sh" ] || { echo "submit from the repository root (no slurm/config.sh in ${BASE})" >&2; exit 1; }
source "${BASE}/slurm/config.sh"
source "${CONDA_SH}" && conda activate "${CONDA_ENV}"

NB_IN=${BASE}/code/5_2_perturbation_cell_cycle_ncounts_analysis.ipynb
NB_OUT_DIR=$(python "${BASE}/code/sc_paths.py" --get output_notebooks)/5_2_perturbation_cell_cycle_ncounts_analysis
NB_OUT_NAME=5_2_perturbation_cell_cycle_ncounts_analysis.executed.ipynb

mkdir -p "${NB_OUT_DIR}"
cd "${BASE}"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export JAX_PLATFORM_NAME=cpu
export NUMBA_CACHE_DIR=$(mktemp -d)

jupyter nbconvert \
  --to notebook \
  --execute "${NB_IN}" \
  --output "${NB_OUT_NAME}" \
  --output-dir "${NB_OUT_DIR}" \
  --ExecutePreprocessor.kernel_name="${JUPYTER_KERNEL}" \
  --ExecutePreprocessor.timeout=-1

echo "Notebook execution finished: ${NB_OUT_DIR}/${NB_OUT_NAME}"
