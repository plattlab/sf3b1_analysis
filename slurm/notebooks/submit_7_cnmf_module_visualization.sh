#!/bin/bash
#SBATCH --job-name=cnmf_viz7
#SBATCH --output=output/slurm_cnmf_viz7_%j.out
#SBATCH --error=output/slurm_cnmf_viz7_%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8000
# Notebook 7: figures of the nb6 regression (k = 15; d4, d6, d9), incl. ungated beta-heatmap and similarity versions.
# Executes code/7_cnmf_module_visualization.ipynb with nbconvert; outputs and the executed copy go to <output tree>/7_cnmf_module_visualization_15_d4d6d9_ungated/.
# Submit from the repository root, through slurm/submit_pipeline.sh or directly: sbatch [--account=...] [--partition=...] slurm/notebooks/submit_7_cnmf_module_visualization.sh
# (settings: slurm/config.sh).
set -euo pipefail

BASE=${SLURM_SUBMIT_DIR:-$(pwd)}                      # the repository root
[ -f "${BASE}/slurm/config.sh" ] || { echo "submit from the repository root (no slurm/config.sh in ${BASE})" >&2; exit 1; }
source "${BASE}/slurm/config.sh"
source "${CONDA_SH}" && conda activate "${CONDA_ENV}"

NB_IN=${BASE}/code/7_cnmf_module_visualization.ipynb
NB_OUT_DIR=$(python "${BASE}/code/sc_paths.py" --get output_notebooks)/7_cnmf_module_visualization_15_d4d6d9_ungated
NB_OUT_NAME=7_cnmf_module_visualization.executed.ipynb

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
