#!/bin/bash
#SBATCH --job-name=d9old_validation_nb
#SBATCH --output=output/slurm_d9old_validation_nb_%j.out
#SBATCH --error=output/slurm_d9old_validation_nb_%j.err
#SBATCH --time=11:59:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8000
# Notebook 8: the held-out d9 replicate (d9old) projected onto the programs, regressed as in nb6 and compared with d9.
# Executes code/8_d9old_validation.ipynb with nbconvert; outputs and the executed copy go to <output tree>/8_d9old_validation/.
# Submit from the repository root, through slurm/submit_pipeline.sh or directly: sbatch [--account=...] [--partition=...] slurm/notebooks/submit_8_d9old_validation.sh
# (settings: slurm/config.sh).
set -euo pipefail

BASE=${SLURM_SUBMIT_DIR:-$(pwd)}                      # the repository root
[ -f "${BASE}/slurm/config.sh" ] || { echo "submit from the repository root (no slurm/config.sh in ${BASE})" >&2; exit 1; }
source "${BASE}/slurm/config.sh"
source "${CONDA_SH}" && conda activate "${CONDA_ENV}"

NB_IN=${BASE}/code/8_d9old_validation.ipynb
NB_OUT_DIR=$(python "${BASE}/code/sc_paths.py" --get output_notebooks)/8_d9old_validation
NB_OUT_NAME=8_d9old_validation.executed.ipynb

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
