#!/bin/bash
#SBATCH --job-name=cnmf_module_analysis_nb
#SBATCH --output=output/slurm_cnmf_module_analysis_nb_%j.out
#SBATCH --error=output/slurm_cnmf_module_analysis_nb_%j.err
#SBATCH --time=11:59:00
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=8000
# Notebook 6: cNMF module analysis (regression + annotation + enrichment).
# Reads the d4d6d9 cNMF consensus (cnmf_module_analysis_d4d6d9/cnmf, k=15,
# dt=0.35) and writes to output_notebooks/6_cnmf_module_analysis_d4d6d9_15/
# (the notebook sets that OUTPUT_ROOT internally). This wrapper only places the
# executed notebook copy alongside those results.
# Executes code/6_cnmf_module_analysis_cov.ipynb with nbconvert; outputs and the executed copy go to <output tree>/6_cnmf_module_analysis_d4d6d9_15/.
# Submit from the repository root, through slurm/submit_pipeline.sh or directly: sbatch [--account=...] [--partition=...] slurm/notebooks/submit_6_cnmf_module_analysis.sh
# (settings: slurm/config.sh).
set -euo pipefail

BASE=${SLURM_SUBMIT_DIR:-$(pwd)}                      # the repository root
[ -f "${BASE}/slurm/config.sh" ] || { echo "submit from the repository root (no slurm/config.sh in ${BASE})" >&2; exit 1; }
source "${BASE}/slurm/config.sh"
source "${CONDA_SH}" && conda activate "${CONDA_ENV}"

NB_IN=${BASE}/code/6_cnmf_module_analysis_cov.ipynb
NB_OUT_DIR=$(python "${BASE}/code/sc_paths.py" --get output_notebooks)/6_cnmf_module_analysis_d4d6d9_15
NB_OUT_NAME=6_cnmf_module_analysis_cov.executed.ipynb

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
