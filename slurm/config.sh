# slurm/config.sh — site settings for the Slurm scripts (sourced by every script in slurm/; submit from the repository
# root). Edit the defaults here, or put your values in slurm/config.local.sh (not tracked, sourced at the end). The
# defaults apply only to variables not already set in the environment; config.local.sh overrides both.

REPO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

# ── software ─────────────────────────────────────────────────────────────────────────────────────────────────────────
: "${CONDA_SH:=${HOME}/miniforge3/etc/profile.d/conda.sh}"   # conda's shell hook
: "${CONDA_ENV:=sc_env_310}"                                  # the environment of environment.yml
: "${JUPYTER_KERNEL:=python3}"                                # kernel the notebooks run in (python3 = the env's own)

# ── inputs and outputs (code/conf/nb_paths.yaml reads these) ─────────────────────────────────────────────────────────
: "${SF3B1_DATA:=${REPO_DIR}}"                    # holds output/ (cyto: counts, guide calls, mapping stats) + metadata/
: "${SF3B1_CNMF:=${REPO_DIR}/cnmf}"               # holds cnmf_module_analysis_d4d6d9/cnmf/ (the cNMF factorization)
: "${SF3B1_GMT:=${REPO_DIR}/gmt}"                 # gene-set libraries (.gmt) + GO / Reactome hierarchy files
: "${SF3B1_OUT:=${REPO_DIR}/output_notebooks}"    # output tree of a run (notebooks, figures, tables); never overwritten
: "${SF3B1_FONT_DIR:=}"                           # optional: folder of Helvetica*.ttf / Arial*.ttf for the figures

# ── Slurm ────────────────────────────────────────────────────────────────────────────────────────────────────────────
: "${SLURM_ACCOUNT:=}"            # --account (empty: your default account)
: "${SLURM_PART_SHORT:=}"         # partition for jobs up to 4 h  (empty: the cluster's default)
: "${SLURM_PART_LONG:=}"          # partition for jobs up to 24 h (empty: the cluster's default)
: "${SLURM_CONSTRAINT:=}"         # node feature = ONE CPU type, needed for bit-identical re-runs (see README)

[ -f "${REPO_DIR}/slurm/config.local.sh" ] && . "${REPO_DIR}/slurm/config.local.sh"

export SF3B1_DATA SF3B1_CNMF SF3B1_GMT SF3B1_OUT SF3B1_FONT_DIR
export PYTHONHASHSEED=0           # fixed str-hash seed: set / dict iteration order identical between runs
export SOURCE_DATE_EPOCH=0        # matplotlib stamps this instead of "now" into PDFs: byte-identical figures
[ -n "${SLURM_ACCOUNT}" ] && export SBATCH_ACCOUNT=${SLURM_ACCOUNT}        # read by every sbatch call
[ -n "${SLURM_CONSTRAINT}" ] && export SBATCH_CONSTRAINT=${SLURM_CONSTRAINT}
PART_SHORT=${SLURM_PART_SHORT:+--partition=${SLURM_PART_SHORT}}
PART_LONG=${SLURM_PART_LONG:+--partition=${SLURM_PART_LONG}}
CONDA=". ${CONDA_SH} && conda activate ${CONDA_ENV} && cd ${REPO_DIR}"   # job preamble (--wrap jobs run in sh: ".", not "source")
mkdir -p "${REPO_DIR}/output"     # Slurm logs (output/slurm_*), next to the cyto outputs
