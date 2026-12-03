#!/usr/bin/env bash
# submit_supp_tables.sh — Supplementary Tables 3-5 (one light job; reads nb6's outputs and the cNMF gene scores):
#   ST3  cNMF gene scores W of the 15 programs                        supplementary_tables/ST3_W/         "Supp Table 3.xlsx"
#   ST4  gene-set enrichment of the programs (the program annotation)  supplementary_tables/ST4_program_annotation/
#   ST5  per-variant program usage effects beta (with 95 % CI, df)     supplementary_tables/ST5_H/
# Each folder holds the .xlsx and one TSV per sheet. Refused when any of the three folders exists.
#
#   bash slurm/submit_supp_tables.sh       [AFTER_OK=<id:id..>]
set -euo pipefail
cd "$(dirname "$0")/.."
source slurm/config.sh
for O in ST3_W ST4_program_annotation ST5_H; do
  [ -e "${SF3B1_OUT}/supplementary_tables/${O}" ] && { echo "refusing: ${SF3B1_OUT}/supplementary_tables/${O} exists" >&2; exit 1; }
done
C="python code/figures/supp_table_W_H.py && python code/figures/supp_table_program_annotation.py"
J=$(sbatch --parsable ${PART_SHORT} ${AFTER_OK:+--dependency=afterok:${AFTER_OK}} --job-name=supp_tables \
      --cpus-per-task=1 --mem-per-cpu=8000 --time=00:30:00 \
      --output=output/slurm_supp_tables_%j.out --error=output/slurm_supp_tables_%j.err \
      --wrap="${CONDA} && ${C} && echo ALL_DONE")
echo "-> ${SF3B1_OUT}/supplementary_tables/{ST3_W,ST4_program_annotation,ST5_H}"
echo "Submitted supplementary tables job: ${J}"
