#!/bin/bash
#SBATCH --job-name=cyto_gex_d9_old
#SBATCH --output=./output/%j.out
#SBATCH --error=./output/%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem-per-cpu=8G
# Upstream step (cyto, Arc Institute): FASTQs in ./data/ -> ./output/gex_d9_old/. Submit from the repository root:
# sbatch [--account=...] [--partition=...] slurm/cyto/cyto_gex_d9_old.sh

export PATH="$HOME/.local/bin:$PATH"

echo "cyto workflow started."

cyto workflow gex  \
    -c ./metadata/gene_probes_v1.txt \
    -w ./metadata/737K-fixed-rna-profiling.txt \
    -o ./output/gex_d9_old \
    --geometry "[barcode][umi:12] | [gex]" \
    -T64 ./data/MG_GEX_D9_old_SF3B1_S1_L001_R1_001.fastq.gz ./data/MG_GEX_D9_old_SF3B1_S1_L001_R2_001.fastq.gz

echo "cyto workflow ended."
