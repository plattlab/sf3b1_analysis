#!/bin/bash
#SBATCH --job-name=cyto_crispr_d9_old_truncated
#SBATCH --output=./output/%j.out
#SBATCH --error=./output/%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem-per-cpu=8G
# Upstream step (cyto, Arc Institute): FASTQs in ./data/ -> ./output/crispr_d9_old/. Submit from the repository root:
# sbatch [--account=...] [--partition=...] slurm/cyto/cyto_crispr_d9_old.sh

export PATH="$HOME/.local/bin:$PATH"

echo "cyto workflow started."

cyto workflow crispr  \
    -c ./metadata/guide_library_truncated_anchor_truncated.txt \
    -w ./metadata/737K-fixed-rna-profiling.txt \
    -o ./output/crispr_d9_old \
    -T64 \
    --geometry "[barcode][umi:12] | [:23][anchor][protospacer]" \
    --remap-window 3 \
    ./data/MG_CRISPR_D9_old_SF3B1_S1_L001_R1_001.fastq.gz ./data/MG_CRISPR_D9_old_SF3B1_S1_L001_R2_001.fastq.gz
echo "cyto workflow ended."
