#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=1             # Number of CPUs per task (matches --n-jobs)
#############################################

# Activate your conda environment
conda activate rnaenv

# Inputs:
INPUT_DIR=../../Data_reference_files
GENES="$INPUT_DIR/caulo_genes_sorted.bed"
AFTER_GENES="$INPUT_DIR/caulo_gene_stops_200_nogene_sorted.bed"

# shuffle genomes
python gc_shuffle_regions.py caulo.fasta \
        --bed "$GENES" "$AFTER_GENES" \
        --labels genes_shuffled gene_stops_shuffled --mode dinuc --seed 42