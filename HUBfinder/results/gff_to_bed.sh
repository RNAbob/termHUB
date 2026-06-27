#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=12             # Number of CPUs per task (matches --n-jobs 8, max 16 per job)
#############################################

# Source conda initialization script from correct path
source /home/software/conda/miniconda3/etc/profile.d/conda.sh

# Activate your conda environment
conda activate rnaenv

# Confirm which python and RNA module path (for debugging)
python -c "import sys; import RNA; print('Python:', sys.executable); print('RNA:', RNA.__file__)"

module load bedtools

# Use absolute paths
INPUT_DIR="../../Data_reference_files"

# Loop through specific file types
for file in "$INPUT_DIR"/*.gff; do
    if [ -f "$file" ]; then
        echo "Processing: $file"

        # get name
        bac_name=$(basename "$file" .gff)

        # Chain with pipes where possible
        awk -F'\t' '$3 == "CDS"' "$file" | \
            awk -F'\t' -v OFS="\t" '{print $1, $4-1, $5, ".", ".", $7}' | \
            bedtools sort -i stdin > "$bac_name"_genes.sorted.bed

        # Create stop codon windows
        awk -F'\t' 'BEGIN{OFS="\t"} \
            $6=="+" {print $1, $3-1, $3+200, $4, ".", $6} \
            $6=="-" {start=$2-200; if(start<0) start=0; print $1, start, $2+1, $4, ".", $6}' \
            "${bac_name}_genes.sorted.bed" | \
            bedtools sort -i stdin > "$bac_name"_gene_stops_200.sorted.bed

        # Subtract genes from windows
        bedtools subtract -a "$bac_name"_gene_stops_200.sorted.bed -b "$bac_name"_genes.sorted.bed -s | \
            bedtools sort -i stdin > "$bac_name"_gene_stops_200_nogene.sorted.bed
    fi

done
echo "Processing complete!"

