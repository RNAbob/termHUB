#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=1             # Number of CPUs per task (matches --n-jobs)
#############################################
# map predictions to regions that pass peak calling threshold

module load bedtools

INPUT_DIR="../../Data_reference_files"

# Loop through specific file types
for file in "$INPUT_DIR"/*_preds.bed; do
    if [ -f "$file" ]; then
        echo "Processing: $file"

        # get name
        pred_name=$(basename "$file" _preds.bed)

        # Merge + strand
        bedtools merge -i <(grep -w '+' thresh_regions.bed) > thresh_plus.bed

        # Merge - strand
        bedtools merge -i <(grep -w '-' thresh_regions.bed) > thresh_minus.bed

        # Add strand back and combine
        awk '{print $1, $2, $3, ".", ".", "+"}' OFS='\t' thresh_plus.bed > thresh_with_strand.bed
        awk '{print $1, $2, $3, ".", ".", "-"}' OFS='\t' thresh_minus.bed >> thresh_with_strand.bed

        # Sort result
        bedtools sort -i thresh_with_strand.bed > thresh_regions.merged.bed

        # map hub predictions to threshold regions
        bedtools map -a thresh_regions.merged.bed -b "$file" -c 1,3,4 -o count,collapse,collapse -s > "$pred_name"_thresh_counts.bed

    fi

done
echo "Processing complete!"