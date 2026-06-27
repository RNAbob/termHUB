#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=1             # Number of CPUs per task (matches --n-jobs)
#############################################

# Find nearest neighbor peak for each predicted terminator.

module load bedtools

INPUT_DIR="../../Data_reference_files"

# Loop through specific file types
for file in "$INPUT_DIR"/*_thresh_preds.bed; do
    if [ -f "$file" ]; then
        echo "Processing: $file"

        # get name
        pred_name=$(basename "$file" _thresh_preds.bed)

        # map preds to peaks 
        bedtools closest \
        -a "$file" \
        -b "$INPUT_DIR"/cc_rend_peaks.bed \
        -s -D a > "$pred_name"_cc_distances_rend.bed
    fi
done
echo "Processing complete!"