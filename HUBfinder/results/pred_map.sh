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

# Set variables
OUTPUT_DIR="../HUBfinder/mapping_results"

for gene_bed in *_genes.sorted.bed; do
    bac_name=$(basename "$gene_bed" _genes.sorted.bed)
    ds_bed="${bac_name}_gene_stops_200_nogene.sorted.bed"
    
    echo "Processing: $bac_name"
    
    # Make stranded .bed of predictions
    # hub
    awk -v OFS="\t" '{print $1, $2, $3, ".", $4, "+"}' combined_plus_hub.preds.bedgraph > "${bac_name}_hub_preds.bed"
    awk -v OFS="\t" '{print $1, $2, $3, ".", $4, "-"}' combined_minus_hub.preds.bedgraph >> "${bac_name}_hub_preds.bed"
    
    # Sort the combined file
    bedtools sort -i "${bac_name}_hub_preds.bed" > "${bac_name}_hub_preds.sorted.bed"
    
    # no bub
    awk -v OFS="\t" '{print $1, $2, $3, ".", $4, "+"}' combined_plus_nobub.preds.bedgraph > "${bac_name}_nobub_preds.bed"
    awk -v OFS="\t" '{print $1, $2, $3, ".", $4, "-"}' combined_minus_nobub.preds.bedgraph >> "${bac_name}_nobub_preds.bed"
    
    # Sort the combined file
    bedtools sort -i "${bac_name}_nobub_preds.bed" > "${bac_name}_nobub_preds.sorted.bed"
    
    # Map to gene and ds regions
    # genes (count)
    bedtools map -a "$gene_bed" -b "${bac_name}_hub_preds.sorted.bed" -c 4 -o count -s > "$OUTPUT_DIR/${bac_name}_genes_count_hub.bed"
    bedtools map -a "$gene_bed" -b "${bac_name}_nobub_preds.sorted.bed" -c 4 -o count -s > "$OUTPUT_DIR/${bac_name}_genes_count_nobub.bed"
    
    # 200 bp downstream of stop codon
    bedtools map -a "$ds_bed" -b "${bac_name}_hub_preds.sorted.bed" -c 4 -o count -s > "$OUTPUT_DIR/${bac_name}_after_genes_count_hub.bed"
    bedtools map -a "$ds_bed" -b "${bac_name}_nobub_preds.sorted.bed" -c 4 -o count -s > "$OUTPUT_DIR/${bac_name}_after_genes_count_nobub.bed"
    
    echo "Completed: $bac_name"
done