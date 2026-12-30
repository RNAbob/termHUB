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

srun --ntasks 1 python pr_threshold_sweep_v2.py \
    --plus_TE ../../Data_reference_files/cc_plus_hub.bedgraph.gz \
    --minus_TE ../../Data_reference_files/cc_minus_hub.bedgraph.gz \
    --thresh_regions ../../Data_reference_files/cc_thresh_regions_rend.bed \
    --tp_bed ../../Data_reference_files/cc_rend_peaks.bed \
    --window_size_TE 4 \
    --csv_name cc_thresh_sweep_HUB \




