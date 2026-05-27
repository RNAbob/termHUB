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

srun --ntasks 1 python term_finder_wrap.py \
    --fasta genome.fna \
    --window_size 70 \
    --upstream 11 \
    --step 1 \
    --n_jobs 12 \
    --output-dir ~/data/termhub/HUBfinder/results \
    --fold \
    --window_size_TE 4 \
    --threshold 0.4 \
    --model term_model_boost.pkl \
    --strand minus \
    --label hub  




