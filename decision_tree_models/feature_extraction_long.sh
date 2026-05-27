#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=12             # Number of CPUs per task (matches --n-jobs)
#SBATCH --mail-type=END           # Type of email notification- BEGIN,END,FAIL,ALL. Equivalent to the -m option in SGE 
#SBATCH --mail-user=rabatt@mit.edu            # Email to which notifications will be sent. Equivalent to the -M option in SGE. You must replace [] with your email address.
#############################################

# Source conda initialization script from correct path
source /home/software/conda/miniconda3/etc/profile.d/conda.sh

# Activate your conda environment
conda activate rnaenv

# Confirm which python and RNA module path (for debugging)
python -c "import sys; import RNA; print('Python:', sys.executable); print('RNA:', RNA.__file__)"

srun --ntasks 1 python model_data_extractor.py \
    --csv model_sequence_data.csv \
    --encode_window_size 60 \
    --window-size 70 \
    --n-jobs 12 \
    --stem_length \
    --stem_base_seq \
    --output model_feature_data.csv  






