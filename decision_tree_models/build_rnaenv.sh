#!/bin/bash
#SBATCH -N 1                      # Number of nodes. You must always set -N 1 unless you receive special instruction from the system admin
#SBATCH -n 1                     # Number of tasks. Don't specify more than 16 unless approved by the system admin
#SBATCH --cpus-per-task=1             # Number of CPUs per task 
#############################################

conda install -c conda-forge mamba -y
conda config --set channel_priority strict
mamba env create -f environment.yml