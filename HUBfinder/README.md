# Using HUBfinder to predict intrinsic terminators in bacterial genomes

## Predicting terminators
- Use term_finder_plus.sh and term_finder_minus.sh to run HUBfinder on the plus and minus strand on all chromosomes/plasmids of a given bacterial genome. These shell scripts use term_finder.py and its wrapper script term_finder_wrap.py. Setting up the conda environment rnaenv (see README in decision_tree_models) is required to run.
- It is recommended to run term_finder_wrap.py on a cluster with the slurm commands sbatch term_finder_plus.sh and term_finder_minus.sh.
- .pkl files of HU and HUB decision tree TE prediction models are included.
- HUBfinder outputs .bedgraphs of predicted terminator strength at every site in the genome and .beds of the location and total TE of predicted terminators. These files are output to the results folder in this directory.

## Evaluation
- Use gff_to_bed.sh to convert a .gff of gene annotations from your chosen genome into .beds of gene and after gene regions.
- Use pred_map.sh to map predictions to gene or after gene regions. Output will be in the mapping_results directory.
- Use the terminator_mapping_analysis.ipynb notebook to calculate prediction rates for gene and after gene regions.

## Rend seq peak evaluation
- Use the prediction_3end_compare.ipynb notebook, prediciton_peak_nearest_neighbor.sh shell script, and provided files from C. crescentus (in Data_reference_files) to find nearest neighbor Rend seq 3'-end mapped peaks for all predictions.
- In conjunction with the notebook, the prediction_threshold_mapping.sh shell script filters predictions for hits in regions passing Rend seq peak calling thresholds.