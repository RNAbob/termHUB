# Building a decision tree model to predict termination efficiency from sequence
## Step 1: Feature extraction
- Use the model_sequence_selection.ipynb notebook to curate selection of termination sites and their associated sequence and site-specific TE to use for feature extraction.
- use build_rnaenv.sh and environment.yml to build a conda environment with dependencies for feature extraction python script (if environment has not been built yet).
- .csv of sequences and TEs is --csv input for feature_extraction_long.sh script for running model_data_extractor.py. window-size is the size of the upstream window including the termination site used for prediction of hairpin fold. encode_window_size determines the amount of sequence data extracted. Setting encode_window_size to 60 extracts the sequence -41 to +19 relative to termination site. It is recommended to run model_data_extractor.py on a cluster with the slurm command:

```bash
sbatch feature_extraction_long.sh
```

- Recommended parameters for feature extraction are pre-set in feature_extraction_long.sh
- Feature extraction should take 10 - 20 minutes on cluster, but will depend on the number of sequences in the input file.

## Step 2: Model training and evaluation
Use the decision_tree_model.ipynb notebook with extracted features to build different decision tree predictors of TE and evaluate their performance.
- demo data for all notebooks and shell scripts are located either in this directory or in Data_reference_files. If custom inputs are being used, path names must be changed accordingly.