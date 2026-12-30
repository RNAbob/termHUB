# README: termhub repository

This repository contains custom code and files associated with the manuscript "The defining features of intrinsic transcription terminators". For additional information please see the Methods section.

Running the notebooks in mutation_analysis, decision_tree_models, and HUBfinder/mapping_results (without making additional modifications) will depend on the files in Data_reference_files and require that the file structure be maintained, so please clone the entire repository.

Additional requests can be made to the corresponding author, Dr. Gene-Wei Li (gwli@mit).

## Data_reference_files

Directory containing data files required to run notebooks and scripts in this repository.

- Bsu_A_200_terms_all.txt, Bsu_NF_200_terms_all.txt, Bsu_NF_200_muts_1.txt, Bsu_NF_200_muts_2.txt, Bsu_A_bead.txt, Bsu_A_released.txt, and Bsu_A_total.txt: .wig-style (chrom_name, position, read count) files of 3'-end read counts for endogenous (term) and mutant (mut) terminator template libraries transcribed by B. subtilis RNAP.
- endogenous_terminator_templates.fasta: sequences of all endogenous terminator templates, each as a separate fasta entry.
- GC_RU_combinations.xlsx and single_mutants.xlsx: sequences and information for mutant terminators.
- Cc_Rend_3f.wig and Cc_Rend_3r.wig: .wig (position, normalized read counts) files of 3'-end mapped reads from Rend seq in C. crescentus (PMID: 29606352).
- cc_rend_peaks.bed: 3'-end mapped peaks from Rend seq in C. crescentus.
- caulo_genes.sorted.bed and caulo_gene_stops_200_nogene.sorted.bed: .bed format files of gene and after gene (no overlap with genes) regions in C. crescentus.
- hu_thresh_preds.bed and hub_thresh_preds.bed: .bed format (chrom_name, start, end, col_4, col_5, strand) files of C. crescentus terminator predictions in regions passing Rend seq peak-calling read density cut-off for HUtermfinder and HUBtermfinder.
- hu_cc_distances_rend.bed and hub_cc_distances_rend.bed: modified .bed format ((chrom_name, start, end, col_4, col_5, strand) for prediction, (chrom_name, start, end, col_4, col_5, strand) for nearest peak, distance between prediction and peak) of predictions and nearest neighbor peak.
- cc_plus_hub.bedgraph and cc_minus_hub.bedgraph: bedgraph format files of predicted TE at every site in C. crescentus genome.
- Bsu_Eco_endo_library.xlsx: table of terminator ID (used in template .fasta), upstream gene name, and template sequence for endogenous terminators.
- WT_3end-f,-r.wig and 4exo_3end-f,-r.wig: 3'-end mapped read counts for WT and 4exo B. subtilis (from PMID:39883015)

## mutation_analysis

Directory containing notebooks and functions for analysis of termination sites and terminator function from 3'-end sequencing data. Additionally, notebooks and functions for analysis of barcode effects and modeling the impact of bead retained RNA on TE measurements are included here.

## decision_tree_models

Directory of notebooks, python and shell scripts for feature extraction and decision tree model training and evaluation. See README file in directory for more information.

## HUBfinder

Directory of notebooks, python and shell scripts for genome-wide prediction of intrinsic terminators with HUBtermfinder and evaluation of predictions - including precision-recall analysis. See README file in directory for more information.

## Development & Testing
- **Developed on**: macOS (locally)
- **Tested on**: CentOS/RHEL 7 (cluster)
- **Compatible with**: macOS (Tahoe 26.5.1), Linux (x86_64, ARM64)

## Installation

### Requirements

This software requires:
- Python 3.11
- Conda or Miniconda
- other dependencies collected in .yml files

### Clone the repository

```bash
git clone https://github.com/RNAbob/termHUB.git
cd termHUB
```

### Python dependencies

Dependencies for jupyter notebooks are compiled in notebook_environment.yml. Dependencies for terminator feature extraction and HUBfinder predictions are compiled in environment.yml.

### Build rnaenv

```bash
conda install -c conda-forge mamba -y
conda config --set channel_priority strict
mamba env create -f environment.yml
```
This environment will be activated within shell scripts.

### Running the Notebooks

```bash
conda env create -f notebook_environment.yml
conda activate rna_env_notebook
jupyter notebook
```