# Accessory-genome-ML
Random Forest-based machine learning analysis of the Lactiplantibacillus pentosus accessory genome to classify strains according to ecological origin and identify discriminative gene clusters.

This repository contains the R scripts used for the machine learning analysis of the accessory genome of *Lactiplantibacillus pentosus*, as described in the manuscript "Genotypic and phenotypic characterization of the Lactiplantibacillus pentosus species reveals five phylogenetic clades, a core genome composed by a fourth of the putative genes and a habitat associated mobilome".

The analysis employs a Random Forest (RF) algorithm to classify *L. pentosus* genomes according to their ecological origin based on accessory gene presence/absence profiles. The workflow includes data preprocessing, model training and optimization, cross-validation, model evaluation, and identification of the most informative gene clusters contributing to genome classification.

## Main workflow

- **Data preprocessing:** preparation and filtering of accessory genome presence/absence data.
- **Model training:** Random Forest classification using the `randomForest` R package.
- **Model optimization:** selection of model parameters, including `mtry`, using cross-validation.
- **Model evaluation:** assessment of classification performance using independent test datasets.
- **Feature importance:** identification and ranking of discriminative accessory gene clusters.
- **Genome clustering:** hierarchical clustering based on the presence/absence profiles of the most informative gene clusters.

## Software requirements

The analysis was performed in R. The required packages and their versions are provided in the corresponding scripts and/or supplementary information.

## Reproducibility

The scripts are provided to facilitate transparency and reproducibility of the computational workflow described in the manuscript. Input datasets, parameter settings and random seeds should be specified as indicated in the scripts.

## Citation

If you use this code, please cite the original research article:

[Manuscript reference to be added upon publication.]
