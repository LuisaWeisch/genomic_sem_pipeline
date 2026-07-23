# Genomic SEM Pipeline

A reproducible pipeline for investigating shared genetic architecture between complex traits using LD Score Regression (LDSC) and Genomic Structural Equation Modeling (Genomic SEM).

## Overview

This pipeline automates the processing of GWAS summary statistics, including:

- GWAS summary statistics validation
- Quality control and harmonization
- LDSC munging
- SNP heritability estimation
- Genetic correlation analysis
- Genomic SEM model fitting
- Model comparison
- Visualization and reporting

## Example application

The pipeline is initially developed to investigate shared genetic architecture between:

- Migraine with aura
- Migraine without aura
- Ischemic stroke

using European ancestry GWAS summary statistics form following Papers:


## Workflow

GWAS summary statistics  
→ QC  
→ LDSC  
→ Genetic covariance estimation  
→ Genomic SEM  
→ Model comparison  
→ Reports and figures