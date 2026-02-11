# SASI: Stability-Aware Signature Identifier

This repository contains the analysis code for the manuscript:

**"SASI: Stability-Aware Signature Identifier for robust stage-associated program discovery in human liver fibrosis snRNA-seq"**

## Overview
SASI is a donor-aware resampling framework that identifies reproducible stage-associated transcriptional programs from high-heterogeneity single-nucleus RNA-seq cohorts.

## Data availability
- Discovery dataset: GEO GSE256398 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256398)
- Validation dataset: GEO GSE202379 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi)

## Repository structure
- `scripts/` : Reusable Python scripts.
  - `processing.py` : preprocessing utilities (QC, normalization, helper functions).
- `notebooks/` : Jupyter notebooks for reproducing the main analyses and figures.
  - `01_analysis.ipynb` : Cell-type annotation of the full dataset, refinement of HSC annotations, and extraction of the HSC subset for downstream analyses.
  - `02_DPT.ipynb` : HSC subset re-analysis and diffusion pseudotime modeling.
  - `03_SASI.ipynb` : SASI scoring, stability evaluation, and SASI-Index construction.

- `R/` : R scripts for statistical analysis and figure polishing.
  - `R_analysis.R` : statistical tests and publication-ready plots.
- `env/` : Environment specification files for reproducibility.

## Reproducibility
### 1. Environment
Python: 3.11  
Main packages: scanpy, anndata, numpy, pandas, scipy, pygam, matplotlib
R version: 4.5.0

Install with:
```bash
conda env create -f env/environment.yml
conda activate sasi