# TCGA-BRCA Cell-Cycle and Survival Analysis

**Researcher:** Amurtha Dasari
**Programme:** MSc Bioinformatics with Advanced Practice
**Institution:** Teesside University

## Project title
Investigation of Cell Cycle-Related Gene Expression
and Prognostic Significance Across Breast Cancer
Molecular Subtypes.

## Overview
This project uses TCGA-BRCA RNA-seq data and
R/Bioconductor to investigate cell-cycle-related
gene expression across breast cancer subtypes.

## Methods
- RNA-seq preprocessing and quality control
- TMM normalisation
- Principal component analysis (PCA)
- limma-voom differential expression
- Gene Ontology and KEGG enrichment
- Kaplan-Meier survival analysis
- Corrected Cox proportional hazards regression
- Statistical diagnostics
- Leave-one-out sensitivity analysis
- Computational validation

## Research summary
The analysis examined 584 primary tumour samples.
Corrected gene-specific Cox regression models
included 562 patients and 63 observed deaths.

The six investigated genes were:
- CCNE1
- CDC20
- AURKB
- PLK1
- FOXM1
- HJURP

No gene showed an FDR-significant overall-survival
association in the corrected Cox models.

## Repository contents
- scripts/: R and R Markdown analysis scripts
- figures/: Final scientific figures
- tables/: Aggregate research result tables
- validation/: Statistical validation outputs
- docs/: Project documentation

## Data availability
Source data should be accessed through authorised
TCGA/GDC channels. Raw patient-level data and
clinical source files are not included here.

## Reproducibility
R scripts document the analytical workflow.
Local input paths and software dependencies
may need adjustment before reproduction.
Independent end-to-end reproduction has not
yet been verified.

## Important
These findings are exploratory research results.
They do not establish clinical or prognostic utility.
