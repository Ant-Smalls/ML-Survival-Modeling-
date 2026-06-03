# Regularized Cox Proportional Hazards Modeling for Survival Prediction in Early-Stage LIHC

This repository contains the machine learning pipeline and data preprocessing workflows developed for predicting overall survival in early-stage Liver Hepatocellular Carcinoma (LIHC) patients using multi-omics data. This project was completed as part of the **MEIN40330 - AI in Personalized Medicine** module at University College Dublin.

---

## Project Overview

The objective of this project is to integrate transcriptomic (mRNA expression) and genomic (mutational) profiles with clinical parameters to identify robust prognostic signatures in early-stage LIHC. 

To eliminate confounding biases introduced by advanced disease progression and varying treatment modalities, the analysis is strictly restricted to **AJCC Stage I and Stage II** samples.

---

## Data Source & Preprocessing

The pipeline utilizes the **LIHC TCGA PanCancer Atlas (2018)** dataset curated via cBioPortal. 

### Preprocessing Pipelines:
* **Transcriptomic Data (mRNA-Seq):** Imputed missing values (`NA` set to 0), excluded non-existent or duplicate gene entries using HUGO symbols, and transposed the matrix to mirror sample-by-feature dimensions.
* **Genomic Data (Mutations):** Converted raw variant calls into a binary matrix format representing mutated ($1$) versus wild-type ($0$) states across all samples.
* **Clinical Data Alignment:** Filtered the cohort to exclude zero or negative overall survival times (`OS_MONTHS`) and isolated early-stage pathological statuses (Stage I & Stage II).

---

## Modeling Strategy

The workflow evaluates prognostic capabilities through regularized survival models built via `glmnet`. Feature optimization consists of a two-step grid search optimized against the model **Concordance Index (C-index)**:

1.  **Alpha Scan:** Cross-validated selection (`cva.glmnet`) optimizing the elastic net mixing parameter ($\alpha$) to balance Lasso ($L_1$) and Ridge ($L_2$) penalties.
2.  **Lambda Scan:** Cross-validated penalty severity optimization (`cv.glmnet`) utilizing the discovered optimal $\alpha$.

---

## Pipeline Structure & Code Implementation

The codebase is organized into two primary analytical phases within the R Markdown architecture:

### 1. Transcriptomics Pipeline
* **Feature Selection:** Evaluates elastic net penalties. The final predictive performance was optimized using $\alpha = 0.9$ (prioritizing Lasso feature sparsity) and a penalization parameter of $\lambda = 0.08$, generating a model C-index of 0.64.
* **Downstream Validation:** Applies unpenalized Cox proportional hazards regression to extract key individual hazards and filters top prognostic genes (such as *LARS*, *PRDM14*, *SCN2B*, *LOC643387*, and *RETN*).
* **Pathway Analysis:** Infers downstream biological pathway activities utilizing **Progeny** across 14 distinct functional sets. Feature selection uses pure Lasso ($\alpha = 1$, $\lambda = 0.046$) to isolate major pathways like TGF$\beta$ and Hypoxia.
* **Stratification:** Implements an automated optimal cutpoint detection function utilizing log-rank tests to partition continuous expression/activity values into high and low survival risk groups.

### 2. Genomic Mutational Pipeline
* **Feature Selection:** Conducts regularized modeling across the sparse mutational space. Optimization selected a Ridge-dominant penalty ($\alpha = 0.1$, $\lambda = 0.03$), yielding a model C-index of 0.61.
* **Frequency Filtering:** Filters selected variants to isolate stable genomic footprints appearing in $\ge 5\%$ of the filtered cohort (unveiling markers such as *ARID1A*, *DOCK2*, *DNAH8*, and *MUC17*).
* **Landscape Analysis:** Leverages `maftools` to evaluate general tumor heterogeneity indices, summarize variant classifications, map landscape interactions via Fisher's Exact tests (identifying the mutual exclusivity of *TP53* and *CTNNB1*), and execute dual-gene co-occurrence survival groupings (*TP53* + *TTN*).

---

## Repository Structure

```text
├── 23225831_mini_ml_project.Rmd   # Primary R Markdown pipeline executing data workflows and figures
├── 23225831_ml_mini_project.pdf   # Project report detailing formal results
└── README.md                      # Repository documentation
```

## Dependencies & Setup

Ensure the following R packages and BioConductor dependencies are installed before executing the script:

### CRAN Packages
```R
install.packages(c("survival", "survminer", "dplyr", "tibble", "readr", "tidyr", "stringr", "pheatmap", "parallel", "doParallel", "glmnet", "glmnetUtils", "penalized", "glmpath"))
```

### Bioconductor Packages 
```R
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("progeny", "maftools", "GenomicFeatures", "AnnotationDbi"))
```
