# Computational environments

This study used R and Python for distinct analytical components. Environment
records are kept separately to avoid implying that all analyses were performed
in a single software environment.

## 1. Bulk transcriptomic and prognostic analyses

The bulk GSE39582 and TCGA-COAD analyses were performed in R 4.4.2.

This includes:

- source-data audit and harmonisation;
- IL-17-family and primary survival analyses;
- multivariable clinical analyses;
- molecular/genomic sensitivity analyses;
- prognostic-model validation and exploratory nomogram analyses.

The retained R environment is documented in:

    R_sessionInfo.txt

The individual R analysis scripts also generate analysis-specific session
information and manifests when executed.

## 2. DepMap cell-line analysis

The DepMap Public 26Q1 colon adenocarcinoma cell-line analysis was performed
in R 4.4.2.

The final DepMap script records session information in its generated
RUN_MANIFEST.txt. The general retained R environment is also documented in:

    R_sessionInfo.txt

## 3. Single-cell Python workflow

Two Python environments were used for different stages of the single-cell
workflow.

### 3.1 Scanpy preprocessing and descriptive UMAP generation

Python 3.11.7 was used on the laboratory Windows workstation.

The exact environment used for Scanpy preprocessing is documented in:

    requirements_scanpy_preprocessing.txt

Key versions include:

    scanpy==1.11.4
    anndata==0.12.2
    h5py==3.13.0
    numpy==1.26.4
    pandas==2.2.2
    scipy==1.13.1
    matplotlib==3.8.0
    openpyxl==3.1.2

This environment was used by new_singlecell2.py to generate the processed
AnnData object and UMAP representation used for descriptive visualisation.

### 3.2 Donor-aware inferential analyses

Python 3.11.15 was used for the donor-aware statistical analyses.

The retained package versions are documented in:

    requirements_donor_aware.txt

These analyses operated directly on the complete deposited count matrix,
treated the patient as the biological replicate, and did not depend on Scanpy
or the UMAP representation.

### 3.3 Publication figure generation

The publication-figure workflow combines:

- the processed AnnData object for descriptive UMAP/cell-level panels; and
- donor-aware result tables for patient-level inferential panels.

Accordingly, the figure-generation scripts depend on packages represented
across the documented single-cell environments. No inferential result is
calculated from the UMAP representation.

## 4. Python requirements index

The top-level Python requirements index is:

    requirements.txt

It points to the two stage-specific Python requirement files rather than
combining packages from computational environments that were used on
different systems.

Further Python provenance is recorded in:

    python_environment.txt
