# IL17RB in Colon Adenocarcinoma: Reproducibility Repository

This repository contains the analysis code, selected machine-readable results, publication figures, and supplementary materials supporting the study of **IL17RB as a prognostic biomarker and biological context marker in colon adenocarcinoma**.

The analysis integrates:

- bulk transcriptomic and survival analyses in **GSE39582** and **TCGA-COAD**;
- donor-aware single-cell RNA-seq analysis of **GSE178341**;
- descriptive **Human Protein Atlas (HPA)** immunohistochemistry;
- **DepMap Public 26Q1** colon adenocarcinoma cell-line analysis.

The principal inferential analysis uses continuous IL17RB expression. Categorical high/low groupings are used only for descriptive or sensitivity analyses where indicated. GSE39582 and TCGA-COAD are analysed separately; no merged cross-cohort expression matrix or cross-cohort batch correction is used.

---

## Repository structure

```text
IL17RB-colon-cancer/
│
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
│
├── code/
│   ├── bulk/
│   │   ├── 01_audit_and_harmonize_bulk_datasets.R
│   │   ├── 02_IL17_family_primary_survival.R
│   │   ├── 03_IL17RB_multivariable_clinical.R
│   │   ├── 04_IL17RB_molecular_genomic_confounding.R
│   │   └── 05_IL17RB_model_validation_nomogram.R
│   │
│   ├── single_cell/
│   │   ├── new_singlecell2.py
│   │   ├── 03_core_singlecell_reanalysis_fixed.py
│   │   ├── 04_continuous_IL17RB_module_analysis.py
│   │   └── 06_generate_all_singlecell_publication_figures.py
│   │
│   └── cell_line/
│       └── 01_DepMap26Q1_IL17RB_tuft_cellline.R
│
├── data/
│   ├── README.md
│   └── metadata/
│       ├── bulk_dataset_freeze_manifest.csv
│       ├── key_input_file_checksums.csv
│       ├── GSE39582_IL17_family_mapping.csv
│       ├── TCGA_IL17_family_mapping.csv
│       └── HPA_IL17RB_complete_IHC_extraction_v25.xlsx
│
├── external_annotations/
│   └── cms_labels_public_all.txt
│
├── results/
│   ├── bulk/
│   │   ├── 02_primary_survival/
│   │   ├── 03_clinical_adjustment/
│   │   ├── 04_molecular_context/
│   │   └── 05_model_validation/
│   ├── single_cell/
│   │   └── manifests/
│   └── DepMap/
│
├── figures/
│   ├── main/
│   └── supplementary/
│
├── supplementary/
│   ├── Supplementary_Tables_S1-S20.pdf
│   ├── Supplementary_Table_S21.docx
│   ├── Supplementary_Table_S22.docx
│   └── Supplementary_Table_S23.docx
│
└── environment/
    ├── R_sessionInfo.txt
    ├── python_environment.txt
    └── requirements.txt
```

---

## Data sources

Raw public-source datasets are **not redistributed in this repository**. See [`data/README.md`](data/README.md) for detailed acquisition and placement instructions.

### GSE39582

- Source: NCBI Gene Expression Omnibus
- Accession: **GSE39582**
- Platform: Affymetrix Human Genome U133 Plus 2.0 Array (GPL570)
- Role: principal bulk cohort with predefined Discovery and Validation subsets

The bulk preprocessing script expects:

```text
GSE39582/
├── GSE39582_series_matrix.csv
└── GPL570-tbl-1.txt
```

### TCGA-COAD

- Source: NCI Genomic Data Commons
- Project: **TCGA-COAD**
- Expression input: GDC STAR-Counts files
- Role: independent external cohort for survival-association, molecular-context, and model-structure analyses

The final bulk preprocessing workflow performs deterministic primary-tumour selection and retains the resulting harmonised patient-level cohort separately from GSE39582.

### GSE178341

- Source: NCBI Gene Expression Omnibus
- Accession: **GSE178341**
- Role: donor-aware single-cell RNA-seq localisation and epithelial-context analysis

Required deposited files:

```text
GSE178341_crc10x_full_c295v4_submit.h5
GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz
GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz
```

Uncompressed `.csv` versions of the metadata and cluster files are also accepted by the scripts.

### Human Protein Atlas

- Resource: Human Protein Atlas
- Version used: **v25**
- Gene: **IL17RB**
- Ensembl ID: **ENSG00000056736**
- Antibody: **HPA005482**

The retained extraction is provided in:

```text
data/metadata/HPA_IL17RB_complete_IHC_extraction_v25.xlsx
```

HPA analyses in the manuscript are descriptive.

### DepMap

- Release: **DepMap Public 26Q1**
- Role: exploratory colon adenocarcinoma cell-line analysis

Required local files:

```text
Model.csv
OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
```

DepMap expression values are already log-transformed TPM values and are not log-transformed again by the analysis script.

---

## Bulk-analysis workflow

The five bulk R scripts are intended to be run sequentially.

### 1. Audit and harmonise source datasets

```bash
Rscript code/bulk/01_audit_and_harmonize_bulk_datasets.R
```

This script:

- audits GSE39582 and TCGA-COAD source inputs;
- harmonises clinical variables and survival endpoints;
- maps the prespecified IL-17-family genes;
- deterministically resolves TCGA primary-tumour duplicates;
- produces the frozen bulk objects used by all downstream bulk scripts;
- records input checksums and a freeze manifest.

Principal generated objects:

```text
harmonized_data/GSE39582_clean_harmonized.rds
harmonized_data/TCGA_COAD_clean_harmonized.rds
harmonized_data/bulk_dataset_freeze_manifest.csv
```

The large frozen RDS objects are generated locally and are not redistributed in this repository.

### 2. IL-17-family and primary survival analysis

```bash
Rscript code/bulk/02_IL17_family_primary_survival.R
```

This script performs:

- the prespecified 11-gene IL-17-family continuous overall-survival screen;
- primary continuous IL17RB survival analyses;
- secondary relapse-free-survival analyses;
- proportional-hazards and functional-form diagnostics;
- TCGA nonlinear spline analysis;
- descriptive categorical sensitivity analyses.

Selected final machine-readable outputs are retained under:

```text
results/bulk/02_primary_survival/
```

### 3. Multivariable clinical analysis

```bash
Rscript code/bulk/03_IL17RB_multivariable_clinical.R
```

This script performs clinically adjusted IL17RB survival analyses, stage-stability sensitivity analyses, and sensitivity adjustment for recorded adjuvant chemotherapy.

Selected outputs are retained under:

```text
results/bulk/03_clinical_adjustment/
```

### 4. Molecular and genomic context

```bash
Rscript code/bulk/04_IL17RB_molecular_genomic_confounding.R
```

This script evaluates robustness to measured molecular features in GSE39582 and TCGA-COAD.

GSE39582 features include MMR, KRAS, BRAF, TP53, CIMP, CIN, CIT subtype, and tumour location.

TCGA-COAD features include KRAS, BRAF, tumour mutational burden, MANTIS/MSI, and CMS.

The script uses:

```text
external_annotations/cms_labels_public_all.txt
```

and obtains the required cBioPortal PanCancer Atlas archive automatically when it is not already cached locally.

Selected outputs are retained under:

```text
results/bulk/04_molecular_context/
```

### 5. Model validation and exploratory nomogram

```bash
Rscript code/bulk/05_IL17RB_model_validation_nomogram.R
```

This script performs:

- frozen Discovery-to-Validation model transport;
- Harrell C-index evaluation;
- 3- and 5-year IPCW time-dependent AUC;
- IPCW Brier score;
- calibration assessment;
- paired bootstrap incremental-performance analysis;
- IPCW decision-curve analysis;
- TCGA external model-structure assessment;
- exploratory 3- and 5-year nomogram generation.

Bootstrap analyses are regenerated rather than read from previously saved bootstrap output.

Selected outputs are retained under:

```text
results/bulk/05_model_validation/
```

---

## Single-cell workflow

The single-cell workflow treats the **patient as the biological replicate** for inferential analyses.

The single-cell scripts are executed in the following order from a working directory containing the three deposited GSE178341 input files.

### 1. Prepare the processed AnnData object

```bash
python /path/to/IL17RB-colon-cancer/code/single_cell/new_singlecell2.py
```

Primary output:

```text
figs_sc/adata_processed2.h5ad
```

This processed object is used for descriptive UMAP-based visualisation.

### 2. Perform donor-aware single-cell analyses

```bash
python /path/to/IL17RB-colon-cancer/code/single_cell/03_core_singlecell_reanalysis_fixed.py
```

This script performs:

- colon-only primary-site filtering;
- patient/specimen accounting;
- donor-aware IL17RB localisation summaries;
- epithelial versus pooled non-epithelial comparisons;
- paired tumour-normal epithelial analyses;
- independently annotated cE10 tuft-cluster validation;
- MMR and tumour-side sensitivity analyses;
- predefined epithelial-state module construction and high/low comparisons.

Principal outputs are written to:

```text
results_sc_revision/tables/
results_sc_revision/figures/
results_sc_revision/logs/
```

### 3. Analyse continuous IL17RB-module associations

```bash
python /path/to/IL17RB-colon-cancer/code/single_cell/04_continuous_IL17RB_module_analysis.py
```

This script evaluates continuous patient-level relationships between epithelial IL17RB expression and six predefined epithelial-state modules using:

- Spearman correlation;
- unadjusted HC3-robust linear regression;
- adjusted HC3-robust linear regression.

The adjusted analyses use available MMR status, tumour side, and sequencing-chemistry composition variables.

### 4. Generate selected publication panels

```bash
python /path/to/IL17RB-colon-cancer/code/single_cell/06_generate_all_singlecell_publication_figures.py
```

This script uses:

- the processed AnnData object for UMAP/descriptive cell-level panels;
- current donor-aware result tables for patient-level inferential panels.

Generated publication panels are written to:

```text
publication_singlecell_figures/
```

Selected machine-readable single-cell outputs used in the manuscript are also retained under:

```text
results/single_cell/
```

---

## DepMap cell-line workflow

The final cell-line script is executed from a working directory containing the DepMap Public 26Q1 model metadata and protein-coding expression files:

```bash
Rscript /path/to/IL17RB-colon-cancer/code/cell_line/01_DepMap26Q1_IL17RB_tuft_cellline.R
```

The analysis:

- restricts the dataset to strict colon adenocarcinoma cell-line models;
- characterises IL17RB expression;
- evaluates a predefined IL17RB-independent nine-gene tuft-cell programme;
- performs a primary continuous IL17RB-tuft-module analysis;
- performs secondary median-group and gene-level analyses;
- identifies candidate IL17RB-high and IL17RB-low experimental models.

Outputs are written locally to:

```text
IL17RB_tuft_26Q1_outputs/
```

Selected final CSV outputs are retained under:

```text
results/DepMap/
```

---

## Predefined tuft-cell programme

The IL17RB-independent tuft-cell programme used in the single-cell and DepMap analyses comprises:

```text
POU2F3
TRPM5
AVIL
IL25
CHAT
PTGS1
SH2D6
LRMP
RGS13
```

IL17RB is deliberately excluded from the module to avoid circularity.

In DepMap Public 26Q1, the current symbol **IRAG2** is used for the gene historically labelled **LRMP**; the analysis script maps IRAG2 back to LRMP for consistency with the manuscript module definition.

---

## Results included in this repository

The `results/` directory contains a curated set of **final machine-readable outputs** directly supporting the manuscript and supplementary material. It does not contain every intermediate file generated by the analysis scripts.

This allows readers to inspect reported numerical results without rerunning computationally intensive steps, while retaining the complete code required to regenerate the analyses from the original public-source inputs.

---

## Figures and supplementary material

Publication figures are provided under:

```text
figures/main/
figures/supplementary/
```

The manuscript figure set contains:

- Main Figures 1–5
- Supplementary Figures S1–S8
- Supplementary Tables S1–S23

Final multi-panel manuscript figures were assembled from programmatically generated analytical panels, with layout, sizing, panel lettering, and presentation adjustments performed during final figure preparation. These layout adjustments do not alter the underlying analytical results.

---

## Reproducibility and provenance

The repository records:

- source-data checksums for key bulk inputs;
- IL-17-family gene/probe mappings;
- frozen bulk-object checksums;
- selected final machine-readable statistical outputs;
- single-cell run manifests;
- software-environment information.

The large public-source datasets and computationally large intermediate objects are intentionally not redistributed.

The bulk-analysis scripts verify frozen-input integrity before downstream analyses. Random seeds are set within analyses involving stochastic procedures or resampling.

---

## Software

Bulk and DepMap analyses were performed in **R**. Major packages include:

```text
data.table
matrixStats
survival
ggplot2
patchwork
rms
httr2
jsonlite
dplyr
tidyr
ggrepel
readr
stringr
```

Single-cell analyses were performed in **Python**. Major packages include:

```text
scanpy
anndata
h5py
numpy
pandas
scipy
matplotlib
statsmodels
```

Exact environment information is provided under:

```text
environment/
```

---

## Notes on interpretation

- Continuous IL17RB expression is the primary exposure for prognostic inference.
- Median, tertile, quartile, or clustering-based expression groups are descriptive or sensitivity analyses and are not outcome-optimised cut points.
- TCGA-COAD is analysed independently from GSE39582.
- Persistence of association after molecular adjustment is interpreted as robustness to the measured covariates, not proof of causal or molecular independence.
- HPA and DepMap analyses provide exploratory biological and translational context rather than mechanistic validation.
- The exploratory nomogram requires further external validation before clinical use.

---

## Citation

The associated manuscript should be cited when this repository is used. Full citation information will be added upon publication.

Repository citation metadata are also provided in:

```text
CITATION.cff
```

---

## Contact

For questions regarding the analysis or reproducibility materials, please contact the corresponding author listed in the associated manuscript.
