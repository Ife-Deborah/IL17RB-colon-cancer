#!/usr/bin/env Rscript

# ==============================================================================
# 02_IL17_family_primary_survival_final.R
#
# INPUTS
#   harmonized_data/GSE39582_clean_harmonized.rds
#   harmonized_data/TCGA_COAD_clean_harmonized.rds
#   harmonized_data/bulk_dataset_freeze_manifest.csv
#
# ANALYSES
#   1. Frozen-input MD5/version verification
#   2. Prespecified 11-gene IL-17-family expression audit
#   3. Family-wide continuous OS Cox screening with BH correction
#   4. Primary continuous IL17RB OS analysis
#   5. Secondary GSE39582 RFS analysis
#   6. Proportional-hazards diagnostics
#   7. Natural-cubic-spline functional-form checks
#   8. Influence diagnostics and influence-exclusion sensitivity
#   9. Outcome-independent categorical sensitivity analyses:
#        median, tertiles, quartiles, expression-only k-means (k=2)
#  10. Focused TCGA null-vs-linear-vs-spline confirmation, including:
#        global spline association, spline-vs-linear non-linearity,
#        AIC, PH diagnostics, and percentile relative hazards
#  11. Publication-ready colour figures:
#        - every individual panel as PNG
#        - combined main/supplementary candidate figures as PNG
#
# PRIMARY INFERENTIAL PRINCIPLE
#   Continuous IL17RB expression is primary.
#   Categorical groupings are sensitivity/descriptive only.
#   The TCGA spline analysis is required because the simple linear TCGA
#   association is not an adequate functional-form representation.
#
# COHORT ROLES
#   GSE39582 Discovery  = primary development analysis
#   GSE39582 Validation = predefined within-GSE validation subset
#   GSE39582 pooled     = pooled sensitivity analysis
#   TCGA-COAD           = independent external cohort
#
# IMPORTANT
#   - GSE39582 and TCGA-COAD are never batch-corrected or numerically merged.
#   - GSE expression remains on the deposited RMA/submitter-ComBat scale.
#   - TCGA expression is log2(TPM + 1).
#   - Cross-cohort HR comparison uses cohort-specific 1-SD expression units.
#   - No multivariable clinical model is fitted here (Script 03).
#   - No molecular/genomic adjustment is fitted here (Script 04).
#   - No nomogram/model-validation/DCA analysis is fitted here (Script 05).
#   - No outcome-derived "optimal" IL17RB cut-point is used.
#
# FINAL OUTPUT STRUCTURE
#   outputs_02/
#     tables/
#     figures/
#       individual/
#       composite/
#     logs/
#
#   public_assets/
#     main_figures/
#     supplementary_figures/
#
# FIGURE FORMAT
#   PNG only, 600 dpi. All analytical figures use a colour-blind-safe palette
#   with redundant line-type/shape encoding where appropriate.
#
# ==============================================================================


# ==============================================================================
# 0. SETTINGS
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

GSE_RDS <- file.path(
  PROJECT_ROOT,
  "harmonized_data",
  "GSE39582_clean_harmonized.rds"
)

TCGA_RDS <- file.path(
  PROJECT_ROOT,
  "harmonized_data",
  "TCGA_COAD_clean_harmonized.rds"
)

FREEZE_MANIFEST <- file.path(
  PROJECT_ROOT,
  "harmonized_data",
  "bulk_dataset_freeze_manifest.csv"
)

OUT_ROOT <- file.path(PROJECT_ROOT, "outputs_02")
TABLE_DIR <- file.path(OUT_ROOT, "tables")
FIG_DIR <- file.path(OUT_ROOT, "figures")
INDIVIDUAL_FIG_DIR <- file.path(FIG_DIR, "individual")
COMPOSITE_FIG_DIR <- file.path(FIG_DIR, "composite")
LOG_DIR <- file.path(OUT_ROOT, "logs")

# Aliases for figure output directories.
FAMILY_FIG_DIR <- INDIVIDUAL_FIG_DIR
KM_FIG_DIR <- INDIVIDUAL_FIG_DIR
SPLINE_FIG_DIR <- INDIVIDUAL_FIG_DIR

PUBLIC_ASSET_ROOT <- file.path(PROJECT_ROOT, "public_assets")
PUBLIC_MAIN_FIG_DIR <- file.path(PUBLIC_ASSET_ROOT, "main_figures")
PUBLIC_SUPP_FIG_DIR <- file.path(PUBLIC_ASSET_ROOT, "supplementary_figures")

SCRIPT_VERSION <- "02_IL17_family_primary_survival_final_v1.0"

RANDOM_SEED <- 1729L
SPLINE_DF <- 3L
INFLUENCE_FLAG_MULTIPLIER <- 2
KM_RISK_TIMES_YEARS <- c(0, 1, 3, 5)
FIG_DPI <- 600L

# Prespecified IL-17 family. IL25 is the current symbol for IL17E.
IL17_FAMILY <- c(
  "IL17A", "IL17B", "IL17C", "IL17D", "IL25", "IL17F",
  "IL17RA", "IL17RB", "IL17RC", "IL17RD", "IL17RE"
)

# Colour-blind-safe Okabe-Ito inspired palette.
COL_DISCOVERY <- "#0072B2"
COL_VALIDATION <- "#D55E00"
COL_POOLED <- "#CC79A7"
COL_TCGA <- "#009E73"
COL_BLUE <- "#0072B2"
COL_ORANGE <- "#D55E00"
COL_GREEN <- "#009E73"
COL_PURPLE <- "#CC79A7"
COL_SKY <- "#56B4E9"
COL_GOLD <- "#E69F00"
COL_BLACK <- "#222222"
COL_GREY <- "#777777"

COHORT_COLOURS <- c(
  GSE_Discovery = COL_DISCOVERY,
  GSE_Validation = COL_VALIDATION,
  GSE_Pooled = COL_POOLED,
  TCGA_COAD = COL_TCGA
)

KM_COLOURS <- c(
  COL_BLUE,
  COL_ORANGE,
  COL_GREEN,
  COL_PURPLE
)

set.seed(RANDOM_SEED)


# ==============================================================================
# 1. PACKAGES AND GENERAL HELPERS
# ==============================================================================

required_packages <- c(
  "data.table",
  "survival",
  "ggplot2",
  "patchwork"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0L) {
  message(
    "Installing missing CRAN packages: ",
    paste(missing_packages, collapse = ", ")
  )
  install.packages(missing_packages)
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

dir.create(OUT_ROOT, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INDIVIDUAL_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(COMPOSITE_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_MAIN_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_SUPP_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "02_final_primary_survival_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}

warn_log <- function(...) {
  txt <- paste0(...)
  warning(txt, call. = FALSE)
  cat("WARNING: ", txt, "\n", file = LOG_FILE, append = TRUE)
}

fail <- function(...) {
  txt <- paste0(...)
  cat("ERROR: ", txt, "\n", file = LOG_FILE, append = TRUE)
  stop(txt, call. = FALSE)
}

write_dt <- function(x, path) {
  data.table::fwrite(as.data.table(x), path, na = "")
  log_msg("Wrote: ", sub(paste0("^", PROJECT_ROOT, "/?"), "", path))
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

fmt_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(p < 0.001, format(p, scientific = TRUE, digits = 3),
           format(round(p, 3), nsmall = 3))
  )
}

safe_sd <- function(x) {
  z <- stats::sd(x, na.rm = TRUE)
  if (!is.finite(z)) NA_real_ else z
}

safe_z <- function(x) {
  m <- mean(x, na.rm = TRUE)
  s <- safe_sd(x)
  if (is.na(s) || s <= 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - m) / s
}

save_plot_png <- function(
  p,
  basename_no_ext,
  width = 7.2,
  height = 5.4,
  dpi = FIG_DPI
) {
  png_path <- paste0(basename_no_ext, ".png")

  ggsave(
    filename = png_path,
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )

  invisible(png_path)
}

copy_public_figure <- function(
  source_png,
  destination_dir,
  destination_name
) {
  if (!file.exists(source_png)) {
    fail("Cannot publish missing figure: ", source_png)
  }

  dest <- file.path(destination_dir, destination_name)

  ok <- file.copy(
    source_png,
    dest,
    overwrite = TRUE
  )

  if (!isTRUE(ok)) {
    fail("Failed to copy publication figure to: ", dest)
  }

  log_msg(
    "Published figure: ",
    sub(paste0("^", PROJECT_ROOT, "/?"), "", dest)
  )

  dest
}

theme_publication <- function(base_size = 10.5) {
  theme_classic(
    base_size = base_size,
    base_family = "sans"
  ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = base_size + 1
      ),
      plot.subtitle = element_text(
        size = base_size - 0.5,
        colour = COL_BLACK
      ),
      axis.title = element_text(
        face = "plain"
      ),
      legend.position = "bottom",
      legend.title = element_text(
        face = "bold"
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold"
      )
    )
}

cohort_colour <- function(cohort_name) {
  z <- COHORT_COLOURS[cohort_name]
  if (length(z) == 0L || is.na(z)) COL_BLACK else unname(z)
}



# ==============================================================================
# 2. VERIFY FROZEN INPUTS BEFORE ANALYSIS
# ==============================================================================

log_msg("============================================================")
log_msg("SCRIPT 02: IL-17 FAMILY + PRIMARY SURVIVAL")
log_msg("============================================================")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("Script version: ", SCRIPT_VERSION)

for (f in c(GSE_RDS, TCGA_RDS, FREEZE_MANIFEST)) {
  if (!file.exists(f)) {
    fail("Required frozen input not found: ", f)
  }
}

freeze_manifest <- fread(FREEZE_MANIFEST)

if (
  "portable_freeze" %in% names(freeze_manifest) &&
    any(freeze_manifest$portable_freeze %in% FALSE)
) {
  fail(
    "Freeze manifest contains a non-portable frozen object. ",
    "Rerun final Script 01 before Script 02."
  )
}

required_manifest_cols <- c("dataset", "relative_path", "md5")
missing_manifest_cols <- setdiff(required_manifest_cols, names(freeze_manifest))
if (length(missing_manifest_cols) > 0L) {
  fail(
    "Freeze manifest is missing required columns: ",
    paste(missing_manifest_cols, collapse = ", ")
  )
}

verify_frozen_file <- function(dataset_name, actual_path) {
  row <- freeze_manifest[dataset == dataset_name]

  if (nrow(row) != 1L) {
    fail(
      "Expected exactly one freeze-manifest row for ", dataset_name,
      "; found ", nrow(row), "."
    )
  }

  expected_md5 <- tolower(row$md5[1])
  observed_md5 <- tolower(unname(tools::md5sum(actual_path)))

  if (!identical(expected_md5, observed_md5)) {
    fail(
      "Frozen dataset MD5 mismatch for ", dataset_name, ". Expected ",
      expected_md5, " but observed ", observed_md5,
      ". Do not continue until the frozen input is reconciled."
    )
  }

  data.table(
    dataset = dataset_name,
    file = basename(actual_path),
    expected_md5 = expected_md5,
    observed_md5 = observed_md5,
    md5_match = TRUE
  )
}

freeze_check <- rbind(
  verify_frozen_file("GSE39582", GSE_RDS),
  verify_frozen_file("TCGA-COAD", TCGA_RDS)
)

write_dt(
  freeze_check,
  file.path(TABLE_DIR, "00_frozen_input_MD5_verification.csv")
)

gse <- readRDS(GSE_RDS)
tcga <- readRDS(TCGA_RDS)

if (is.null(gse$object_version) || gse$object_version != "1.2-v3") {
  fail(
    "GSE39582 object version is not the expected v3 object. Observed: ",
    ifelse(is.null(gse$object_version), "NULL", gse$object_version)
  )
}

if (is.null(tcga$object_version) || tcga$object_version != "1.2-v3") {
  fail(
    "TCGA object version is not the expected v3 object. Observed: ",
    ifelse(is.null(tcga$object_version), "NULL", tcga$object_version)
  )
}

log_msg("Frozen dataset MD5 verification: PASS")
log_msg("GSE object version: ", gse$object_version)
log_msg("TCGA object version: ", tcga$object_version)


# ==============================================================================
# 3. VALIDATE CORE OBJECT STRUCTURE
# ==============================================================================

required_gse_elements <- c(
  "gene_expression", "metadata", "il17_mapping", "provenance"
)
required_tcga_elements <- c(
  "log2_tpm1", "metadata", "gene_annotation", "il17_mapping", "provenance"
)

if (length(setdiff(required_gse_elements, names(gse))) > 0L) {
  fail(
    "GSE object is missing required elements: ",
    paste(setdiff(required_gse_elements, names(gse)), collapse = ", ")
  )
}

if (length(setdiff(required_tcga_elements, names(tcga))) > 0L) {
  fail(
    "TCGA object is missing required elements: ",
    paste(setdiff(required_tcga_elements, names(tcga)), collapse = ", ")
  )
}

gse_expr <- gse$gene_expression
gse_meta <- as.data.table(copy(gse$metadata))

tcga_expr <- tcga$log2_tpm1
tcga_meta <- as.data.table(copy(tcga$metadata))
tcga_gene_annotation <- as.data.table(copy(tcga$gene_annotation))

if (!all(c(
  "sample_id", "tissue_class", "cohort_label",
  "os_time_months", "os_event", "os_eligible",
  "rfs_time_months", "rfs_event", "rfs_eligible"
) %in% names(gse_meta))) {
  fail("GSE metadata does not contain all required v3 survival variables.")
}

if (!all(c(
  "patient_id", "sample_id", "os_time_days", "os_event", "os_eligible"
) %in% names(tcga_meta))) {
  fail("TCGA metadata does not contain all required v3 OS variables.")
}

if (!identical(colnames(gse_expr), gse_meta$sample_id)) {
  idx <- match(colnames(gse_expr), gse_meta$sample_id)
  if (anyNA(idx)) {
    fail("Could not align GSE metadata to expression columns.")
  }
  gse_meta <- gse_meta[idx]
}

if (!identical(colnames(tcga_expr), tcga_meta$patient_id)) {
  idx <- match(colnames(tcga_expr), tcga_meta$patient_id)
  if (anyNA(idx)) {
    fail("Could not align TCGA metadata to expression columns.")
  }
  tcga_meta <- tcga_meta[idx]
}

if (!identical(colnames(gse_expr), gse_meta$sample_id)) {
  fail("GSE metadata/expression alignment failed.")
}

if (!identical(colnames(tcga_expr), tcga_meta$patient_id)) {
  fail("TCGA metadata/expression alignment failed.")
}


# ==============================================================================
# 4. BUILD PRESPECIFIED IL-17-FAMILY EXPRESSION MATRICES
# ==============================================================================

log_msg("")
log_msg("---- Auditing IL-17-family expression availability ----")

# ---- GSE39582: gene-level matrix already uses unambiguous gene symbols.
missing_gse_family <- setdiff(IL17_FAMILY, rownames(gse_expr))
if (length(missing_gse_family) > 0L) {
  fail(
    "The following prespecified IL-17-family genes are absent from the frozen ",
    "GSE gene-level matrix: ",
    paste(missing_gse_family, collapse = ", ")
  )
}

gse_il17_expr <- gse_expr[IL17_FAMILY, , drop = FALSE]

# ---- TCGA: use the frozen mapping, requiring exactly one GENCODE feature per
# canonical family gene. No outcome-driven selection is permitted.
tcga_map <- as.data.table(copy(tcga$il17_mapping))

tcga_map_counts <- tcga_map[
  canonical_gene %in% IL17_FAMILY,
  .N,
  by = canonical_gene
]

missing_tcga_family <- setdiff(
  IL17_FAMILY,
  tcga_map_counts$canonical_gene[tcga_map_counts$N >= 1L]
)

if (length(missing_tcga_family) > 0L) {
  fail(
    "The following prespecified IL-17-family genes are absent from the frozen ",
    "TCGA IL-17 mapping: ",
    paste(missing_tcga_family, collapse = ", ")
  )
}

multi_tcga_family <- tcga_map_counts[N != 1L]
if (nrow(multi_tcga_family) > 0L) {
  fail(
    "At least one TCGA IL-17-family gene maps to more than one GENCODE row. ",
    "Resolve the mapping transparently before survival analysis. Affected genes: ",
    paste(multi_tcga_family$canonical_gene, collapse = ", ")
  )
}

tcga_family_map <- tcga_map[
  canonical_gene %in% IL17_FAMILY
][match(IL17_FAMILY, canonical_gene)]

if (anyNA(match(tcga_family_map$gene_id_versioned, rownames(tcga_expr)))) {
  fail("A mapped TCGA IL-17 GENCODE feature is absent from log2(TPM+1) matrix.")
}

tcga_il17_expr <- tcga_expr[
  tcga_family_map$gene_id_versioned,
  ,
  drop = FALSE
]
rownames(tcga_il17_expr) <- tcga_family_map$canonical_gene

family_availability <- rbindlist(list(
  data.table(
    dataset = "GSE39582",
    gene = IL17_FAMILY,
    source_feature = IL17_FAMILY,
    n_samples = ncol(gse_il17_expr),
    n_nonmissing = vapply(
      seq_len(nrow(gse_il17_expr)),
      function(i) sum(is.finite(gse_il17_expr[i, ])),
      integer(1)
    ),
    mean_expression = vapply(
      seq_len(nrow(gse_il17_expr)),
      function(i) mean(gse_il17_expr[i, ], na.rm = TRUE),
      numeric(1)
    ),
    sd_expression = vapply(
      seq_len(nrow(gse_il17_expr)),
      function(i) sd(gse_il17_expr[i, ], na.rm = TRUE),
      numeric(1)
    ),
    expression_scale = "Deposited RMA-normalised microarray expression"
  ),
  data.table(
    dataset = "TCGA-COAD",
    gene = tcga_family_map$canonical_gene,
    source_feature = tcga_family_map$gene_id_versioned,
    n_samples = ncol(tcga_il17_expr),
    n_nonmissing = vapply(
      seq_len(nrow(tcga_il17_expr)),
      function(i) sum(is.finite(tcga_il17_expr[i, ])),
      integer(1)
    ),
    mean_expression = vapply(
      seq_len(nrow(tcga_il17_expr)),
      function(i) mean(tcga_il17_expr[i, ], na.rm = TRUE),
      numeric(1)
    ),
    sd_expression = vapply(
      seq_len(nrow(tcga_il17_expr)),
      function(i) sd(tcga_il17_expr[i, ], na.rm = TRUE),
      numeric(1)
    ),
    expression_scale = "log2(TPM + 1)"
  )
))

write_dt(
  family_availability,
  file.path(TABLE_DIR, "01_IL17_family_expression_availability.csv")
)

write_dt(
  tcga_family_map[, .(
    canonical_gene,
    gene_id_versioned,
    ensembl_id,
    gene_name,
    gene_type
  )],
  file.path(TABLE_DIR, "02_TCGA_IL17_family_feature_map_used.csv")
)


# ==============================================================================
# 5. CREATE SURVIVAL COHORT DEFINITIONS
# ==============================================================================

log_msg("")
log_msg("---- Creating prespecified survival cohorts ----")

# GSE OS cohorts
gse_discovery_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$cohort_label == "Discovery" &
    gse_meta$os_eligible %in% TRUE
)

gse_validation_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$cohort_label == "Validation" &
    gse_meta$os_eligible %in% TRUE
)

gse_pooled_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$os_eligible %in% TRUE
)

# GSE RFS cohorts
gse_discovery_rfs_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$cohort_label == "Discovery" &
    gse_meta$rfs_eligible %in% TRUE
)

gse_validation_rfs_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$cohort_label == "Validation" &
    gse_meta$rfs_eligible %in% TRUE
)

gse_pooled_rfs_idx <- which(
  gse_meta$tissue_class == "Tumour" &
    gse_meta$rfs_eligible %in% TRUE
)

# TCGA OS cohort
tcga_os_idx <- which(tcga_meta$os_eligible %in% TRUE)

cohort_accounting <- rbindlist(list(
  data.table(
    cohort = "GSE_Discovery",
    role = "Primary development",
    endpoint = "OS",
    n = length(gse_discovery_idx),
    events = sum(gse_meta$os_event[gse_discovery_idx] == 1L)
  ),
  data.table(
    cohort = "GSE_Validation",
    role = "Predefined GSE validation subset",
    endpoint = "OS",
    n = length(gse_validation_idx),
    events = sum(gse_meta$os_event[gse_validation_idx] == 1L)
  ),
  data.table(
    cohort = "GSE_Pooled",
    role = "Pooled GSE sensitivity",
    endpoint = "OS",
    n = length(gse_pooled_idx),
    events = sum(gse_meta$os_event[gse_pooled_idx] == 1L)
  ),
  data.table(
    cohort = "TCGA_COAD",
    role = "Independent external cohort",
    endpoint = "OS",
    n = length(tcga_os_idx),
    events = sum(tcga_meta$os_event[tcga_os_idx] == 1L)
  ),
  data.table(
    cohort = "GSE_Discovery",
    role = "Primary development",
    endpoint = "RFS",
    n = length(gse_discovery_rfs_idx),
    events = sum(gse_meta$rfs_event[gse_discovery_rfs_idx] == 1L)
  ),
  data.table(
    cohort = "GSE_Validation",
    role = "Predefined GSE validation subset",
    endpoint = "RFS",
    n = length(gse_validation_rfs_idx),
    events = sum(gse_meta$rfs_event[gse_validation_rfs_idx] == 1L)
  ),
  data.table(
    cohort = "GSE_Pooled",
    role = "Pooled GSE sensitivity",
    endpoint = "RFS",
    n = length(gse_pooled_rfs_idx),
    events = sum(gse_meta$rfs_event[gse_pooled_rfs_idx] == 1L)
  )
))

write_dt(
  cohort_accounting,
  file.path(TABLE_DIR, "03_survival_cohort_accounting.csv")
)

log_msg(
  "GSE Discovery OS: N=", length(gse_discovery_idx),
  ", events=", sum(gse_meta$os_event[gse_discovery_idx] == 1L)
)
log_msg(
  "GSE Validation OS: N=", length(gse_validation_idx),
  ", events=", sum(gse_meta$os_event[gse_validation_idx] == 1L)
)
log_msg(
  "GSE pooled OS: N=", length(gse_pooled_idx),
  ", events=", sum(gse_meta$os_event[gse_pooled_idx] == 1L)
)
log_msg(
  "TCGA OS: N=", length(tcga_os_idx),
  ", events=", sum(tcga_meta$os_event[tcga_os_idx] == 1L)
)


expected_primary_counts <- data.table(
  cohort = c(
    "GSE_Discovery",
    "GSE_Validation",
    "GSE_Pooled",
    "TCGA_COAD"
  ),
  n_expected = c(
    443L,
    119L,
    562L,
    455L
  ),
  events_expected = c(
    149L,
    42L,
    191L,
    102L
  ),
  n_observed = c(
    length(gse_discovery_idx),
    length(gse_validation_idx),
    length(gse_pooled_idx),
    length(tcga_os_idx)
  ),
  events_observed = c(
    sum(gse_meta$os_event[gse_discovery_idx] == 1L),
    sum(gse_meta$os_event[gse_validation_idx] == 1L),
    sum(gse_meta$os_event[gse_pooled_idx] == 1L),
    sum(tcga_meta$os_event[tcga_os_idx] == 1L)
  )
)

expected_primary_counts[
  ,
  count_match :=
    n_expected == n_observed &
    events_expected == events_observed
]

write_dt(
  expected_primary_counts,
  file.path(
    TABLE_DIR,
    "03a_primary_OS_count_integrity_check.csv"
  )
)

if (any(!expected_primary_counts$count_match)) {
  fail(
    "Primary OS cohort/event counts do not match the accepted frozen analysis. ",
    "Inspect 03a_primary_OS_count_integrity_check.csv before proceeding."
  )
}


# ==============================================================================
# 6. GENERIC COX HELPERS
# ==============================================================================

fit_continuous_cox <- function(
  id,
  time,
  event,
  expr,
  cohort,
  endpoint,
  gene
) {
  d <- data.table(
    id = as.character(id),
    time = safe_num(time),
    event = as.integer(event),
    expression = safe_num(expr)
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(expression)
  ]

  if (nrow(d) < 20L || sum(d$event == 1L) < 5L) {
    return(list(
      data = d,
      fit_raw = NULL,
      fit_z = NULL,
      result = data.table(
        cohort = cohort,
        endpoint = endpoint,
        gene = gene,
        n = nrow(d),
        events = sum(d$event == 1L),
        expression_mean = mean(d$expression, na.rm = TRUE),
        expression_sd = sd(d$expression, na.rm = TRUE),
        hr_per_raw_unit = NA_real_,
        raw_ci_low = NA_real_,
        raw_ci_high = NA_real_,
        raw_p = NA_real_,
        hr_per_1sd = NA_real_,
        sd_ci_low = NA_real_,
        sd_ci_high = NA_real_,
        sd_p = NA_real_,
        note = "Insufficient N/events"
      )
    ))
  }

  expr_sd <- safe_sd(d$expression)
  if (is.na(expr_sd) || expr_sd <= 0) {
    return(list(
      data = d,
      fit_raw = NULL,
      fit_z = NULL,
      result = data.table(
        cohort = cohort,
        endpoint = endpoint,
        gene = gene,
        n = nrow(d),
        events = sum(d$event == 1L),
        expression_mean = mean(d$expression, na.rm = TRUE),
        expression_sd = expr_sd,
        hr_per_raw_unit = NA_real_,
        raw_ci_low = NA_real_,
        raw_ci_high = NA_real_,
        raw_p = NA_real_,
        hr_per_1sd = NA_real_,
        sd_ci_low = NA_real_,
        sd_ci_high = NA_real_,
        sd_p = NA_real_,
        note = "Zero/undefined expression variance"
      )
    ))
  }

  d[, expr_z := (expression - mean(expression)) / sd(expression)]

  fit_raw <- coxph(
    Surv(time, event) ~ expression,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  fit_z <- coxph(
    Surv(time, event) ~ expr_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  s_raw <- summary(fit_raw)
  s_z <- summary(fit_z)

  raw_coef <- s_raw$coefficients[1, ]
  raw_ci <- s_raw$conf.int[1, ]
  z_coef <- s_z$coefficients[1, ]
  z_ci <- s_z$conf.int[1, ]

  list(
    data = d,
    fit_raw = fit_raw,
    fit_z = fit_z,
    result = data.table(
      cohort = cohort,
      endpoint = endpoint,
      gene = gene,
      n = nrow(d),
      events = sum(d$event == 1L),
      expression_mean = mean(d$expression),
      expression_sd = sd(d$expression),
      hr_per_raw_unit = unname(raw_ci["exp(coef)"]),
      raw_ci_low = unname(raw_ci["lower .95"]),
      raw_ci_high = unname(raw_ci["upper .95"]),
      raw_p = unname(raw_coef["Pr(>|z|)"]),
      hr_per_1sd = unname(z_ci["exp(coef)"]),
      sd_ci_low = unname(z_ci["lower .95"]),
      sd_ci_high = unname(z_ci["upper .95"]),
      sd_p = unname(z_coef["Pr(>|z|)"]),
      note = ""
    )
  )
}


# ==============================================================================
# 7. FAMILY-WIDE OS SCREENING WITH BH CORRECTION
# ==============================================================================

log_msg("")
log_msg("---- IL-17-family OS screening: continuous Cox + BH correction ----")

family_screen_one_cohort <- function(
  expression_matrix,
  sample_idx,
  ids,
  time,
  event,
  cohort_name,
  endpoint_name = "OS"
) {
  out <- rbindlist(lapply(
    IL17_FAMILY,
    function(gene) {
      fit_continuous_cox(
        id = ids[sample_idx],
        time = time[sample_idx],
        event = event[sample_idx],
        expr = expression_matrix[gene, sample_idx],
        cohort = cohort_name,
        endpoint = endpoint_name,
        gene = gene
      )$result
    }
  ), fill = TRUE)

  # BH correction is performed across the complete prespecified family for this
  # cohort/endpoint; no gene is selected or removed on the basis of P value.
  out[, bh_q := p.adjust(sd_p, method = "BH")]
  out[, bh_family_size := length(IL17_FAMILY)]
  out
}

family_screen <- rbindlist(list(
  family_screen_one_cohort(
    expression_matrix = gse_il17_expr,
    sample_idx = gse_discovery_idx,
    ids = gse_meta$sample_id,
    time = gse_meta$os_time_months,
    event = gse_meta$os_event,
    cohort_name = "GSE_Discovery"
  ),
  family_screen_one_cohort(
    expression_matrix = gse_il17_expr,
    sample_idx = gse_validation_idx,
    ids = gse_meta$sample_id,
    time = gse_meta$os_time_months,
    event = gse_meta$os_event,
    cohort_name = "GSE_Validation"
  ),
  family_screen_one_cohort(
    expression_matrix = gse_il17_expr,
    sample_idx = gse_pooled_idx,
    ids = gse_meta$sample_id,
    time = gse_meta$os_time_months,
    event = gse_meta$os_event,
    cohort_name = "GSE_Pooled"
  ),
  family_screen_one_cohort(
    expression_matrix = tcga_il17_expr,
    sample_idx = tcga_os_idx,
    ids = tcga_meta$patient_id,
    time = tcga_meta$os_time_days,
    event = tcga_meta$os_event,
    cohort_name = "TCGA_COAD"
  )
), fill = TRUE)

family_screen[, analysis_role := fifelse(
  cohort == "GSE_Discovery",
  "Primary development",
  fifelse(
    cohort == "GSE_Validation",
    "Predefined GSE validation subset",
    fifelse(
      cohort == "TCGA_COAD",
      "Independent external cohort",
      "Pooled GSE sensitivity"
    )
  )
)]

setcolorder(
  family_screen,
  c(
    "cohort", "analysis_role", "endpoint", "gene",
    "n", "events", "expression_mean", "expression_sd",
    "hr_per_1sd", "sd_ci_low", "sd_ci_high", "sd_p", "bh_q",
    "bh_family_size",
    "hr_per_raw_unit", "raw_ci_low", "raw_ci_high", "raw_p", "note"
  )
)

write_dt(
  family_screen,
  file.path(TABLE_DIR, "04_IL17_family_OS_continuous_Cox_BH.csv")
)

# Family-screen forest plots, one per cohort.
for (cohort_name in unique(family_screen$cohort)) {
  dd <- family_screen[
    cohort == cohort_name &
      is.finite(hr_per_1sd) &
      is.finite(sd_ci_low) &
      is.finite(sd_ci_high)
  ]

  if (nrow(dd) == 0L) next

  dd[, gene_plot := factor(gene, levels = rev(IL17_FAMILY))]
  dd[, bh_significant := factor(
    ifelse(!is.na(bh_q) & bh_q < 0.05, "BH q < 0.05", "BH q >= 0.05"),
    levels = c("BH q < 0.05", "BH q >= 0.05")
  )]

  p <- ggplot(
    dd,
    aes(
      x = hr_per_1sd,
      y = gene_plot,
      shape = bh_significant,
      colour = bh_significant
    )
  ) +
    geom_vline(xintercept = 1, linetype = 2) +
    geom_errorbarh(
      aes(xmin = sd_ci_low, xmax = sd_ci_high),
      height = 0.15
    ) +
    geom_point(size = 2.8) +
    scale_colour_manual(
      values = c(
        "BH q < 0.05" = COL_ORANGE,
        "BH q >= 0.05" = COL_BLUE
      )
    ) +
    scale_x_log10() +
    labs(
      x = "Hazard ratio per 1-SD increase (log scale)",
      y = NULL,
      shape = NULL,
      title = paste0(
        "IL-17-family overall-survival screen: ",
        gsub("_", " ", cohort_name)
      ),
      subtitle = "Benjamini-Hochberg correction across 11 prespecified family genes"
    ) +
    theme_publication(base_size = 10.5)

  save_plot_png(
    p,
    file.path(
      FAMILY_FIG_DIR,
      paste0("IL17_family_OS_screen_", cohort_name)
    ),
    width = 7.4,
    height = 5.8
  )
}


# ==============================================================================
# 8. PRIMARY CONTINUOUS IL17RB OS ANALYSIS
# ==============================================================================

log_msg("")
log_msg("---- Primary continuous IL17RB OS analysis ----")

gse_il17rb <- as.numeric(gse_expr["IL17RB", ])
tcga_il17rb_id <- tcga_family_map[
  canonical_gene == "IL17RB",
  gene_id_versioned
]

if (length(tcga_il17rb_id) != 1L) {
  fail("Expected exactly one TCGA IL17RB GENCODE feature.")
}

tcga_il17rb <- as.numeric(tcga_expr[tcga_il17rb_id, ])

il17rb_os_fits <- list(
  GSE_Discovery = fit_continuous_cox(
    id = gse_meta$sample_id[gse_discovery_idx],
    time = gse_meta$os_time_months[gse_discovery_idx],
    event = gse_meta$os_event[gse_discovery_idx],
    expr = gse_il17rb[gse_discovery_idx],
    cohort = "GSE_Discovery",
    endpoint = "OS",
    gene = "IL17RB"
  ),
  GSE_Validation = fit_continuous_cox(
    id = gse_meta$sample_id[gse_validation_idx],
    time = gse_meta$os_time_months[gse_validation_idx],
    event = gse_meta$os_event[gse_validation_idx],
    expr = gse_il17rb[gse_validation_idx],
    cohort = "GSE_Validation",
    endpoint = "OS",
    gene = "IL17RB"
  ),
  GSE_Pooled = fit_continuous_cox(
    id = gse_meta$sample_id[gse_pooled_idx],
    time = gse_meta$os_time_months[gse_pooled_idx],
    event = gse_meta$os_event[gse_pooled_idx],
    expr = gse_il17rb[gse_pooled_idx],
    cohort = "GSE_Pooled",
    endpoint = "OS",
    gene = "IL17RB"
  ),
  TCGA_COAD = fit_continuous_cox(
    id = tcga_meta$patient_id[tcga_os_idx],
    time = tcga_meta$os_time_days[tcga_os_idx],
    event = tcga_meta$os_event[tcga_os_idx],
    expr = tcga_il17rb[tcga_os_idx],
    cohort = "TCGA_COAD",
    endpoint = "OS",
    gene = "IL17RB"
  )
)

il17rb_os_results <- rbindlist(
  lapply(il17rb_os_fits, `[[`, "result"),
  fill = TRUE
)

il17rb_os_results[, analysis_role := fifelse(
  cohort == "GSE_Discovery",
  "Primary development",
  fifelse(
    cohort == "GSE_Validation",
    "Predefined GSE validation subset",
    fifelse(
      cohort == "TCGA_COAD",
      "Independent external cohort",
      "Pooled GSE sensitivity"
    )
  )
)]

setcolorder(
  il17rb_os_results,
  c(
    "cohort", "analysis_role", "endpoint", "gene",
    "n", "events", "expression_mean", "expression_sd",
    "hr_per_1sd", "sd_ci_low", "sd_ci_high", "sd_p",
    "hr_per_raw_unit", "raw_ci_low", "raw_ci_high", "raw_p", "note"
  )
)

write_dt(
  il17rb_os_results,
  file.path(TABLE_DIR, "05_IL17RB_primary_continuous_OS_Cox.csv")
)

# Cross-cohort forest plot.
forest_os <- copy(il17rb_os_results)[
  is.finite(hr_per_1sd) &
    is.finite(sd_ci_low) &
    is.finite(sd_ci_high)
]

forest_os[, cohort_label := factor(
  cohort,
  levels = rev(c(
    "GSE_Discovery", "GSE_Validation", "GSE_Pooled", "TCGA_COAD"
  )),
  labels = rev(c(
    "GSE discovery",
    "GSE predefined validation",
    "GSE pooled sensitivity",
    "TCGA-COAD independent cohort"
  ))
)]

p_forest_os <- ggplot(
  forest_os,
  aes(
    x = hr_per_1sd,
    y = cohort_label,
    colour = cohort
  )
) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(
    aes(xmin = sd_ci_low, xmax = sd_ci_high),
    height = 0.15
  ) +
  geom_point(size = 3.0) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1-SD increase in IL17RB (log scale)",
    y = NULL,
    title = "Continuous IL17RB and overall survival",
    subtitle = "Univariable Cox regression; cohort-specific expression standardisation"
  ) +
  theme_publication(base_size = 10.5)

save_plot_png(
  p_forest_os,
  file.path(INDIVIDUAL_FIG_DIR, "IL17RB_continuous_OS_forest"),
  width = 7.2,
  height = 4.4
)


# ==============================================================================
# 9. SECONDARY GSE39582 RFS ANALYSIS FOR IL17RB
# ==============================================================================

log_msg("")
log_msg("---- Secondary IL17RB RFS analysis in GSE39582 ----")

il17rb_rfs_fits <- list(
  GSE_Discovery = fit_continuous_cox(
    id = gse_meta$sample_id[gse_discovery_rfs_idx],
    time = gse_meta$rfs_time_months[gse_discovery_rfs_idx],
    event = gse_meta$rfs_event[gse_discovery_rfs_idx],
    expr = gse_il17rb[gse_discovery_rfs_idx],
    cohort = "GSE_Discovery",
    endpoint = "RFS",
    gene = "IL17RB"
  ),
  GSE_Validation = fit_continuous_cox(
    id = gse_meta$sample_id[gse_validation_rfs_idx],
    time = gse_meta$rfs_time_months[gse_validation_rfs_idx],
    event = gse_meta$rfs_event[gse_validation_rfs_idx],
    expr = gse_il17rb[gse_validation_rfs_idx],
    cohort = "GSE_Validation",
    endpoint = "RFS",
    gene = "IL17RB"
  ),
  GSE_Pooled = fit_continuous_cox(
    id = gse_meta$sample_id[gse_pooled_rfs_idx],
    time = gse_meta$rfs_time_months[gse_pooled_rfs_idx],
    event = gse_meta$rfs_event[gse_pooled_rfs_idx],
    expr = gse_il17rb[gse_pooled_rfs_idx],
    cohort = "GSE_Pooled",
    endpoint = "RFS",
    gene = "IL17RB"
  )
)

il17rb_rfs_results <- rbindlist(
  lapply(il17rb_rfs_fits, `[[`, "result"),
  fill = TRUE
)

write_dt(
  il17rb_rfs_results,
  file.path(TABLE_DIR, "06_IL17RB_secondary_GSE_RFS_continuous_Cox.csv")
)


# ==============================================================================
# 10. PROPORTIONAL-HAZARDS DIAGNOSTICS
# ==============================================================================

log_msg("")
log_msg("---- Proportional-hazards diagnostics ----")

extract_ph <- function(fit_obj, cohort, endpoint) {
  if (is.null(fit_obj$fit_z)) {
    return(data.table(
      cohort = cohort,
      endpoint = endpoint,
      term = NA_character_,
      chisq = NA_real_,
      p = NA_real_,
      note = "No fitted model"
    ))
  }

  zph <- cox.zph(fit_obj$fit_z, transform = "km")
  ztab <- as.data.table(zph$table, keep.rownames = "term")

  # Cox.zph column names differ slightly across survival versions.
  chisq_col <- grep("^chisq$", names(ztab), ignore.case = TRUE, value = TRUE)
  p_col <- grep("^p$", names(ztab), ignore.case = TRUE, value = TRUE)

  data.table(
    cohort = cohort,
    endpoint = endpoint,
    term = ztab$term,
    chisq = if (length(chisq_col) == 1L) ztab[[chisq_col]] else NA_real_,
    p = if (length(p_col) == 1L) ztab[[p_col]] else NA_real_,
    note = ""
  )
}

ph_results <- rbindlist(c(
  lapply(names(il17rb_os_fits), function(nm) {
    extract_ph(il17rb_os_fits[[nm]], nm, "OS")
  }),
  lapply(names(il17rb_rfs_fits), function(nm) {
    extract_ph(il17rb_rfs_fits[[nm]], nm, "RFS")
  })
), fill = TRUE)

write_dt(
  ph_results,
  file.path(TABLE_DIR, "07_IL17RB_proportional_hazards_diagnostics.csv")
)


# ==============================================================================
# 11. NATURAL-CUBIC-SPLINE NON-LINEARITY CHECKS
# ==============================================================================

log_msg("")
log_msg("---- Natural-cubic-spline non-linearity checks ----")

fit_spline_check <- function(fit_obj, cohort, endpoint, spline_df = 3L) {
  d <- copy(fit_obj$data)

  if (nrow(d) < 20L || sum(d$event) < 5L || !"expr_z" %in% names(d)) {
    return(list(
      result = data.table(
        cohort = cohort,
        endpoint = endpoint,
        spline_df = spline_df,
        linear_loglik = NA_real_,
        spline_loglik = NA_real_,
        lrt_chisq = NA_real_,
        lrt_df = NA_real_,
        p_nonlinearity = NA_real_,
        note = "Insufficient fitted data"
      ),
      curve = NULL
    ))
  }

  # Build the spline basis once on the observed data so the same knots and
  # boundary knots are reused for prediction.
  basis <- splines::ns(d$expr_z, df = spline_df)
  b <- as.matrix(basis)
  colnames(b) <- paste0("ns", seq_len(ncol(b)))

  d_spline <- cbind(d, as.data.table(b))

  spline_terms <- paste(colnames(b), collapse = " + ")
  spline_formula <- as.formula(
    paste0("Surv(time, event) ~ ", spline_terms)
  )

  fit_spline <- coxph(
    spline_formula,
    data = d_spline,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  fit_linear <- fit_obj$fit_z

  ll_linear <- as.numeric(logLik(fit_linear))
  ll_spline <- as.numeric(logLik(fit_spline))
  df_linear <- attr(logLik(fit_linear), "df")
  df_spline_fit <- attr(logLik(fit_spline), "df")

  lrt <- 2 * (ll_spline - ll_linear)
  df_diff <- df_spline_fit - df_linear
  p_nonlin <- if (df_diff > 0) {
    pchisq(lrt, df = df_diff, lower.tail = FALSE)
  } else {
    NA_real_
  }

  # Relative HR curve using the cohort median expression as reference.
  grid <- seq(
    quantile(d$expr_z, 0.02, na.rm = TRUE),
    quantile(d$expr_z, 0.98, na.rm = TRUE),
    length.out = 200
  )

  ref <- median(d$expr_z, na.rm = TRUE)
  b_grid <- predict(basis, newx = grid)
  b_ref <- as.numeric(predict(basis, newx = ref))

  xdiff <- sweep(as.matrix(b_grid), 2, b_ref, FUN = "-")
  beta <- coef(fit_spline)
  V <- vcov(fit_spline)

  log_hr <- as.numeric(xdiff %*% beta)
  se_log_hr <- sqrt(rowSums((xdiff %*% V) * xdiff))

  curve <- data.table(
    cohort = cohort,
    endpoint = endpoint,
    expr_z = grid,
    hr = exp(log_hr),
    ci_low = exp(log_hr - 1.96 * se_log_hr),
    ci_high = exp(log_hr + 1.96 * se_log_hr),
    reference_expr_z = ref
  )

  list(
    result = data.table(
      cohort = cohort,
      endpoint = endpoint,
      spline_df = spline_df,
      linear_loglik = ll_linear,
      spline_loglik = ll_spline,
      lrt_chisq = lrt,
      lrt_df = df_diff,
      p_nonlinearity = p_nonlin,
      note = "Natural cubic spline compared with linear IL17RB term"
    ),
    curve = curve
  )
}

spline_objects_os <- lapply(
  names(il17rb_os_fits),
  function(nm) fit_spline_check(
    il17rb_os_fits[[nm]], nm, "OS", SPLINE_DF
  )
)
names(spline_objects_os) <- names(il17rb_os_fits)

spline_objects_rfs <- lapply(
  names(il17rb_rfs_fits),
  function(nm) fit_spline_check(
    il17rb_rfs_fits[[nm]], nm, "RFS", SPLINE_DF
  )
)
names(spline_objects_rfs) <- names(il17rb_rfs_fits)

spline_results <- rbindlist(c(
  lapply(spline_objects_os, `[[`, "result"),
  lapply(spline_objects_rfs, `[[`, "result")
), fill = TRUE)

write_dt(
  spline_results,
  file.path(TABLE_DIR, "08_IL17RB_nonlinearity_spline_LRT.csv")
)

all_spline_curves <- rbindlist(c(
  lapply(spline_objects_os, `[[`, "curve"),
  lapply(spline_objects_rfs, `[[`, "curve")
), fill = TRUE)

write_dt(
  all_spline_curves,
  file.path(TABLE_DIR, "09_IL17RB_spline_curve_data.csv")
)

for (i in seq_len(nrow(spline_results))) {
  cohort_name <- spline_results$cohort[i]
  endpoint_name <- spline_results$endpoint[i]

  curve <- all_spline_curves[
    cohort == cohort_name & endpoint == endpoint_name
  ]

  if (nrow(curve) == 0L) next

  p_nonlin <- spline_results$p_nonlinearity[i]

  this_colour <- cohort_colour(cohort_name)

  p <- ggplot(curve, aes(x = expr_z, y = hr)) +
    geom_ribbon(
      aes(ymin = ci_low, ymax = ci_high),
      fill = this_colour,
      alpha = 0.16
    ) +
    geom_line(
      linewidth = 0.9,
      colour = this_colour
    ) +
    geom_hline(yintercept = 1, linetype = 2) +
    scale_y_log10() +
    labs(
      x = "IL17RB expression (cohort-specific SD units)",
      y = "Relative hazard ratio (log scale)",
      title = paste0(
        "IL17RB spline check: ",
        gsub("_", " ", cohort_name),
        " — ", endpoint_name
      ),
      subtitle = paste0(
        "Natural cubic spline (df=", SPLINE_DF,
        "); non-linearity LRT P=", fmt_p(p_nonlin)
      )
    ) +
    theme_publication(base_size = 10.5)

  save_plot_png(
    p,
    file.path(
      SPLINE_FIG_DIR,
      paste0("IL17RB_spline_", cohort_name, "_", endpoint_name)
    ),
    width = 6.8,
    height = 5.0
  )
}


# ==============================================================================
# 12. INFLUENCE DIAGNOSTICS
# ==============================================================================

log_msg("")
log_msg("---- Influence diagnostics ----")

influence_one <- function(fit_obj, cohort, endpoint) {
  d <- copy(fit_obj$data)

  if (is.null(fit_obj$fit_z) || nrow(d) == 0L) {
    return(list(
      detail = data.table(),
      sensitivity = data.table(
        cohort = cohort,
        endpoint = endpoint,
        n_original = nrow(d),
        n_flagged = NA_integer_,
        threshold_abs_dfbetas = NA_real_,
        hr_per_1sd_original = NA_real_,
        p_original = NA_real_,
        hr_per_1sd_after_exclusion = NA_real_,
        ci_low_after_exclusion = NA_real_,
        ci_high_after_exclusion = NA_real_,
        p_after_exclusion = NA_real_
      )
    ))
  }

  fit <- fit_obj$fit_z

  # survival::residuals(..., type="dfbeta") gives approximate coefficient
  # changes. Divide by the coefficient SE to obtain a DFBETAS-like diagnostic.
  dfbeta_raw <- residuals(fit, type = "dfbeta")
  dfbeta_raw <- as.numeric(dfbeta_raw)

  coef_se <- sqrt(diag(vcov(fit)))[1]
  dfbetas <- dfbeta_raw / coef_se

  threshold <- INFLUENCE_FLAG_MULTIPLIER / sqrt(nrow(d))
  flagged <- abs(dfbetas) > threshold

  detail <- data.table(
    cohort = cohort,
    endpoint = endpoint,
    id = d$id,
    time = d$time,
    event = d$event,
    expression = d$expression,
    expr_z = d$expr_z,
    dfbeta = dfbeta_raw,
    dfbetas = dfbetas,
    threshold_abs_dfbetas = threshold,
    flagged = flagged
  )

  original <- fit_obj$result

  if (sum(flagged) > 0L && sum(!flagged) >= 20L) {
    d2 <- d[!flagged]

    refit <- coxph(
      Surv(time, event) ~ expr_z,
      data = d2,
      ties = "efron"
    )
    sr <- summary(refit)
    ci <- sr$conf.int[1, ]
    cf <- sr$coefficients[1, ]

    sensitivity <- data.table(
      cohort = cohort,
      endpoint = endpoint,
      n_original = nrow(d),
      n_flagged = sum(flagged),
      threshold_abs_dfbetas = threshold,
      hr_per_1sd_original = original$hr_per_1sd,
      p_original = original$sd_p,
      hr_per_1sd_after_exclusion = unname(ci["exp(coef)"]),
      ci_low_after_exclusion = unname(ci["lower .95"]),
      ci_high_after_exclusion = unname(ci["upper .95"]),
      p_after_exclusion = unname(cf["Pr(>|z|)"])
    )
  } else {
    sensitivity <- data.table(
      cohort = cohort,
      endpoint = endpoint,
      n_original = nrow(d),
      n_flagged = sum(flagged),
      threshold_abs_dfbetas = threshold,
      hr_per_1sd_original = original$hr_per_1sd,
      p_original = original$sd_p,
      hr_per_1sd_after_exclusion = original$hr_per_1sd,
      ci_low_after_exclusion = original$sd_ci_low,
      ci_high_after_exclusion = original$sd_ci_high,
      p_after_exclusion = original$sd_p
    )
  }

  list(detail = detail, sensitivity = sensitivity)
}

influence_os <- lapply(
  names(il17rb_os_fits),
  function(nm) influence_one(il17rb_os_fits[[nm]], nm, "OS")
)
names(influence_os) <- names(il17rb_os_fits)

influence_rfs <- lapply(
  names(il17rb_rfs_fits),
  function(nm) influence_one(il17rb_rfs_fits[[nm]], nm, "RFS")
)
names(influence_rfs) <- names(il17rb_rfs_fits)

influence_detail <- rbindlist(c(
  lapply(influence_os, `[[`, "detail"),
  lapply(influence_rfs, `[[`, "detail")
), fill = TRUE)

influence_sensitivity <- rbindlist(c(
  lapply(influence_os, `[[`, "sensitivity"),
  lapply(influence_rfs, `[[`, "sensitivity")
), fill = TRUE)

write_dt(
  influence_detail,
  file.path(TABLE_DIR, "10_IL17RB_influence_diagnostics_patient_level.csv")
)

write_dt(
  influence_sensitivity,
  file.path(TABLE_DIR, "11_IL17RB_influence_exclusion_sensitivity.csv")
)


# ==============================================================================
# 13. OUTCOME-INDEPENDENT CUTPOINT SENSITIVITY
# ==============================================================================

log_msg("")
log_msg("---- Outcome-independent IL17RB cutpoint sensitivity ----")

make_groups <- function(expression, method, seed = RANDOM_SEED) {
  x <- as.numeric(expression)

  if (any(!is.finite(x))) {
    fail("Cutpoint grouping received non-finite expression values.")
  }

  if (method == "median") {
    med <- median(x)
    group <- ifelse(x <= med, "Low", "High")
    group <- factor(group, levels = c("Low", "High"))

    threshold <- data.table(
      method = method,
      parameter = "median",
      value = med,
      note = "Low <= median; High > median; ties retained in Low"
    )

  } else if (method == "tertiles") {
    # Rank-based quantile groups preserve exact ties by assigning tied values
    # the same average rank. Group sizes may therefore differ slightly.
    p_rank <- rank(x, ties.method = "average") / (length(x) + 1)
    group <- ifelse(
      p_rank <= 1/3, "T1",
      ifelse(p_rank <= 2/3, "T2", "T3")
    )
    group <- factor(group, levels = c("T1", "T2", "T3"))

    q <- quantile(x, probs = c(1/3, 2/3), names = FALSE)
    threshold <- data.table(
      method = method,
      parameter = c("nominal_33.3_percentile", "nominal_66.7_percentile"),
      value = q,
      note = "Groups assigned using average empirical ranks to avoid arbitrary splitting of exact ties"
    )

  } else if (method == "quartiles") {
    p_rank <- rank(x, ties.method = "average") / (length(x) + 1)
    group <- ifelse(
      p_rank <= 0.25, "Q1",
      ifelse(
        p_rank <= 0.50, "Q2",
        ifelse(p_rank <= 0.75, "Q3", "Q4")
      )
    )
    group <- factor(group, levels = c("Q1", "Q2", "Q3", "Q4"))

    q <- quantile(x, probs = c(0.25, 0.50, 0.75), names = FALSE)
    threshold <- data.table(
      method = method,
      parameter = c(
        "nominal_25_percentile",
        "nominal_50_percentile",
        "nominal_75_percentile"
      ),
      value = q,
      note = "Groups assigned using average empirical ranks to avoid arbitrary splitting of exact ties"
    )

  } else if (method == "kmeans2") {
    set.seed(seed)
    km <- kmeans(
      matrix(x, ncol = 1),
      centers = 2,
      nstart = 100,
      iter.max = 100
    )

    means <- tapply(x, km$cluster, mean)
    low_cluster <- as.integer(names(which.min(means)))
    high_cluster <- as.integer(names(which.max(means)))

    group <- ifelse(
      km$cluster == low_cluster,
      "Low",
      ifelse(km$cluster == high_cluster, "High", NA_character_)
    )
    group <- factor(group, levels = c("Low", "High"))

    threshold <- data.table(
      method = method,
      parameter = c("Low_cluster_mean", "High_cluster_mean"),
      value = c(
        mean(x[group == "Low"]),
        mean(x[group == "High"])
      ),
      note = paste0(
        "k=2; expression only; nstart=100; seed=", seed,
        "; clusters relabelled by mean expression"
      )
    )

  } else {
    fail("Unknown grouping method: ", method)
  }

  if (length(unique(na.omit(group))) < 2L) {
    fail("Grouping method ", method, " produced fewer than two groups.")
  }

  list(group = group, threshold = threshold)
}

analyse_grouped_survival <- function(
  id,
  time,
  event,
  expression,
  cohort,
  endpoint,
  method,
  time_to_years
) {
  grp_obj <- make_groups(expression, method)

  d <- data.table(
    id = as.character(id),
    time = as.numeric(time),
    time_years = as.numeric(time) * time_to_years,
    event = as.integer(event),
    expression = as.numeric(expression),
    group = grp_obj$group
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      is.finite(expression) &
      event %in% c(0L, 1L) &
      !is.na(group)
  ]

  d[, group := droplevels(group)]

  if (nlevels(d$group) < 2L) {
    fail(
      "After filtering, ", cohort, " ", endpoint, " ", method,
      " has fewer than two groups."
    )
  }

  sf <- survfit(Surv(time_years, event) ~ group, data = d)
  sdif <- survdiff(Surv(time_years, event) ~ group, data = d)

  logrank_df <- length(sdif$n) - 1L
  logrank_p <- pchisq(
    sdif$chisq,
    df = logrank_df,
    lower.tail = FALSE
  )

  cfit <- coxph(
    Surv(time, event) ~ group,
    data = d,
    ties = "efron"
  )
  cs <- summary(cfit)

  cox_table <- if (nrow(cs$coefficients) > 0L) {
    data.table(
      cohort = cohort,
      endpoint = endpoint,
      method = method,
      reference_group = levels(d$group)[1],
      comparison = rownames(cs$coefficients),
      hr = cs$conf.int[, "exp(coef)"],
      ci_low = cs$conf.int[, "lower .95"],
      ci_high = cs$conf.int[, "upper .95"],
      p = cs$coefficients[, "Pr(>|z|)"],
      logrank_chisq = sdif$chisq,
      logrank_df = logrank_df,
      logrank_p = logrank_p
    )
  } else {
    data.table()
  }

  # Group counts/events.
  group_counts <- d[, .(
    n = .N,
    events = sum(event == 1L),
    expression_median = median(expression),
    expression_min = min(expression),
    expression_max = max(expression)
  ), by = group]
  group_counts[, `:=`(
    cohort = cohort,
    endpoint = endpoint,
    method = method
  )]

  # Number at risk at fixed years.
  risk_summary <- summary(
    sf,
    times = KM_RISK_TIMES_YEARS,
    extend = TRUE
  )

  risk_table <- data.table(
    cohort = cohort,
    endpoint = endpoint,
    method = method,
    time_years = risk_summary$time,
    group = sub("^group=", "", as.character(risk_summary$strata)),
    n_risk = risk_summary$n.risk,
    n_event = risk_summary$n.event
  )

  thresholds <- copy(grp_obj$threshold)
  thresholds[, `:=`(
    cohort = cohort,
    endpoint = endpoint
  )]

  assignments <- d[, .(
    cohort = cohort,
    endpoint = endpoint,
    method = method,
    id,
    expression,
    group
  )]

  list(
    data = d,
    survfit = sf,
    cox_table = cox_table,
    group_counts = group_counts,
    risk_table = risk_table,
    thresholds = thresholds,
    assignments = assignments,
    logrank_p = logrank_p
  )
}

plot_km <- function(obj, cohort, endpoint, method) {
  sf <- obj$survfit
  ss <- summary(sf)

  plot_dt <- data.table(
    time = ss$time,
    surv = ss$surv,
    lower = ss$lower,
    upper = ss$upper,
    strata = sub("^group=", "", as.character(ss$strata))
  )

  strata_levels <- unique(plot_dt$strata)

  pal <- KM_COLOURS[
    seq_len(
      min(
        length(strata_levels),
        length(KM_COLOURS)
      )
    )
  ]

  if (length(strata_levels) > length(pal)) {
    pal <- grDevices::hcl.colors(
      length(strata_levels),
      palette = "Dark 3"
    )
  }

  names(pal) <- strata_levels

  p <- ggplot(
    plot_dt,
    aes(
      x = time,
      y = surv,
      group = strata,
      colour = strata,
      linetype = strata
    )
  ) +
    geom_step(linewidth = 0.95) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_colour_manual(values = pal) +
    labs(
      x = "Time (years)",
      y = "Survival probability",
      colour = "Group",
      linetype = "Group",
      title = paste0(
        "IL17RB ", endpoint, ": ",
        gsub("_", " ", cohort),
        " — ", method
      ),
      subtitle = paste0(
        "Log-rank P=", fmt_p(obj$logrank_p),
        "; grouping is sensitivity/descriptive"
      )
    ) +
    theme_publication(base_size = 10.5)

  p
}

# OS grouping analyses for all four OS cohorts.
os_group_inputs <- list(
  GSE_Discovery = list(
    id = gse_meta$sample_id[gse_discovery_idx],
    time = gse_meta$os_time_months[gse_discovery_idx],
    event = gse_meta$os_event[gse_discovery_idx],
    expression = gse_il17rb[gse_discovery_idx],
    time_to_years = 1 / 12
  ),
  GSE_Validation = list(
    id = gse_meta$sample_id[gse_validation_idx],
    time = gse_meta$os_time_months[gse_validation_idx],
    event = gse_meta$os_event[gse_validation_idx],
    expression = gse_il17rb[gse_validation_idx],
    time_to_years = 1 / 12
  ),
  GSE_Pooled = list(
    id = gse_meta$sample_id[gse_pooled_idx],
    time = gse_meta$os_time_months[gse_pooled_idx],
    event = gse_meta$os_event[gse_pooled_idx],
    expression = gse_il17rb[gse_pooled_idx],
    time_to_years = 1 / 12
  ),
  TCGA_COAD = list(
    id = tcga_meta$patient_id[tcga_os_idx],
    time = tcga_meta$os_time_days[tcga_os_idx],
    event = tcga_meta$os_event[tcga_os_idx],
    expression = tcga_il17rb[tcga_os_idx],
    time_to_years = 1 / 365.25
  )
)

group_methods <- c("median", "tertiles", "quartiles", "kmeans2")
group_results <- list()
counter <- 0L

for (cohort_name in names(os_group_inputs)) {
  inp <- os_group_inputs[[cohort_name]]

  for (method_name in group_methods) {
    counter <- counter + 1L

    obj <- analyse_grouped_survival(
      id = inp$id,
      time = inp$time,
      event = inp$event,
      expression = inp$expression,
      cohort = cohort_name,
      endpoint = "OS",
      method = method_name,
      time_to_years = inp$time_to_years
    )

    group_results[[counter]] <- obj

    p <- plot_km(obj, cohort_name, "OS", method_name)
    save_plot_png(
      p,
      file.path(
        KM_FIG_DIR,
        paste0("IL17RB_KM_", cohort_name, "_OS_", method_name)
      ),
      width = 6.8,
      height = 5.2
    )
  }
}

cutpoint_cox <- rbindlist(
  lapply(group_results, `[[`, "cox_table"),
  fill = TRUE
)
cutpoint_counts <- rbindlist(
  lapply(group_results, `[[`, "group_counts"),
  fill = TRUE
)
cutpoint_risk <- rbindlist(
  lapply(group_results, `[[`, "risk_table"),
  fill = TRUE
)
cutpoint_thresholds <- rbindlist(
  lapply(group_results, `[[`, "thresholds"),
  fill = TRUE
)
cutpoint_assignments <- rbindlist(
  lapply(group_results, `[[`, "assignments"),
  fill = TRUE
)

write_dt(
  cutpoint_cox,
  file.path(TABLE_DIR, "12_IL17RB_OS_cutpoint_sensitivity_Cox_logrank.csv")
)
write_dt(
  cutpoint_counts,
  file.path(TABLE_DIR, "13_IL17RB_OS_cutpoint_group_counts.csv")
)
write_dt(
  cutpoint_thresholds,
  file.path(TABLE_DIR, "14_IL17RB_OS_cutpoint_definitions.csv")
)
write_dt(
  cutpoint_risk,
  file.path(TABLE_DIR, "15_IL17RB_OS_KM_number_at_risk.csv")
)
write_dt(
  cutpoint_assignments,
  file.path(TABLE_DIR, "16_IL17RB_OS_cutpoint_group_assignments.csv")
)


# ==============================================================================
# 14. GSE RFS MEDIAN KM AS A SECONDARY SENSITIVITY ANALYSIS
# ==============================================================================

log_msg("")
log_msg("---- Secondary GSE IL17RB RFS median-group KM analysis ----")

rfs_group_inputs <- list(
  GSE_Discovery = list(
    id = gse_meta$sample_id[gse_discovery_rfs_idx],
    time = gse_meta$rfs_time_months[gse_discovery_rfs_idx],
    event = gse_meta$rfs_event[gse_discovery_rfs_idx],
    expression = gse_il17rb[gse_discovery_rfs_idx]
  ),
  GSE_Validation = list(
    id = gse_meta$sample_id[gse_validation_rfs_idx],
    time = gse_meta$rfs_time_months[gse_validation_rfs_idx],
    event = gse_meta$rfs_event[gse_validation_rfs_idx],
    expression = gse_il17rb[gse_validation_rfs_idx]
  ),
  GSE_Pooled = list(
    id = gse_meta$sample_id[gse_pooled_rfs_idx],
    time = gse_meta$rfs_time_months[gse_pooled_rfs_idx],
    event = gse_meta$rfs_event[gse_pooled_rfs_idx],
    expression = gse_il17rb[gse_pooled_rfs_idx]
  )
)

rfs_group_results <- list()
counter <- 0L

for (cohort_name in names(rfs_group_inputs)) {
  inp <- rfs_group_inputs[[cohort_name]]
  counter <- counter + 1L

  obj <- analyse_grouped_survival(
    id = inp$id,
    time = inp$time,
    event = inp$event,
    expression = inp$expression,
    cohort = cohort_name,
    endpoint = "RFS",
    method = "median",
    time_to_years = 1 / 12
  )

  rfs_group_results[[counter]] <- obj

  p <- plot_km(obj, cohort_name, "RFS", "median")
  save_plot_png(
    p,
    file.path(
      KM_FIG_DIR,
      paste0("IL17RB_KM_", cohort_name, "_RFS_median")
    ),
    width = 6.8,
    height = 5.2
  )
}

write_dt(
  rbindlist(lapply(rfs_group_results, `[[`, "cox_table"), fill = TRUE),
  file.path(TABLE_DIR, "17_IL17RB_GSE_RFS_median_Cox_logrank.csv")
)
write_dt(
  rbindlist(lapply(rfs_group_results, `[[`, "risk_table"), fill = TRUE),
  file.path(TABLE_DIR, "18_IL17RB_GSE_RFS_KM_number_at_risk.csv")
)



# ==============================================================================
# 15. FOCUSED TCGA NON-LINEARITY CONFIRMATION (INTEGRATED FORMER SCRIPT 02a)
# ==============================================================================

log_msg("")
log_msg("---- Focused TCGA null / linear / spline confirmation ----")

tcga_nl_d <- data.table(
  patient_id = tcga_meta$patient_id[tcga_os_idx],
  time_days = as.numeric(tcga_meta$os_time_days[tcga_os_idx]),
  event = as.integer(tcga_meta$os_event[tcga_os_idx]),
  il17rb = as.numeric(tcga_il17rb[tcga_os_idx])
)

tcga_nl_d <- tcga_nl_d[
  is.finite(time_days) &
    time_days >= 0 &
    event %in% c(0L, 1L) &
    is.finite(il17rb)
]

if (nrow(tcga_nl_d) != length(tcga_os_idx)) {
  fail(
    "TCGA focused non-linearity cohort differs from the Script-02 TCGA ",
    "OS cohort after expression filtering."
  )
}

tcga_expr_mean <- mean(tcga_nl_d$il17rb)
tcga_expr_sd <- sd(tcga_nl_d$il17rb)

if (!is.finite(tcga_expr_sd) || tcga_expr_sd <= 0) {
  fail("TCGA IL17RB expression SD is zero or undefined.")
}

tcga_nl_d[
  ,
  il17rb_z := (il17rb - tcga_expr_mean) / tcga_expr_sd
]

tcga_nl_accounting <- data.table(
  dataset = "TCGA-COAD",
  analysis_role = "Independent external cohort",
  n = nrow(tcga_nl_d),
  events = sum(tcga_nl_d$event == 1L),
  censored = sum(tcga_nl_d$event == 0L),
  il17rb_gene_id = tcga_il17rb_id,
  expression_scale = "log2(TPM + 1)",
  expression_mean = tcga_expr_mean,
  expression_sd = tcga_expr_sd
)

write_dt(
  tcga_nl_accounting,
  file.path(
    TABLE_DIR,
    "19_TCGA_IL17RB_nonlinearity_cohort_accounting.csv"
  )
)

tcga_m0 <- coxph(
  Surv(time_days, event) ~ 1,
  data = tcga_nl_d,
  ties = "efron"
)

tcga_m1 <- coxph(
  Surv(time_days, event) ~ il17rb_z,
  data = tcga_nl_d,
  ties = "efron",
  x = TRUE,
  model = TRUE
)

tcga_spline_basis <- splines::ns(
  tcga_nl_d$il17rb_z,
  df = SPLINE_DF
)

tcga_spline_matrix <- as.matrix(tcga_spline_basis)
colnames(tcga_spline_matrix) <- paste0(
  "ns",
  seq_len(ncol(tcga_spline_matrix))
)

tcga_nl_spline_d <- cbind(
  tcga_nl_d,
  as.data.table(tcga_spline_matrix)
)

tcga_spline_terms <- paste(
  colnames(tcga_spline_matrix),
  collapse = " + "
)

tcga_m2_formula <- as.formula(
  paste0(
    "Surv(time_days, event) ~ ",
    tcga_spline_terms
  )
)

tcga_m2 <- coxph(
  tcga_m2_formula,
  data = tcga_nl_spline_d,
  ties = "efron",
  x = TRUE,
  model = TRUE
)

get_ll <- function(model) {
  ll <- logLik(model)

  list(
    loglik = as.numeric(ll),
    df = attr(ll, "df")
  )
}

lrt_compare <- function(
  smaller_name,
  larger_name,
  smaller_model,
  larger_model,
  interpretation
) {
  ll0 <- get_ll(smaller_model)
  ll1 <- get_ll(larger_model)

  chisq <- 2 * (
    ll1$loglik -
      ll0$loglik
  )

  df_diff <- ll1$df - ll0$df

  p <- if (df_diff > 0L) {
    pchisq(
      chisq,
      df = df_diff,
      lower.tail = FALSE
    )
  } else {
    NA_real_
  }

  data.table(
    comparison = paste0(
      larger_name,
      " vs ",
      smaller_name
    ),
    smaller_model = smaller_name,
    larger_model = larger_name,
    smaller_loglik = ll0$loglik,
    larger_loglik = ll1$loglik,
    lrt_chisq = chisq,
    df = df_diff,
    p = p,
    interpretation = interpretation
  )
}

tcga_lrt_results <- rbindlist(
  list(
    lrt_compare(
      "Null",
      "Linear IL17RB",
      tcga_m0,
      tcga_m1,
      "Global evidence for a linear IL17RB-OS association"
    ),
    lrt_compare(
      "Null",
      paste0(
        "Spline IL17RB df=",
        SPLINE_DF
      ),
      tcga_m0,
      tcga_m2,
      "Global evidence for an IL17RB-OS association allowing non-linearity"
    ),
    lrt_compare(
      "Linear IL17RB",
      paste0(
        "Spline IL17RB df=",
        SPLINE_DF
      ),
      tcga_m1,
      tcga_m2,
      "Evidence that the spline improves fit beyond a simple linear term"
    )
  )
)

write_dt(
  tcga_lrt_results,
  file.path(
    TABLE_DIR,
    "20_TCGA_IL17RB_global_and_nonlinearity_LRT.csv"
  )
)

tcga_linear_summary <- summary(tcga_m1)

tcga_linear_hr <- unname(
  tcga_linear_summary$conf.int[
    1,
    "exp(coef)"
  ]
)

tcga_linear_ci_low <- unname(
  tcga_linear_summary$conf.int[
    1,
    "lower .95"
  ]
)

tcga_linear_ci_high <- unname(
  tcga_linear_summary$conf.int[
    1,
    "upper .95"
  ]
)

tcga_linear_p <- unname(
  tcga_linear_summary$coefficients[
    1,
    "Pr(>|z|)"
  ]
)

tcga_model_fit <- data.table(
  model = c(
    "Null",
    "Linear IL17RB",
    paste0(
      "Natural cubic spline IL17RB (df=",
      SPLINE_DF,
      ")"
    )
  ),
  model_df = c(
    attr(logLik(tcga_m0), "df"),
    attr(logLik(tcga_m1), "df"),
    attr(logLik(tcga_m2), "df")
  ),
  loglik = c(
    as.numeric(logLik(tcga_m0)),
    as.numeric(logLik(tcga_m1)),
    as.numeric(logLik(tcga_m2))
  ),
  AIC = c(
    AIC(tcga_m0),
    AIC(tcga_m1),
    AIC(tcga_m2)
  ),
  n = nrow(tcga_nl_d),
  events = sum(tcga_nl_d$event == 1L)
)

write_dt(
  tcga_model_fit,
  file.path(
    TABLE_DIR,
    "21_TCGA_IL17RB_model_fit_comparison.csv"
  )
)

extract_zph_final <- function(
  zph_object,
  model_name
) {
  zz <- as.data.table(
    zph_object$table,
    keep.rownames = "term"
  )

  chisq_col <- grep(
    "^chisq$",
    names(zz),
    ignore.case = TRUE,
    value = TRUE
  )

  p_col <- grep(
    "^p$",
    names(zz),
    ignore.case = TRUE,
    value = TRUE
  )

  data.table(
    model = model_name,
    term = zz$term,
    chisq = if (
      length(chisq_col) == 1L
    ) {
      zz[[chisq_col]]
    } else {
      NA_real_
    },
    p = if (
      length(p_col) == 1L
    ) {
      zz[[p_col]]
    } else {
      NA_real_
    }
  )
}

tcga_ph_focused <- rbind(
  extract_zph_final(
    cox.zph(
      tcga_m1,
      transform = "km"
    ),
    "Linear IL17RB"
  ),
  extract_zph_final(
    cox.zph(
      tcga_m2,
      transform = "km"
    ),
    paste0(
      "Spline IL17RB df=",
      SPLINE_DF
    )
  ),
  fill = TRUE
)

write_dt(
  tcga_ph_focused,
  file.path(
    TABLE_DIR,
    "22_TCGA_IL17RB_focused_PH_diagnostics.csv"
  )
)

# Spline relative hazard curve on the raw TCGA expression scale.
tcga_grid_z <- seq(
  quantile(
    tcga_nl_d$il17rb_z,
    0.01,
    na.rm = TRUE
  ),
  quantile(
    tcga_nl_d$il17rb_z,
    0.99,
    na.rm = TRUE
  ),
  length.out = 300
)

tcga_reference_z <- median(
  tcga_nl_d$il17rb_z,
  na.rm = TRUE
)

tcga_reference_raw <- median(
  tcga_nl_d$il17rb,
  na.rm = TRUE
)

tcga_basis_grid <- predict(
  tcga_spline_basis,
  newx = tcga_grid_z
)

tcga_basis_ref <- as.numeric(
  predict(
    tcga_spline_basis,
    newx = tcga_reference_z
  )
)

tcga_xdiff <- sweep(
  as.matrix(tcga_basis_grid),
  2,
  tcga_basis_ref,
  FUN = "-"
)

tcga_beta <- coef(tcga_m2)
tcga_V <- vcov(tcga_m2)

tcga_log_hr <- as.numeric(
  tcga_xdiff %*% tcga_beta
)

tcga_se_log_hr <- sqrt(
  rowSums(
    (
      tcga_xdiff %*%
        tcga_V
    ) *
      tcga_xdiff
  )
)

tcga_curve <- data.table(
  il17rb_z = tcga_grid_z,
  il17rb_log2_tpm1 =
    tcga_grid_z *
      tcga_expr_sd +
      tcga_expr_mean,
  hr_relative_to_median =
    exp(tcga_log_hr),
  ci_low =
    exp(
      tcga_log_hr -
        1.96 *
        tcga_se_log_hr
    ),
  ci_high =
    exp(
      tcga_log_hr +
        1.96 *
        tcga_se_log_hr
    ),
  reference_z =
    tcga_reference_z,
  reference_log2_tpm1 =
    tcga_reference_raw
)

write_dt(
  tcga_curve,
  file.path(
    TABLE_DIR,
    "23_TCGA_IL17RB_spline_curve_data.csv"
  )
)

tcga_percentile_probs <- c(
  0.10,
  0.25,
  0.50,
  0.75,
  0.90
)

tcga_percentile_z <- as.numeric(
  quantile(
    tcga_nl_d$il17rb_z,
    probs = tcga_percentile_probs,
    na.rm = TRUE,
    names = FALSE
  )
)

tcga_percentile_basis <- predict(
  tcga_spline_basis,
  newx = tcga_percentile_z
)

tcga_percentile_xdiff <- sweep(
  as.matrix(tcga_percentile_basis),
  2,
  tcga_basis_ref,
  FUN = "-"
)

tcga_percentile_log_hr <- as.numeric(
  tcga_percentile_xdiff %*%
    tcga_beta
)

tcga_percentile_se <- sqrt(
  rowSums(
    (
      tcga_percentile_xdiff %*%
        tcga_V
    ) *
      tcga_percentile_xdiff
  )
)

tcga_percentile_results <- data.table(
  percentile = paste0(
    as.integer(
      tcga_percentile_probs * 100
    ),
    "th"
  ),
  il17rb_z = tcga_percentile_z,
  il17rb_log2_tpm1 =
    tcga_percentile_z *
      tcga_expr_sd +
      tcga_expr_mean,
  hr_relative_to_median =
    exp(
      tcga_percentile_log_hr
    ),
  ci_low =
    exp(
      tcga_percentile_log_hr -
        1.96 *
        tcga_percentile_se
    ),
  ci_high =
    exp(
      tcga_percentile_log_hr +
        1.96 *
        tcga_percentile_se
    )
)

write_dt(
  tcga_percentile_results,
  file.path(
    TABLE_DIR,
    "24_TCGA_IL17RB_spline_percentile_HRs.csv"
  )
)

tcga_global_linear_p <- tcga_lrt_results[
  comparison == "Linear IL17RB vs Null",
  p
]

tcga_global_spline_p <- tcga_lrt_results[
  comparison ==
    paste0(
      "Spline IL17RB df=",
      SPLINE_DF,
      " vs Null"
    ),
  p
]

tcga_nonlinear_p <- tcga_lrt_results[
  comparison ==
    paste0(
      "Spline IL17RB df=",
      SPLINE_DF,
      " vs Linear IL17RB"
    ),
  p
]

p_tcga_spline <- ggplot(
  tcga_curve,
  aes(
    x = il17rb_log2_tpm1,
    y = hr_relative_to_median
  )
) +
  geom_ribbon(
    aes(
      ymin = ci_low,
      ymax = ci_high
    ),
    fill = COL_TCGA,
    alpha = 0.16
  ) +
  geom_line(
    linewidth = 1.0,
    colour = COL_TCGA
  ) +
  geom_hline(
    yintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_vline(
    xintercept = tcga_reference_raw,
    linetype = 3,
    colour = COL_GREY
  ) +
  geom_rug(
    data = tcga_nl_d,
    aes(
      x = il17rb,
      y = NULL
    ),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.14,
    colour = COL_TCGA
  ) +
  scale_y_log10() +
  labs(
    x = "IL17RB expression, log2(TPM + 1)",
    y = "Hazard ratio relative to median IL17RB",
    title =
      "TCGA-COAD: nonlinear IL17RB–OS association",
    subtitle = paste0(
      "Global spline P=",
      fmt_p(tcga_global_spline_p),
      "; non-linearity P=",
      fmt_p(tcga_nonlinear_p)
    )
  ) +
  theme_publication(base_size = 10.5)

save_plot_png(
  p_tcga_spline,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "TCGA_IL17RB_OS_natural_spline_confirmation"
  ),
  width = 7.2,
  height = 5.4
)

tcga_linear_beta <- coef(
  tcga_m1
)[["il17rb_z"]]

tcga_linear_v <- vcov(
  tcga_m1
)[1, 1]

tcga_linear_grid_log_hr <-
  tcga_linear_beta *
    (
      tcga_grid_z -
        tcga_reference_z
    )

tcga_linear_grid_se <-
  abs(
    tcga_grid_z -
      tcga_reference_z
  ) *
    sqrt(
      tcga_linear_v
    )

tcga_linear_curve <- data.table(
  il17rb_z = tcga_grid_z,
  il17rb_log2_tpm1 =
    tcga_grid_z *
      tcga_expr_sd +
      tcga_expr_mean,
  hr =
    exp(
      tcga_linear_grid_log_hr
    ),
  ci_low =
    exp(
      tcga_linear_grid_log_hr -
        1.96 *
        tcga_linear_grid_se
    ),
  ci_high =
    exp(
      tcga_linear_grid_log_hr +
        1.96 *
        tcga_linear_grid_se
    ),
  model = "Linear"
)

tcga_spline_curve_plot <- tcga_curve[
  ,
  .(
    il17rb_z,
    il17rb_log2_tpm1,
    hr = hr_relative_to_median,
    ci_low,
    ci_high,
    model = "Natural spline"
  )
]

tcga_comparison_curve <- rbind(
  tcga_linear_curve,
  tcga_spline_curve_plot
)

write_dt(
  tcga_comparison_curve,
  file.path(
    TABLE_DIR,
    "25_TCGA_IL17RB_linear_vs_spline_curve_data.csv"
  )
)

p_tcga_compare <- ggplot(
  tcga_comparison_curve,
  aes(
    x = il17rb_log2_tpm1,
    y = hr,
    colour = model,
    linetype = model
  )
) +
  geom_line(
    linewidth = 1.0
  ) +
  geom_hline(
    yintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_vline(
    xintercept = tcga_reference_raw,
    linetype = 3,
    colour = COL_GREY
  ) +
  scale_colour_manual(
    values = c(
      "Linear" = COL_PURPLE,
      "Natural spline" = COL_TCGA
    )
  ) +
  scale_y_log10() +
  labs(
    x = "IL17RB expression, log2(TPM + 1)",
    y = "Hazard ratio relative to median IL17RB",
    colour = "Model",
    linetype = "Model",
    title =
      "TCGA-COAD: linear versus nonlinear IL17RB model",
    subtitle = paste0(
      "Linear Wald P=",
      fmt_p(tcga_linear_p),
      "; spline-vs-linear P=",
      fmt_p(tcga_nonlinear_p)
    )
  ) +
  theme_publication(base_size = 10.5)

save_plot_png(
  p_tcga_compare,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "TCGA_IL17RB_OS_linear_vs_spline"
  ),
  width = 7.2,
  height = 5.4
)

tcga_interpretation_table <- data.table(
  question = c(
    "Is a simple linear IL17RB term associated with OS?",
    "Is IL17RB associated with OS when non-linearity is allowed?",
    "Does the spline fit better than the simple linear term?"
  ),
  statistical_test = c(
    "Linear Cox vs null likelihood-ratio test",
    paste0(
      "Natural cubic spline Cox (df=",
      SPLINE_DF,
      ") vs null likelihood-ratio test"
    ),
    paste0(
      "Natural cubic spline Cox (df=",
      SPLINE_DF,
      ") vs linear Cox likelihood-ratio test"
    )
  ),
  p = c(
    tcga_global_linear_p,
    tcga_global_spline_p,
    tcga_nonlinear_p
  ),
  supported_at_0_05 = c(
    !is.na(tcga_global_linear_p) &&
      tcga_global_linear_p < 0.05,
    !is.na(tcga_global_spline_p) &&
      tcga_global_spline_p < 0.05,
    !is.na(tcga_nonlinear_p) &&
      tcga_nonlinear_p < 0.05
  )
)

write_dt(
  tcga_interpretation_table,
  file.path(
    TABLE_DIR,
    "26_TCGA_IL17RB_nonlinearity_interpretation.csv"
  )
)


# ==============================================================================
# 16. FINAL COLOUR FIGURES: INDIVIDUAL + COMPOSITE
# ==============================================================================

log_msg("")
log_msg("---- Creating final colour publication figures ----")

# --------------------------------------------------------------------------
# 16.1 Rebuild coloured family-screen individual panels and composite
# --------------------------------------------------------------------------

family_plot_list <- list()

for (cohort_name in c(
  "GSE_Discovery",
  "GSE_Validation",
  "GSE_Pooled",
  "TCGA_COAD"
)) {
  dd <- family_screen[
    cohort == cohort_name &
      is.finite(hr_per_1sd) &
      is.finite(sd_ci_low) &
      is.finite(sd_ci_high)
  ]

  dd[
    ,
    gene_plot := factor(
      gene,
      levels = rev(IL17_FAMILY)
    )
  ]

  dd[
    ,
    bh_significant := factor(
      ifelse(
        !is.na(bh_q) &
          bh_q < 0.05,
        "BH q < 0.05",
        "BH q \u2265 0.05"
      ),
      levels = c(
        "BH q < 0.05",
        "BH q \u2265 0.05"
      )
    )
  ]

  p_family <- ggplot(
    dd,
    aes(
      x = hr_per_1sd,
      y = gene_plot,
      colour = bh_significant,
      shape = bh_significant
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = 2,
      colour = COL_GREY
    ) +
    geom_errorbarh(
      aes(
        xmin = sd_ci_low,
        xmax = sd_ci_high
      ),
      height = 0.16,
      linewidth = 0.55
    ) +
    geom_point(
      size = 2.8
    ) +
    scale_colour_manual(
      values = c(
        "BH q < 0.05" = COL_ORANGE,
        "BH q \u2265 0.05" = COL_BLUE
      )
    ) +
    scale_x_log10() +
    labs(
      x = "HR per 1-SD increase",
      y = NULL,
      colour = NULL,
      shape = NULL,
      title = gsub(
        "_",
        " ",
        cohort_name
      ),
      subtitle =
        "BH correction across 11 prespecified IL-17-family genes"
    ) +
    theme_publication(base_size = 10)

  family_plot_list[[cohort_name]] <- p_family

  save_plot_png(
    p_family,
    file.path(
      INDIVIDUAL_FIG_DIR,
      paste0(
        "IL17_family_OS_screen_",
        cohort_name
      )
    ),
    width = 7.2,
    height = 5.6
  )
}

p_family_composite <-
  (
    family_plot_list$GSE_Discovery +
      family_plot_list$GSE_Validation
  ) /
  (
    family_plot_list$GSE_Pooled +
      family_plot_list$TCGA_COAD
  ) +
  plot_annotation(
    title =
      "IL-17-family continuous overall-survival screening",
    subtitle =
      "Hazard ratios are per cohort-specific 1-SD increase; BH correction performed separately within each cohort",
    tag_levels = "A"
  )

family_composite_path <- save_plot_png(
  p_family_composite,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Supp_Figure_02_IL17_family_screen"
  ),
  width = 12.0,
  height = 9.0
)

# --------------------------------------------------------------------------
# 16.2 Primary IL17RB OS forest
# --------------------------------------------------------------------------

os_plot_data <- copy(
  il17rb_os_results
)[
  is.finite(hr_per_1sd) &
    is.finite(sd_ci_low) &
    is.finite(sd_ci_high)
]

os_plot_data[
  ,
  cohort_display := factor(
    cohort,
    levels = rev(
      c(
        "GSE_Discovery",
        "GSE_Validation",
        "GSE_Pooled",
        "TCGA_COAD"
      )
    ),
    labels = rev(
      c(
        "GSE discovery",
        "GSE predefined validation",
        "GSE pooled sensitivity",
        "TCGA-COAD independent cohort"
      )
    )
  )
]

p_os_forest_final <- ggplot(
  os_plot_data,
  aes(
    x = hr_per_1sd,
    y = cohort_display,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbarh(
    aes(
      xmin = sd_ci_low,
      xmax = sd_ci_high
    ),
    height = 0.16,
    linewidth = 0.65
  ) +
  geom_point(
    size = 3.1
  ) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    title =
      "Continuous IL17RB and overall survival",
    subtitle =
      "Univariable Cox regression; cohort-specific expression standardisation"
  ) +
  theme_publication(base_size = 10.5)

save_plot_png(
  p_os_forest_final,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_continuous_OS_forest_final"
  ),
  width = 7.4,
  height = 4.8
)

# --------------------------------------------------------------------------
# 16.3 Secondary RFS forest
# --------------------------------------------------------------------------

rfs_plot_data <- copy(
  il17rb_rfs_results
)[
  is.finite(hr_per_1sd) &
    is.finite(sd_ci_low) &
    is.finite(sd_ci_high)
]

rfs_plot_data[
  ,
  cohort_display := factor(
    cohort,
    levels = rev(
      c(
        "GSE_Discovery",
        "GSE_Validation",
        "GSE_Pooled"
      )
    ),
    labels = rev(
      c(
        "GSE discovery",
        "GSE predefined validation",
        "GSE pooled sensitivity"
      )
    )
  )
]

p_rfs_forest <- ggplot(
  rfs_plot_data,
  aes(
    x = hr_per_1sd,
    y = cohort_display,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbarh(
    aes(
      xmin = sd_ci_low,
      xmax = sd_ci_high
    ),
    height = 0.16,
    linewidth = 0.65
  ) +
  geom_point(
    size = 3.1
  ) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    title =
      "Continuous IL17RB and relapse-free survival",
    subtitle =
      "Secondary GSE39582 endpoint"
  ) +
  theme_publication(base_size = 10.5)

save_plot_png(
  p_rfs_forest,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_continuous_RFS_forest"
  ),
  width = 7.4,
  height = 4.6
)

# --------------------------------------------------------------------------
# 16.4 Recreate median OS and RFS KM objects for composite panels
# --------------------------------------------------------------------------

make_median_os_obj <- function(cohort_name) {
  inp <- os_group_inputs[[cohort_name]]

  analyse_grouped_survival(
    id = inp$id,
    time = inp$time,
    event = inp$event,
    expression = inp$expression,
    cohort = cohort_name,
    endpoint = "OS",
    method = "median",
    time_to_years = inp$time_to_years
  )
}

make_median_rfs_obj <- function(cohort_name) {
  inp <- rfs_group_inputs[[cohort_name]]

  analyse_grouped_survival(
    id = inp$id,
    time = inp$time,
    event = inp$event,
    expression = inp$expression,
    cohort = cohort_name,
    endpoint = "RFS",
    method = "median",
    time_to_years = 1 / 12
  )
}

os_median_disc <- make_median_os_obj(
  "GSE_Discovery"
)

os_median_val <- make_median_os_obj(
  "GSE_Validation"
)

p_os_km_disc <- plot_km(
  os_median_disc,
  "GSE_Discovery",
  "OS",
  "median"
) +
  labs(
    title = "GSE39582 Discovery",
    subtitle = paste0(
      "Median split (descriptive); log-rank P=",
      fmt_p(
        os_median_disc$logrank_p
      )
    )
  )

p_os_km_val <- plot_km(
  os_median_val,
  "GSE_Validation",
  "OS",
  "median"
) +
  labs(
    title = "GSE39582 predefined Validation",
    subtitle = paste0(
      "Median split (descriptive); log-rank P=",
      fmt_p(
        os_median_val$logrank_p
      )
    )
  )

save_plot_png(
  p_os_km_disc,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_GSE_Discovery_OS_median_KM_final"
  ),
  width = 6.6,
  height = 5.0
)

save_plot_png(
  p_os_km_val,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_GSE_Validation_OS_median_KM_final"
  ),
  width = 6.6,
  height = 5.0
)

# --------------------------------------------------------------------------
# 16.5 Main Script-02 composite
# --------------------------------------------------------------------------

p_main_02 <-
  (
    p_os_forest_final +
      p_os_km_disc
  ) /
  (
    p_os_km_val +
      p_tcga_spline
  ) +
  plot_annotation(
    title =
      "Primary survival evidence for IL17RB",
    subtitle =
      "Continuous Cox models are primary; Kaplan-Meier dichotomisation is descriptive; TCGA is modelled nonlinearly",
    tag_levels = "A"
  )

main_composite_path <- save_plot_png(
  p_main_02,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Main_Figure_02_primary_survival"
  ),
  width = 12.2,
  height = 9.2
)

# --------------------------------------------------------------------------
# 16.6 RFS supplementary composite
# --------------------------------------------------------------------------

rfs_median_disc <- make_median_rfs_obj(
  "GSE_Discovery"
)

rfs_median_val <- make_median_rfs_obj(
  "GSE_Validation"
)

rfs_median_pool <- make_median_rfs_obj(
  "GSE_Pooled"
)

p_rfs_km_disc <- plot_km(
  rfs_median_disc,
  "GSE_Discovery",
  "RFS",
  "median"
) +
  labs(
    title = "GSE39582 Discovery"
  )

p_rfs_km_val <- plot_km(
  rfs_median_val,
  "GSE_Validation",
  "RFS",
  "median"
) +
  labs(
    title = "GSE39582 Validation"
  )

p_rfs_km_pool <- plot_km(
  rfs_median_pool,
  "GSE_Pooled",
  "RFS",
  "median"
) +
  labs(
    title = "GSE39582 pooled"
  )

p_rfs_composite <-
  (
    p_rfs_forest +
      p_rfs_km_disc
  ) /
  (
    p_rfs_km_val +
      p_rfs_km_pool
  ) +
  plot_annotation(
    title =
      "Secondary relapse-free-survival analyses",
    subtitle =
      "Continuous Cox estimates are primary; median groups are descriptive",
    tag_levels = "A"
  )

rfs_composite_path <- save_plot_png(
  p_rfs_composite,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Supp_Figure_02_RFS"
  ),
  width = 12.0,
  height = 9.0
)

# --------------------------------------------------------------------------
# 16.7 Functional-form supplementary composite
# --------------------------------------------------------------------------

make_generic_spline_plot <- function(
  cohort_name,
  endpoint_name
) {
  curve <- all_spline_curves[
    cohort == cohort_name &
      endpoint == endpoint_name
  ]

  p_nonlin <- spline_results[
    cohort == cohort_name &
      endpoint == endpoint_name,
    p_nonlinearity
  ]

  this_colour <- cohort_colour(
    cohort_name
  )

  ggplot(
    curve,
    aes(
      x = expr_z,
      y = hr
    )
  ) +
    geom_ribbon(
      aes(
        ymin = ci_low,
        ymax = ci_high
      ),
      fill = this_colour,
      alpha = 0.16
    ) +
    geom_line(
      linewidth = 0.9,
      colour = this_colour
    ) +
    geom_hline(
      yintercept = 1,
      linetype = 2,
      colour = COL_GREY
    ) +
    scale_y_log10() +
    labs(
      x =
        "IL17RB expression (cohort-specific SD units)",
      y = "Relative hazard ratio",
      title = paste0(
        gsub(
          "_",
          " ",
          cohort_name
        ),
        " — ",
        endpoint_name
      ),
      subtitle = paste0(
        "Spline-vs-linear non-linearity P=",
        fmt_p(
          p_nonlin
        )
      )
    ) +
    theme_publication(base_size = 10)
}

p_nl_disc <- make_generic_spline_plot(
  "GSE_Discovery",
  "OS"
)

p_nl_val <- make_generic_spline_plot(
  "GSE_Validation",
  "OS"
)

p_nl_pool <- make_generic_spline_plot(
  "GSE_Pooled",
  "OS"
)

p_nl_composite <-
  (
    p_nl_disc +
      p_nl_val
  ) /
  (
    p_nl_pool +
      p_tcga_compare
  ) +
  plot_annotation(
    title =
      "IL17RB functional-form sensitivity",
    subtitle =
      "GSE39582 shows no material departure from linearity; TCGA supports a nonlinear specification",
    tag_levels = "A"
  )

nonlinearity_composite_path <- save_plot_png(
  p_nl_composite,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Supp_Figure_02_functional_form"
  ),
  width = 12.0,
  height = 9.0
)

# --------------------------------------------------------------------------
# 16.8 Outcome-independent cutpoint-sensitivity composites
# --------------------------------------------------------------------------

cutpoint_composite_paths <- character()

for (cohort_name in names(os_group_inputs)) {
  inp <- os_group_inputs[[cohort_name]]

  pp <- lapply(
    group_methods,
    function(method_name) {
      obj <- analyse_grouped_survival(
        id = inp$id,
        time = inp$time,
        event = inp$event,
        expression = inp$expression,
        cohort = cohort_name,
        endpoint = "OS",
        method = method_name,
        time_to_years = inp$time_to_years
      )

      plot_km(
        obj,
        cohort_name,
        "OS",
        method_name
      ) +
        labs(
          title = method_name
        )
    }
  )

  p_cut <- wrap_plots(
    pp,
    ncol = 2
  ) +
    plot_annotation(
      title = paste0(
        "Outcome-independent IL17RB grouping sensitivity: ",
        gsub(
          "_",
          " ",
          cohort_name
        )
      ),
      subtitle =
        "All categorical groupings are descriptive/sensitivity analyses; no survival-optimised threshold was used",
      tag_levels = "A"
    )

  cut_path <- save_plot_png(
    p_cut,
    file.path(
      COMPOSITE_FIG_DIR,
      paste0(
        "Bulk_Supp_Figure_02_cutpoint_",
        cohort_name
      )
    ),
    width = 12.0,
    height = 9.0
  )

  cutpoint_composite_paths <- c(
    cutpoint_composite_paths,
    cut_path
  )
}

# --------------------------------------------------------------------------
# 16.9 Copy selected composite figures to public_assets
# --------------------------------------------------------------------------

published_main <- copy_public_figure(
  main_composite_path,
  PUBLIC_MAIN_FIG_DIR,
  "Bulk_Main_Figure_02_primary_survival.png"
)

published_supp_family <- copy_public_figure(
  family_composite_path,
  PUBLIC_SUPP_FIG_DIR,
  "Bulk_Supp_Figure_02_IL17_family_screen.png"
)

published_supp_rfs <- copy_public_figure(
  rfs_composite_path,
  PUBLIC_SUPP_FIG_DIR,
  "Bulk_Supp_Figure_02_RFS.png"
)

published_supp_nl <- copy_public_figure(
  nonlinearity_composite_path,
  PUBLIC_SUPP_FIG_DIR,
  "Bulk_Supp_Figure_02_functional_form.png"
)

published_cutpoints <- vapply(
  cutpoint_composite_paths,
  function(x) {
    copy_public_figure(
      x,
      PUBLIC_SUPP_FIG_DIR,
      basename(x)
    )
  },
  character(1)
)


# ==============================================================================
# 17. FINAL ANALYSIS / FIGURE MANIFESTS
# ==============================================================================

analysis_manifest <- data.table(
  parameter = c(
    "script_version",
    "random_seed",
    "primary_gene",
    "family_tested",
    "family_size",
    "family_multiplicity_method",
    "primary_survival_endpoint",
    "primary_expression_model",
    "cross_cohort_HR_scale",
    "GSE_expression_scale",
    "TCGA_expression_scale",
    "GSE_primary_development_subset",
    "GSE_predefined_validation_subset",
    "TCGA_role",
    "TCGA_functional_form",
    "spline_method",
    "spline_df",
    "influence_flag_rule",
    "categorical_methods",
    "figure_format",
    "figure_dpi",
    "cross_cohort_batch_correction",
    "multivariable_model_in_script_02",
    "molecular_adjustment_in_script_02"
  ),
  value = c(
    SCRIPT_VERSION,
    as.character(RANDOM_SEED),
    "IL17RB",
    paste(
      IL17_FAMILY,
      collapse = ";"
    ),
    as.character(
      length(
        IL17_FAMILY
      )
    ),
    "Benjamini-Hochberg within each cohort for the 11 prespecified family genes",
    "Overall survival",
    "Continuous IL17RB; univariable Cox regression",
    "Hazard ratio per cohort-specific 1-SD increase",
    "Deposited RMA-normalised values; original submitter ComBat retained; no new ComBat",
    "log2(TPM + 1)",
    "Original GSE39582 Discovery tumours with valid OS",
    "Original GSE39582 Validation tumours with valid OS",
    "Independent external cohort; not direct cross-platform score validation",
    "Report linear estimate for comparability plus 3-df natural-spline confirmation",
    "Natural cubic spline with likelihood-ratio comparison",
    as.character(SPLINE_DF),
    paste0(
      "|DFBETAS| > ",
      INFLUENCE_FLAG_MULTIPLIER,
      "/sqrt(N); sensitivity refit after excluding flagged observations"
    ),
    "median; rank-based tertiles; rank-based quartiles; expression-only k-means k=2",
    "PNG only",
    as.character(FIG_DPI),
    "None",
    "No",
    "No"
  )
)

write_dt(
  analysis_manifest,
  file.path(
    TABLE_DIR,
    "27_analysis_manifest.csv"
  )
)

figure_manifest <- data.table(
  figure = c(
    "Bulk_Main_Figure_02_primary_survival",
    "Bulk_Supp_Figure_02_IL17_family_screen",
    "Bulk_Supp_Figure_02_RFS",
    "Bulk_Supp_Figure_02_functional_form",
    paste0(
      "Bulk_Supp_Figure_02_cutpoint_",
      names(os_group_inputs)
    )
  ),
  intended_role = c(
    "Main-paper candidate",
    "Supplementary candidate",
    "Supplementary candidate",
    "Supplementary candidate",
    rep(
      "Supplementary sensitivity candidate",
      length(os_group_inputs)
    )
  ),
  path = c(
    published_main,
    published_supp_family,
    published_supp_rfs,
    published_supp_nl,
    published_cutpoints
  )
)

write_dt(
  figure_manifest,
  file.path(
    TABLE_DIR,
    "28_figure_manifest.csv"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    LOG_DIR,
    "sessionInfo.txt"
  )
)


# ==============================================================================
# 18. FINAL MACHINE-READABLE RESULT SUMMARIES
# ==============================================================================

primary_summary <- merge(
  il17rb_os_results[
    ,
    .(
      cohort,
      n,
      events,
      hr_per_1sd,
      ci_low = sd_ci_low,
      ci_high = sd_ci_high,
      p = sd_p
    )
  ],
  family_screen[
    gene == "IL17RB",
    .(
      cohort,
      family_bh_q = bh_q
    )
  ],
  by = "cohort",
  all.x = TRUE
)

primary_summary <- merge(
  primary_summary,
  ph_results[
    endpoint == "OS" &
      term != "GLOBAL",
    .(
      cohort,
      ph_p = p
    )
  ],
  by = "cohort",
  all.x = TRUE
)

primary_summary <- merge(
  primary_summary,
  spline_results[
    endpoint == "OS",
    .(
      cohort,
      nonlinearity_p =
        p_nonlinearity
    )
  ],
  by = "cohort",
  all.x = TRUE
)

write_dt(
  primary_summary,
  file.path(
    TABLE_DIR,
    "29_IL17RB_primary_OS_key_results.csv"
  )
)

rfs_summary <- il17rb_rfs_results[
  ,
  .(
    cohort,
    n,
    events,
    hr_per_1sd,
    ci_low = sd_ci_low,
    ci_high = sd_ci_high,
    p = sd_p
  )
]

write_dt(
  rfs_summary,
  file.path(
    TABLE_DIR,
    "30_IL17RB_secondary_RFS_key_results.csv"
  )
)

tcga_focused_key <- data.table(
  n = nrow(tcga_nl_d),
  events = sum(tcga_nl_d$event == 1L),
  linear_hr_per_1sd = tcga_linear_hr,
  linear_ci_low = tcga_linear_ci_low,
  linear_ci_high = tcga_linear_ci_high,
  linear_wald_p = tcga_linear_p,
  linear_vs_null_LRT_p =
    tcga_global_linear_p,
  spline_vs_null_global_p =
    tcga_global_spline_p,
  spline_vs_linear_nonlinearity_p =
    tcga_nonlinear_p,
  AIC_null = AIC(tcga_m0),
  AIC_linear = AIC(tcga_m1),
  AIC_spline = AIC(tcga_m2)
)

write_dt(
  tcga_focused_key,
  file.path(
    TABLE_DIR,
    "31_TCGA_nonlinearity_key_results.csv"
  )
)


# ==============================================================================
# 19. HUMAN-READABLE END-OF-RUN SUMMARY
# ==============================================================================

summary_lines <- c(
  "============================================================",
  "FINAL SCRIPT 02 COMPLETE: IL-17 FAMILY + PRIMARY SURVIVAL",
  "============================================================",
  "",
  paste0(
    "Frozen GSE MD5:  ",
    freeze_check[
      dataset == "GSE39582",
      observed_md5
    ]
  ),
  paste0(
    "Frozen TCGA MD5: ",
    freeze_check[
      dataset == "TCGA-COAD",
      observed_md5
    ]
  ),
  "",
  "Primary OS cohorts",
  paste0(
    "GSE Discovery: N=",
    length(gse_discovery_idx),
    ", events=",
    sum(
      gse_meta$os_event[
        gse_discovery_idx
      ] == 1L
    )
  ),
  paste0(
    "GSE predefined Validation: N=",
    length(gse_validation_idx),
    ", events=",
    sum(
      gse_meta$os_event[
        gse_validation_idx
      ] == 1L
    )
  ),
  paste0(
    "GSE pooled sensitivity: N=",
    length(gse_pooled_idx),
    ", events=",
    sum(
      gse_meta$os_event[
        gse_pooled_idx
      ] == 1L
    )
  ),
  paste0(
    "TCGA independent external cohort: N=",
    length(tcga_os_idx),
    ", events=",
    sum(
      tcga_meta$os_event[
        tcga_os_idx
      ] == 1L
    )
  ),
  "",
  "IL17RB continuous OS results (HR per 1 SD):"
)

for (i in seq_len(
  nrow(primary_summary)
)) {
  summary_lines <- c(
    summary_lines,
    paste0(
      primary_summary$cohort[i],
      ": HR=",
      format(
        round(
          primary_summary$hr_per_1sd[i],
          3
        ),
        nsmall = 3
      ),
      " (95% CI ",
      format(
        round(
          primary_summary$ci_low[i],
          3
        ),
        nsmall = 3
      ),
      "-",
      format(
        round(
          primary_summary$ci_high[i],
          3
        ),
        nsmall = 3
      ),
      "), P=",
      fmt_p(
        primary_summary$p[i]
      ),
      ", family BH q=",
      fmt_p(
        primary_summary$family_bh_q[i]
      ),
      ", PH P=",
      fmt_p(
        primary_summary$ph_p[i]
      ),
      ", non-linearity P=",
      fmt_p(
        primary_summary$nonlinearity_p[i]
      )
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "Focused TCGA functional-form confirmation:",
  paste0(
    "Linear IL17RB HR per 1 SD=",
    format(
      round(
        tcga_linear_hr,
        3
      ),
      nsmall = 3
    ),
    " (95% CI ",
    format(
      round(
        tcga_linear_ci_low,
        3
      ),
      nsmall = 3
    ),
    "-",
    format(
      round(
        tcga_linear_ci_high,
        3
      ),
      nsmall = 3
    ),
    "), Wald P=",
    fmt_p(
      tcga_linear_p
    )
  ),
  paste0(
    "Spline-vs-null global P=",
    fmt_p(
      tcga_global_spline_p
    )
  ),
  paste0(
    "Spline-vs-linear non-linearity P=",
    fmt_p(
      tcga_nonlinear_p
    )
  ),
  paste0(
    "AIC: null=",
    format(
      round(
        AIC(tcga_m0),
        2
      ),
      nsmall = 2
    ),
    "; linear=",
    format(
      round(
        AIC(tcga_m1),
        2
      ),
      nsmall = 2
    ),
    "; spline=",
    format(
      round(
        AIC(tcga_m2),
        2
      ),
      nsmall = 2
    )
  ),
  "",
  "Analysis notes:",
  "- Continuous IL17RB is the primary inferential analysis.",
  "- Family-wide P values are BH-corrected across all 11 prespecified genes.",
  "- Median/tertile/quartile/k-means groupings are sensitivity/descriptive only.",
  "- TCGA is an independent external cohort; the spline result is not described as simple linear validation.",
  "- No cross-cohort ComBat or expression-matrix merging was performed.",
  "- No multivariable clinical model, molecular adjustment, nomogram or DCA was performed.",
  "- Every final figure is PNG only and uses colour.",
  "",
  "Key publication outputs:",
  "- public_assets/main_figures/Bulk_Main_Figure_02_primary_survival.png",
  "- public_assets/supplementary_figures/Bulk_Supp_Figure_02_IL17_family_screen.png",
  "- public_assets/supplementary_figures/Bulk_Supp_Figure_02_RFS.png",
  "- public_assets/supplementary_figures/Bulk_Supp_Figure_02_functional_form.png",
  "",
  "Script 02 outputs completed.",
  "============================================================"
)

writeLines(
  summary_lines,
  con = file.path(
    OUT_ROOT,
    "SCRIPT02_FINAL_SUMMARY.txt"
  )
)

cat(
  paste(
    summary_lines,
    collapse = "\n"
  ),
  "\n"
)

log_msg("")
log_msg(
  "Script 02 finished successfully."
)
