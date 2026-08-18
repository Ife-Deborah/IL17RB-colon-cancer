#!/usr/bin/env Rscript

# ==============================================================================
# 04_IL17RB_molecular_genomic_confounding_final.R
#
# GSE39582:
#   Molecular features: MMR, KRAS, BRAF, TP53, CIMP, CIN, CIT subtype,
#   tumour location. Clinical adjustment uses age + sex + early/advanced stage.
#   Early = Stage 0/I/II; Advanced = Stage III/IV.
#   CIT C1-C6 is retained as CIT and is not relabelled CMS.
#
# TCGA-COAD:
#   Molecular features: KRAS, BRAF, TMB, MANTIS/MSI, published CRCSC CMS.
#   Clinical adjustment uses age + sex + detailed pathological stage.
#   A 3-df natural cubic spline is the key IL17RB functional-form analysis;
#   linear IL17RB estimates are retained only for comparability.
#
# External annotations:
#   external_annotations/cms_labels_public_all.txt
#   cBioPortal archive/cache is stored under:
#   external_annotations/cbioportal_cache/
#   KRAS/BRAF mutation records are parsed locally from that verified archive;
#   no live cBioPortal API call is required in the final reproducibility run.
#
# Interpretation:
#   Persistence after molecular adjustment supports robustness to measured
#   molecular confounding; it does not establish causal/molecular independence.
#
# Figures:
#   PNG only, 600 dpi, colour, with individual panels retained.
#
# Outputs:
#   outputs_04/tables/GSE39582/
#   outputs_04/tables/TCGA/
#   outputs_04/figures/individual/
#   outputs_04/figures/composite/
#   outputs_04/logs/
#
# ==============================================================================


# ==============================================================================
# 0. SETTINGS — GSE39582 PART
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

GSE_RDS <- file.path(
  PROJECT_ROOT, "harmonized_data", "GSE39582_clean_harmonized.rds"
)
TCGA_RDS <- file.path(
  PROJECT_ROOT, "harmonized_data", "TCGA_COAD_clean_harmonized.rds"
)
FREEZE_MANIFEST <- file.path(
  PROJECT_ROOT, "harmonized_data", "bulk_dataset_freeze_manifest.csv"
)

FINAL_OUT_ROOT <- file.path(PROJECT_ROOT, "outputs_04")
TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "GSE39582")
FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "GSE39582")
BOX_DIR <- file.path(FIG_DIR, "expression_by_molecular_feature")
FOREST_DIR <- file.path(FIG_DIR, "confounding_forests")
LOG_DIR <- file.path(FINAL_OUT_ROOT, "logs", "GSE39582")
COMPOSITE_FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "composite")

PUBLIC_MAIN_FIG_DIR <- file.path(PROJECT_ROOT, "public_assets", "main_figures")
PUBLIC_SUPP_FIG_DIR <- file.path(PROJECT_ROOT, "public_assets", "supplementary_figures")

FINAL_SCRIPT_VERSION <- "04_IL17RB_molecular_genomic_confounding_final_v1.1"
SCRIPT_VERSION <- FINAL_SCRIPT_VERSION
MIN_EP_PER_DF_JOINT <- 10
FIG_DPI <- 600L

COL_DISCOVERY <- "#0072B2"
COL_VALIDATION <- "#D55E00"
COL_POOLED <- "#CC79A7"
COL_TCGA <- "#009E73"
COL_PURPLE <- "#CC79A7"
COL_GOLD <- "#E69F00"
COL_SKY <- "#56B4E9"
COL_GREY <- "#777777"
COL_BLACK <- "#222222"

COHORT_COLOURS <- c(
  GSE_Discovery = COL_DISCOVERY,
  GSE_Validation = COL_VALIDATION,
  GSE_Pooled = COL_POOLED,
  TCGA_COAD = COL_TCGA
)

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(BOX_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FOREST_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(COMPOSITE_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_MAIN_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_SUPP_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "04_GSE39582_molecular_confounding_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

# ==============================================================================
# 1. PACKAGES AND HELPERS
# ==============================================================================

required_packages <- c("data.table", "survival", "ggplot2", "patchwork")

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

log_msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}

fail <- function(...) {
  txt <- paste0(...)
  cat("ERROR: ", txt, "\n", file = LOG_FILE, append = TRUE)
  stop(txt, call. = FALSE)
}

write_dt <- function(x, path) {
  fwrite(as.data.table(x), path, na = "")
  log_msg(
    "Wrote: ",
    sub(paste0("^", PROJECT_ROOT, "/?"), "", path)
  )
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

fmt_p <- function(p) {
  if (length(p) == 0L || is.na(p)) return("NA")
  if (p < 0.001) {
    return(format(p, scientific = TRUE, digits = 3))
  }
  format(round(p, 3), nsmall = 3)
}

save_plot_png <- function(
  p, base_path, width = 7.0, height = 5.0, dpi = FIG_DPI
) {
  out <- paste0(base_path, ".png")
  ggsave(
    filename = out, plot = p,
    width = width, height = height, units = "in",
    dpi = dpi, bg = "white"
  )
  invisible(out)
}

theme_publication <- function(base_size = 12.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 12, colour = COL_BLACK),
      axis.title = element_text(face = "bold", size = 12.5),
      axis.text = element_text(size = 11.2, colour = COL_BLACK),
      legend.title = element_text(face = "bold", size = 11.8),
      legend.text = element_text(size = 11),
      legend.position = "bottom",
      strip.text = element_text(face = "bold", size = 12)
    )
}

copy_public_figure <- function(source_png, destination_dir, destination_name) {
  if (!file.exists(source_png)) fail("Cannot publish missing figure: ", source_png)
  dest <- file.path(destination_dir, destination_name)
  ok <- file.copy(source_png, dest, overwrite = TRUE)
  if (!isTRUE(ok)) fail("Failed to copy publication figure to: ", dest)
  dest
}

first_existing_col <- function(dt, candidates) {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

clean_text <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c(
    "", "NA", "N/A", "na", "n/a", "ND", "nd",
    "--", "'--", "Unknown", "unknown", "Not Available",
    "not available"
  )] <- NA_character_
  z
}

make_sex_factor <- function(x) {
  z <- clean_text(x)
  z[tolower(z) %in% c("female", "f")] <- "Female"
  z[tolower(z) %in% c("male", "m")] <- "Male"
  z[!z %in% c("Female", "Male")] <- NA_character_
  factor(z, levels = c("Female", "Male"))
}

make_binary_stage <- function(x) {
  z <- clean_text(x)
  out <- rep(NA_character_, length(z))
  out[z %in% c("0", "I", "II")] <- "Early"
  out[z %in% c("III", "IV")] <- "Advanced"
  factor(out, levels = c("Early", "Advanced"))
}

normalise_mmr <- function(x) {
  z <- clean_text(x)
  zl <- tolower(z)

  out <- rep(NA_character_, length(z))
  out[zl %in% c(
    "pmmr", "proficient", "mmr proficient",
    "mmr-proficient", "mss"
  )] <- "pMMR"

  out[zl %in% c(
    "dmmr", "deficient", "mmr deficient",
    "mmr-deficient", "msi"
  )] <- "dMMR"

  factor(out, levels = c("pMMR", "dMMR"))
}

# Accept both the raw deposited labels (WT/M) and the standardised v3 labels
# ("Wild-type"/"Mutant"). This is important because Script 01 stores KRAS/BRAF
# as standardised "Wild-type"/"Mutant" in kras_status/braf_status.
normalise_mutation <- function(x) {
  z <- clean_text(x)
  zu <- toupper(z)

  out <- rep(NA_character_, length(z))
  out[zu %in% c(
    "WT", "WILD-TYPE", "WILD TYPE", "WILDTYPE",
    "NON-MUTATED", "NONMUTATED"
  )] <- "WT"

  out[zu %in% c(
    "M", "MUT", "MUTATED", "MUTANT"
  )] <- "Mutated"

  factor(out, levels = c("WT", "Mutated"))
}

normalise_binary_sign <- function(x) {
  z <- clean_text(x)
  zl <- tolower(z)

  out <- rep(NA_character_, length(z))
  out[zl %in% c(
    "-", "negative", "neg", "0", "no", "n"
  )] <- "Negative"

  out[zl %in% c(
    "+", "positive", "pos", "1", "yes", "y"
  )] <- "Positive"

  factor(out, levels = c("Negative", "Positive"))
}

normalise_cit <- function(x) {
  z <- toupper(clean_text(x))
  z[!z %in% paste0("C", 1:6)] <- NA_character_
  factor(z, levels = paste0("C", 1:6))
}

normalise_location <- function(x) {
  z <- tolower(clean_text(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("distal", "left", "left-sided", "left sided")] <- "Distal"
  out[z %in% c("proximal", "right", "right-sided", "right sided")] <- "Proximal"
  factor(out, levels = c("Distal", "Proximal"))
}

model_df <- function(fit) attr(logLik(fit), "df")
model_loglik <- function(fit) as.numeric(logLik(fit))

model_cindex <- function(fit) {
  x <- summary(fit)$concordance
  if (length(x) < 2L) {
    return(c(cindex = NA_real_, se = NA_real_))
  }
  c(cindex = unname(x[1]), se = unname(x[2]))
}

lrt_from_models <- function(smaller, larger) {
  ll0 <- logLik(smaller)
  ll1 <- logLik(larger)

  chisq <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  df_diff <- attr(ll1, "df") - attr(ll0, "df")

  p <- if (df_diff > 0L) {
    pchisq(chisq, df = df_diff, lower.tail = FALSE)
  } else {
    NA_real_
  }

  list(chisq = chisq, df = df_diff, p = p)
}

check_fit_stability <- function(fit) {
  cf <- coef(fit)
  se <- sqrt(diag(vcov(fit)))

  data.table(
    all_coefficients_finite = all(is.finite(cf)),
    all_standard_errors_finite = all(is.finite(se)),
    max_abs_beta = if (length(cf) > 0L) max(abs(cf), na.rm = TRUE) else NA_real_,
    max_se = if (length(se) > 0L) max(se, na.rm = TRUE) else NA_real_,
    suspicious_large_beta = any(abs(cf) > 10, na.rm = TRUE),
    suspicious_large_se = any(se > 10, na.rm = TRUE)
  )
}

extract_ph <- function(fit, cohort, model_name, feature_name) {
  zz <- tryCatch(
    cox.zph(
      fit,
      transform = "km",
      terms = TRUE,
      singledf = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(zz)) {
    return(data.table(
      cohort = cohort,
      molecular_feature = feature_name,
      model = model_name,
      term = NA_character_,
      chisq = NA_real_,
      p = NA_real_,
      note = "cox.zph could not be computed"
    ))
  }

  tab <- as.data.table(
    zz$table,
    keep.rownames = "term"
  )

  chisq_col <- grep(
    "^chisq$",
    names(tab),
    ignore.case = TRUE,
    value = TRUE
  )
  p_col <- grep(
    "^p$",
    names(tab),
    ignore.case = TRUE,
    value = TRUE
  )

  data.table(
    cohort = cohort,
    molecular_feature = feature_name,
    model = model_name,
    term = tab$term,
    chisq = if (length(chisq_col) == 1L) tab[[chisq_col]] else NA_real_,
    p = if (length(p_col) == 1L) tab[[p_col]] else NA_real_,
    note = ""
  )
}

extract_coefficients <- function(
  fit,
  cohort,
  feature_name,
  model_name
) {
  ss <- summary(fit)
  cf <- as.data.frame(ss$coefficients)
  ci <- as.data.frame(ss$conf.int)

  data.table(
    cohort = cohort,
    molecular_feature = feature_name,
    model = model_name,
    term = rownames(cf),
    beta = cf[, "coef"],
    se = cf[, "se(coef)"],
    z = cf[, "z"],
    p = cf[, "Pr(>|z|)"],
    hr = ci[, "exp(coef)"],
    ci_low = ci[, "lower .95"],
    ci_high = ci[, "upper .95"]
  )
}


# ==============================================================================
# 2. VERIFY FROZEN INPUTS
# ==============================================================================

log_msg("============================================================")
log_msg("IL17RB MOLECULAR / CLINICAL CONFOUNDING ANALYSIS")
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
  fail("Freeze manifest contains a non-portable object. Rerun final Script 01.")
}


verify_md5 <- function(dataset_name, path) {
  row <- freeze_manifest[dataset == dataset_name]

  if (nrow(row) != 1L) {
    fail(
      "Expected one freeze-manifest row for ",
      dataset_name,
      "; found ",
      nrow(row),
      "."
    )
  }

  expected <- tolower(row$md5[1])
  observed <- tolower(unname(tools::md5sum(path)))

  data.table(
    dataset = dataset_name,
    file = basename(path),
    expected_md5 = expected,
    observed_md5 = observed,
    md5_match = identical(expected, observed)
  )
}

freeze_check <- rbind(
  verify_md5("GSE39582", GSE_RDS),
  verify_md5("TCGA-COAD", TCGA_RDS)
)

write_dt(
  freeze_check,
  file.path(TABLE_DIR, "00_frozen_input_MD5_verification.csv")
)

if (any(!freeze_check$md5_match)) {
  fail("Frozen input MD5 verification failed.")
}

gse <- readRDS(GSE_RDS)
tcga <- readRDS(TCGA_RDS)

if (is.null(gse$object_version) || gse$object_version != "1.2-v3") {
  fail("Unexpected GSE object version.")
}

if (is.null(tcga$object_version) || tcga$object_version != "1.2-v3") {
  fail("Unexpected TCGA object version.")
}

log_msg("Frozen dataset MD5 verification: PASS")
log_msg("GSE object version: ", gse$object_version)
log_msg("TCGA object version: ", tcga$object_version)


# ==============================================================================
# 3. EXTRACT GSE DATA AND MOLECULAR VARIABLES
# ==============================================================================

gse_expr <- gse$gene_expression
gse_meta <- as.data.table(copy(gse$metadata))

if (!"IL17RB" %in% rownames(gse_expr)) {
  fail("IL17RB is absent from frozen GSE gene-expression matrix.")
}

required_base <- c(
  "sample_id",
  "tissue_class",
  "cohort_label",
  "age_years",
  "sex",
  "stage_group",
  "os_time_months",
  "os_event",
  "os_eligible"
)

missing_base <- setdiff(required_base, names(gse_meta))

if (length(missing_base) > 0L) {
  fail(
    "GSE metadata is missing required base fields: ",
    paste(missing_base, collapse = ", ")
  )
}

if (!identical(colnames(gse_expr), gse_meta$sample_id)) {
  idx <- match(colnames(gse_expr), gse_meta$sample_id)
  if (anyNA(idx)) {
    fail("Could not align GSE metadata to expression columns.")
  }
  gse_meta <- gse_meta[idx]
}

if (!identical(colnames(gse_expr), gse_meta$sample_id)) {
  fail("GSE expression/metadata alignment failed.")
}

gse_il17rb <- as.numeric(gse_expr["IL17RB", ])

# Detect source fields robustly. Standardised v3 columns are preferred when
# present; otherwise the original deposited GSE metadata columns are used.
src_mmr <- first_existing_col(
  gse_meta,
  c("mmr_status")
)

src_kras <- first_existing_col(
  gse_meta,
  c("kras_status", "kras_mutation")
)

src_braf <- first_existing_col(
  gse_meta,
  c("braf_status", "braf_mutation")
)

src_tp53 <- first_existing_col(
  gse_meta,
  c("tp53_status", "tp53_mutation")
)

src_cimp <- first_existing_col(
  gse_meta,
  c("cimp_status")
)

src_cin <- first_existing_col(
  gse_meta,
  c("cin_status")
)

src_cit <- first_existing_col(
  gse_meta,
  c("cit_molecularsubtype", "cit_subtype")
)

src_location <- first_existing_col(
  gse_meta,
  c("tumor_location", "tumour_location")
)

source_map <- data.table(
  feature = c(
    "MMR",
    "KRAS",
    "BRAF",
    "TP53",
    "CIMP",
    "CIN",
    "CIT_subtype",
    "Tumour_location"
  ),
  source_column = c(
    src_mmr,
    src_kras,
    src_braf,
    src_tp53,
    src_cimp,
    src_cin,
    src_cit,
    src_location
  )
)

if (anyNA(source_map$source_column)) {
  missing_features <- source_map[
    is.na(source_column),
    feature
  ]

  fail(
    "Required deposited GSE molecular field(s) not found: ",
    paste(missing_features, collapse = ", "),
    "."
  )
}

gse_meta[, mol_MMR := normalise_mmr(get(src_mmr))]
gse_meta[, mol_KRAS := normalise_mutation(get(src_kras))]
gse_meta[, mol_BRAF := normalise_mutation(get(src_braf))]
gse_meta[, mol_TP53 := normalise_mutation(get(src_tp53))]
gse_meta[, mol_CIMP := normalise_binary_sign(get(src_cimp))]
gse_meta[, mol_CIN := normalise_binary_sign(get(src_cin))]
gse_meta[, mol_CIT := normalise_cit(get(src_cit))]
gse_meta[, mol_LOCATION := normalise_location(get(src_location))]

molecular_specs <- data.table(
  feature = c(
    "MMR",
    "KRAS",
    "BRAF",
    "TP53",
    "CIMP",
    "CIN",
    "CIT_subtype",
    "Tumour_location"
  ),
  column = c(
    "mol_MMR",
    "mol_KRAS",
    "mol_BRAF",
    "mol_TP53",
    "mol_CIMP",
    "mol_CIN",
    "mol_CIT",
    "mol_LOCATION"
  ),
  class = c(
    "MMR phenotype",
    "Somatic mutation",
    "Somatic mutation",
    "Somatic mutation",
    "Epigenetic phenotype",
    "Chromosomal-instability phenotype",
    "Deposited CIT transcriptomic subtype",
    "Anatomical clinicomolecular feature"
  ),
  expected_levels = c(
    "pMMR|dMMR",
    "WT|Mutated",
    "WT|Mutated",
    "WT|Mutated",
    "Negative|Positive",
    "Negative|Positive",
    "C1|C2|C3|C4|C5|C6",
    "Distal|Proximal"
  ),
  note = c(
    "",
    "",
    "",
    "",
    "",
    "",
    "CIT C1-C6 is not relabelled as CMS.",
    ""
  )
)


# ==============================================================================
# 4. DEFINE GSE OS COHORTS AND IL17RB STANDARDISATION
# ==============================================================================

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

standardise_within_endpoint <- function(x, idx) {
  m <- mean(x[idx], na.rm = TRUE)
  s <- sd(x[idx], na.rm = TRUE)

  if (!is.finite(s) || s <= 0) {
    fail("IL17RB expression SD is zero/undefined.")
  }

  z <- rep(NA_real_, length(x))
  z[idx] <- (x[idx] - m) / s

  list(z = z, mean = m, sd = s)
}

scales <- list(
  GSE_Discovery = standardise_within_endpoint(
    gse_il17rb,
    gse_discovery_idx
  ),
  GSE_Validation = standardise_within_endpoint(
    gse_il17rb,
    gse_validation_idx
  ),
  GSE_Pooled = standardise_within_endpoint(
    gse_il17rb,
    gse_pooled_idx
  )
)

cohort_indices <- list(
  GSE_Discovery = gse_discovery_idx,
  GSE_Validation = gse_validation_idx,
  GSE_Pooled = gse_pooled_idx
)

cohort_roles <- c(
  GSE_Discovery = "Primary molecular-confounding analysis",
  GSE_Validation = "Predefined GSE validation sensitivity",
  GSE_Pooled = "Pooled GSE sensitivity"
)


# ==============================================================================
# 5. MOLECULAR VARIABLE INVENTORY / COMPLETENESS
# ==============================================================================

log_msg("")
log_msg("---- Auditing deposited GSE molecular variables ----")

inventory_rows <- list()

for (cohort_name in names(cohort_indices)) {
  idx <- cohort_indices[[cohort_name]]

  for (j in seq_len(nrow(molecular_specs))) {
    feature <- molecular_specs$feature[j]
    col <- molecular_specs$column[j]

    x <- gse_meta[[col]][idx]

    inventory_rows[[length(inventory_rows) + 1L]] <- data.table(
      cohort = cohort_name,
      analysis_role = cohort_roles[[cohort_name]],
      molecular_feature = feature,
      source_column = source_map[
        feature == molecular_specs$feature[j],
        source_column
      ],
      endpoint_eligible_n = length(idx),
      molecular_nonmissing_n = sum(!is.na(x)),
      molecular_missing_n = sum(is.na(x)),
      molecular_complete_fraction = mean(!is.na(x)),
      n_observed_levels = length(unique(x[!is.na(x)])),
      observed_levels = paste(
        levels(droplevels(x[!is.na(x)])),
        collapse = "|"
      ),
      note = molecular_specs$note[j]
    )
  }
}

molecular_inventory <- rbindlist(inventory_rows, fill = TRUE)

write_dt(
  molecular_inventory,
  file.path(TABLE_DIR, "01_GSE_molecular_variable_inventory.csv")
)


# ==============================================================================
# 6. CATEGORY COUNTS AND OS EVENTS
# ==============================================================================

log_msg("")
log_msg("---- Molecular-category sample and event accounting ----")

category_rows <- list()

for (cohort_name in names(cohort_indices)) {
  idx <- cohort_indices[[cohort_name]]

  for (j in seq_len(nrow(molecular_specs))) {
    feature <- molecular_specs$feature[j]
    col <- molecular_specs$column[j]

    d <- data.table(
      category = gse_meta[[col]][idx],
      event = as.integer(gse_meta$os_event[idx])
    )

    d <- d[
      !is.na(category) &
        event %in% c(0L, 1L)
    ]

    if (nrow(d) == 0L) next

    tmp <- d[, .(
      n = .N,
      events = sum(event == 1L),
      censored = sum(event == 0L),
      event_fraction = mean(event == 1L),
      zero_events = sum(event == 1L) == 0L,
      zero_censored = sum(event == 0L) == 0L
    ), by = category]

    tmp[, cohort := cohort_name]
    tmp[, molecular_feature := feature]

    category_rows[[length(category_rows) + 1L]] <- tmp
  }
}

category_accounting <- rbindlist(category_rows, fill = TRUE)

setcolorder(
  category_accounting,
  c(
    "cohort",
    "molecular_feature",
    "category",
    "n",
    "events",
    "censored",
    "event_fraction",
    "zero_events",
    "zero_censored"
  )
)

write_dt(
  category_accounting,
  file.path(TABLE_DIR, "02_GSE_molecular_category_OS_event_accounting.csv")
)


# ==============================================================================
# 7. IL17RB EXPRESSION ACROSS MOLECULAR STRATA
# ==============================================================================

log_msg("")
log_msg("---- IL17RB expression across molecular strata ----")

expr_summary_rows <- list()
expr_test_rows <- list()

for (cohort_name in names(cohort_indices)) {
  idx <- cohort_indices[[cohort_name]]

  for (j in seq_len(nrow(molecular_specs))) {
    feature <- molecular_specs$feature[j]
    col <- molecular_specs$column[j]

    d <- data.table(
      il17rb = gse_il17rb[idx],
      category = gse_meta[[col]][idx]
    )

    d <- d[
      is.finite(il17rb) &
        !is.na(category)
    ]

    d[, category := droplevels(category)]

    if (nrow(d) == 0L || nlevels(d$category) < 2L) {
      next
    }

    tmp <- d[, .(
      n = .N,
      median = median(il17rb),
      q1 = quantile(il17rb, 0.25),
      q3 = quantile(il17rb, 0.75),
      mean = mean(il17rb),
      sd = sd(il17rb)
    ), by = category]

    tmp[, cohort := cohort_name]
    tmp[, molecular_feature := feature]

    expr_summary_rows[[length(expr_summary_rows) + 1L]] <- tmp

    if (nlevels(d$category) == 2L) {
      wt <- suppressWarnings(
        wilcox.test(
          il17rb ~ category,
          data = d,
          exact = FALSE
        )
      )

      cats <- levels(d$category)
      meds <- d[, median(il17rb), by = category]
      med1 <- meds[category == cats[1], V1]
      med2 <- meds[category == cats[2], V1]

      expr_test_rows[[length(expr_test_rows) + 1L]] <- data.table(
        cohort = cohort_name,
        molecular_feature = feature,
        test = "Wilcoxon rank-sum",
        n = nrow(d),
        n_levels = 2L,
        reference_or_first_level = cats[1],
        comparison_or_second_level = cats[2],
        median_difference_second_minus_first = med2 - med1,
        statistic = unname(wt$statistic),
        p = wt$p.value
      )
    } else {
      kw <- kruskal.test(
        il17rb ~ category,
        data = d
      )

      expr_test_rows[[length(expr_test_rows) + 1L]] <- data.table(
        cohort = cohort_name,
        molecular_feature = feature,
        test = "Kruskal-Wallis",
        n = nrow(d),
        n_levels = nlevels(d$category),
        reference_or_first_level = NA_character_,
        comparison_or_second_level = NA_character_,
        median_difference_second_minus_first = NA_real_,
        statistic = unname(kw$statistic),
        p = kw$p.value
      )
    }

    p_box <- ggplot(
      d,
      aes(
        x = category,
        y = il17rb,
        fill = category,
        colour = category
      )
    ) +
      geom_boxplot(
        width = 0.65,
        outlier.shape = NA,
        alpha = 0.30,
        linewidth = 0.75
      ) +
      geom_jitter(
        width = 0.12,
        height = 0,
        alpha = 0.28,
        size = 1.0
      ) +
      guides(fill = "none", colour = "none") +
      labs(
        x = NULL,
        y = "IL17RB expression",
        title = paste0(
          cohort_name,
          ": IL17RB by ",
          feature
        ),
        subtitle = ifelse(
          feature == "CIT_subtype",
          "Deposited CIT subtype (C1-C6; not CMS)",
          ""
        )
      ) +
      theme_publication()

    save_plot_png(
      p_box,
      file.path(
        BOX_DIR,
        paste0(
          cohort_name,
          "_IL17RB_by_",
          feature
        )
      ),
      width = ifelse(feature == "CIT_subtype", 7.5, 6.0),
      height = 4.8
    )
  }
}

expr_summary <- rbindlist(expr_summary_rows, fill = TRUE)
expr_tests <- rbindlist(expr_test_rows, fill = TRUE)

expr_tests[, bh_q := p.adjust(p, method = "BH"), by = cohort]
expr_tests[, bh_family_size := .N, by = cohort]

write_dt(
  expr_summary,
  file.path(TABLE_DIR, "03_IL17RB_expression_by_molecular_strata.csv")
)

write_dt(
  expr_tests,
  file.path(TABLE_DIR, "04_IL17RB_molecular_expression_tests_BH.csv")
)


# ==============================================================================
# 8. ONE-AT-A-TIME MOLECULAR-CONFOUNDING COX MODELS
# ==============================================================================

log_msg("")
log_msg("---- One-at-a-time molecular-confounding Cox models ----")

prepare_model_data <- function(
  cohort_name,
  molecular_col
) {
  idx <- cohort_indices[[cohort_name]]
  scale_z <- scales[[cohort_name]]$z

  d <- data.table(
    id = gse_meta$sample_id[idx],
    time = safe_num(gse_meta$os_time_months[idx]),
    event = as.integer(gse_meta$os_event[idx]),
    age_years = safe_num(gse_meta$age_years[idx]),
    sex = make_sex_factor(gse_meta$sex[idx]),
    stage_binary = make_binary_stage(gse_meta$stage_group[idx]),
    il17rb_z = scale_z[idx],
    molecular = gse_meta[[molecular_col]][idx]
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_binary) &
      is.finite(il17rb_z) &
      !is.na(molecular)
  ]

  if (nrow(d) == 0L) return(d)

  d[, molecular := droplevels(molecular)]
  d[, age10 := (age_years - mean(age_years)) / 10]

  d
}

fit_one_feature <- function(
  cohort_name,
  feature_name,
  molecular_col
) {
  d <- prepare_model_data(
    cohort_name,
    molecular_col
  )

  if (nrow(d) == 0L || nlevels(d$molecular) < 2L) {
    return(list(
      result = data.table(
        cohort = cohort_name,
        molecular_feature = feature_name,
        status = "NOT_ESTIMABLE",
        reason = "Fewer than two observed molecular levels"
      ),
      coefficients = data.table(),
      ph = data.table()
    ))
  }

  event_by_level <- d[, .(
    n = .N,
    events = sum(event == 1L)
  ), by = molecular]

  zero_event_level <- any(event_by_level$events == 0L)

  fit_base <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_binary + il17rb_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  # If a molecular category contains zero events, fitting a conventional
  # unpenalised Cox coefficient for that factor is prone to separation.
  # Record it transparently rather than forcing an unstable estimate.
  if (zero_event_level) {
    ss0 <- summary(fit_base)
    i0 <- which(rownames(ss0$coefficients) == "il17rb_z")

    return(list(
      result = data.table(
        cohort = cohort_name,
        molecular_feature = feature_name,
        status = "NOT_ESTIMABLE",
        reason = "At least one molecular category has zero OS events",
        n = nrow(d),
        events = sum(d$event == 1L),
        n_molecular_levels = nlevels(d$molecular),
        base_il17rb_hr_per_1sd =
          ss0$conf.int[i0, "exp(coef)"],
        base_ci_low =
          ss0$conf.int[i0, "lower .95"],
        base_ci_high =
          ss0$conf.int[i0, "upper .95"],
        base_il17rb_p =
          ss0$coefficients[i0, "Pr(>|z|)"]
      ),
      coefficients = extract_coefficients(
        fit_base,
        cohort_name,
        feature_name,
        "Same-sample clinical + IL17RB base"
      ),
      ph = extract_ph(
        fit_base,
        cohort_name,
        "Same-sample clinical + IL17RB base",
        feature_name
      )
    ))
  }

  fit_aug <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_binary + il17rb_z + molecular,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  ss0 <- summary(fit_base)
  ss1 <- summary(fit_aug)

  i0 <- which(rownames(ss0$coefficients) == "il17rb_z")
  i1 <- which(rownames(ss1$coefficients) == "il17rb_z")

  if (length(i0) != 1L || length(i1) != 1L) {
    fail(
      "Could not identify IL17RB coefficient for ",
      cohort_name,
      " / ",
      feature_name,
      "."
    )
  }

  beta0 <- ss0$coefficients[i0, "coef"]
  beta1 <- ss1$coefficients[i1, "coef"]

  attenuation_pct <- if (abs(beta0) > 1e-12) {
    100 * (abs(beta0) - abs(beta1)) / abs(beta0)
  } else {
    NA_real_
  }

  lr <- lrt_from_models(fit_base, fit_aug)
  c0 <- model_cindex(fit_base)
  c1 <- model_cindex(fit_aug)
  stab <- check_fit_stability(fit_aug)

  result <- data.table(
    cohort = cohort_name,
    analysis_role = cohort_roles[[cohort_name]],
    molecular_feature = feature_name,
    status = "ESTIMATED",
    reason = "",
    n = nrow(d),
    events = sum(d$event == 1L),
    n_molecular_levels = nlevels(d$molecular),
    model_df = model_df(fit_aug),
    events_per_model_df =
      sum(d$event == 1L) / model_df(fit_aug),
    low_epv_lt10 =
      (
        sum(d$event == 1L) /
          model_df(fit_aug)
      ) < 10,
    base_il17rb_beta = beta0,
    base_il17rb_hr_per_1sd =
      ss0$conf.int[i0, "exp(coef)"],
    base_ci_low =
      ss0$conf.int[i0, "lower .95"],
    base_ci_high =
      ss0$conf.int[i0, "upper .95"],
    base_il17rb_p =
      ss0$coefficients[i0, "Pr(>|z|)"],
    molecular_adjusted_il17rb_beta = beta1,
    molecular_adjusted_il17rb_hr_per_1sd =
      ss1$conf.int[i1, "exp(coef)"],
    adjusted_ci_low =
      ss1$conf.int[i1, "lower .95"],
    adjusted_ci_high =
      ss1$conf.int[i1, "upper .95"],
    molecular_adjusted_il17rb_p =
      ss1$coefficients[i1, "Pr(>|z|)"],
    attenuation_of_abs_logHR_pct = attenuation_pct,
    molecular_added_lrt_chisq = lr$chisq,
    molecular_added_lrt_df = lr$df,
    molecular_added_lrt_p = lr$p,
    base_cindex = c0["cindex"],
    augmented_cindex = c1["cindex"],
    delta_cindex_apparent =
      c1["cindex"] - c0["cindex"],
    all_coefficients_finite =
      stab$all_coefficients_finite,
    all_standard_errors_finite =
      stab$all_standard_errors_finite,
    suspicious_large_beta =
      stab$suspicious_large_beta,
    suspicious_large_se =
      stab$suspicious_large_se,
    numerically_stable = (
      stab$all_coefficients_finite &
        stab$all_standard_errors_finite &
        !stab$suspicious_large_beta &
        !stab$suspicious_large_se
    )
  )

  list(
    result = result,
    coefficients = rbind(
      extract_coefficients(
        fit_base,
        cohort_name,
        feature_name,
        "Same-sample clinical + IL17RB base"
      ),
      extract_coefficients(
        fit_aug,
        cohort_name,
        feature_name,
        "Clinical + IL17RB + molecular feature"
      ),
      fill = TRUE
    ),
    ph = extract_ph(
      fit_aug,
      cohort_name,
      "Clinical + IL17RB + molecular feature",
      feature_name
    )
  )
}

one_feature_results <- list()
one_feature_coefficients <- list()
one_feature_ph <- list()

for (cohort_name in names(cohort_indices)) {
  for (j in seq_len(nrow(molecular_specs))) {
    feature <- molecular_specs$feature[j]
    col <- molecular_specs$column[j]

    fit_obj <- fit_one_feature(
      cohort_name,
      feature,
      col
    )

    one_feature_results[[length(one_feature_results) + 1L]] <-
      fit_obj$result

    if (nrow(fit_obj$coefficients) > 0L) {
      one_feature_coefficients[[
        length(one_feature_coefficients) + 1L
      ]] <- fit_obj$coefficients
    }

    if (nrow(fit_obj$ph) > 0L) {
      one_feature_ph[[
        length(one_feature_ph) + 1L
      ]] <- fit_obj$ph
    }
  }
}

confounding_results <- rbindlist(
  one_feature_results,
  fill = TRUE,
  use.names = TRUE
)

confounding_coefficients <- rbindlist(
  one_feature_coefficients,
  fill = TRUE,
  use.names = TRUE
)

confounding_ph <- rbindlist(
  one_feature_ph,
  fill = TRUE,
  use.names = TRUE
)

write_dt(
  confounding_results,
  file.path(TABLE_DIR, "05_one_at_a_time_molecular_confounding_models.csv")
)

write_dt(
  confounding_coefficients,
  file.path(TABLE_DIR, "06_molecular_confounding_model_coefficients.csv")
)

write_dt(
  confounding_ph,
  file.path(TABLE_DIR, "07_molecular_confounding_PH_diagnostics.csv")
)


# ==============================================================================
# 9. CONFOUNDING FOREST PLOTS
# ==============================================================================

for (cohort_name in names(cohort_indices)) {
  dd <- confounding_results[
    cohort == cohort_name &
      status == "ESTIMATED" &
      is.finite(molecular_adjusted_il17rb_hr_per_1sd)
  ]

  if (nrow(dd) == 0L) next

  dd[, feature_plot := factor(
    molecular_feature,
    levels = rev(molecular_feature)
  )]

  this_colour <- unname(COHORT_COLOURS[cohort_name])

  p_forest <- ggplot(
    dd,
    aes(
      x = molecular_adjusted_il17rb_hr_per_1sd,
      y = feature_plot
    )
  ) +
    geom_vline(
      xintercept = 1,
      linetype = 2,
      colour = COL_GREY
    ) +
    geom_errorbar(
      aes(
        xmin = adjusted_ci_low,
        xmax = adjusted_ci_high
      ),
      orientation = "y",
      width = 0.15,
      linewidth = 0.80,
      colour = this_colour
    ) +
    geom_point(size = 3.4, colour = this_colour) +
    scale_x_log10() +
    labs(
      x = "IL17RB HR per 1 SD after molecular adjustment (log scale)",
      y = NULL,
      title = paste0(
        cohort_name,
        ": IL17RB after separate molecular adjustments"
      ),
      subtitle = "Each row uses its own same-sample age + sex + early/advanced-stage base model"
    ) +
    theme_publication()

  save_plot_png(
    p_forest,
    file.path(
      FOREST_DIR,
      paste0(
        cohort_name,
        "_IL17RB_molecular_adjustment_forest"
      )
    ),
    width = 7.5,
    height = 5.2
  )
}


# ==============================================================================
# 10. COMPACT JOINT KEY-MOLECULAR MODEL
# ==============================================================================

log_msg("")
log_msg("---- Compact joint key-molecular model ----")

joint_features <- c(
  "mol_MMR",
  "mol_KRAS",
  "mol_BRAF",
  "mol_LOCATION"
)

joint_feature_label <- "MMR + KRAS + BRAF + tumour location"

fit_joint_key_model <- function(cohort_name) {
  idx <- cohort_indices[[cohort_name]]
  scale_z <- scales[[cohort_name]]$z

  d <- data.table(
    id = gse_meta$sample_id[idx],
    time = safe_num(gse_meta$os_time_months[idx]),
    event = as.integer(gse_meta$os_event[idx]),
    age_years = safe_num(gse_meta$age_years[idx]),
    sex = make_sex_factor(gse_meta$sex[idx]),
    stage_binary = make_binary_stage(gse_meta$stage_group[idx]),
    il17rb_z = scale_z[idx],
    MMR = gse_meta$mol_MMR[idx],
    KRAS = gse_meta$mol_KRAS[idx],
    BRAF = gse_meta$mol_BRAF[idx],
    LOCATION = gse_meta$mol_LOCATION[idx]
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_binary) &
      is.finite(il17rb_z) &
      !is.na(MMR) &
      !is.na(KRAS) &
      !is.na(BRAF) &
      !is.na(LOCATION)
  ]

  if (nrow(d) == 0L) {
    return(list(
      result = data.table(
        cohort = cohort_name,
        status = "NOT_ESTIMABLE",
        reason = "No complete cases"
      ),
      coefficients = data.table()
    ))
  }

  d[, age10 := (age_years - mean(age_years)) / 10]

  factor_cols <- c("MMR", "KRAS", "BRAF", "LOCATION")
  for (cc in factor_cols) {
    set(
      d,
      j = cc,
      value = droplevels(d[[cc]])
    )
  }

  # Check zero-event molecular categories before fitting.
  zero_event_problem <- FALSE

  for (cc in factor_cols) {
    z <- d[, .(
      events = sum(event == 1L)
    ), by = cc]

    if (any(z$events == 0L)) {
      zero_event_problem <- TRUE
    }
  }

  fit_base <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_binary + il17rb_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  if (zero_event_problem) {
    return(list(
      result = data.table(
        cohort = cohort_name,
        analysis_role = cohort_roles[[cohort_name]],
        molecular_panel = joint_feature_label,
        status = "NOT_ESTIMABLE",
        reason = "At least one molecular category has zero OS events",
        n = nrow(d),
        events = sum(d$event == 1L)
      ),
      coefficients = extract_coefficients(
        fit_base,
        cohort_name,
        joint_feature_label,
        "Same-sample clinical + IL17RB base"
      )
    ))
  }

  fit_joint <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_binary + il17rb_z +
      MMR + KRAS + BRAF + LOCATION,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  epdf <- sum(d$event == 1L) / model_df(fit_joint)

  ss0 <- summary(fit_base)
  ss1 <- summary(fit_joint)
  i0 <- which(rownames(ss0$coefficients) == "il17rb_z")
  i1 <- which(rownames(ss1$coefficients) == "il17rb_z")

  beta0 <- ss0$coefficients[i0, "coef"]
  beta1 <- ss1$coefficients[i1, "coef"]

  attenuation_pct <- if (abs(beta0) > 1e-12) {
    100 * (abs(beta0) - abs(beta1)) / abs(beta0)
  } else {
    NA_real_
  }

  lr <- lrt_from_models(fit_base, fit_joint)
  stab <- check_fit_stability(fit_joint)

  status <- if (
    epdf >= MIN_EP_PER_DF_JOINT &&
      stab$all_coefficients_finite &&
      stab$all_standard_errors_finite &&
      !stab$suspicious_large_beta &&
      !stab$suspicious_large_se
  ) {
    "ESTIMATED_STABLE"
  } else {
    "ESTIMATED_CAUTION"
  }

  result <- data.table(
    cohort = cohort_name,
    analysis_role = cohort_roles[[cohort_name]],
    molecular_panel = joint_feature_label,
    status = status,
    reason = ifelse(
      epdf < MIN_EP_PER_DF_JOINT,
      paste0(
        "Events/model-df < ",
        MIN_EP_PER_DF_JOINT,
        "; interpret cautiously"
      ),
      ""
    ),
    n = nrow(d),
    events = sum(d$event == 1L),
    model_df = model_df(fit_joint),
    events_per_model_df = epdf,
    low_epv_lt10 = epdf < MIN_EP_PER_DF_JOINT,
    base_il17rb_hr_per_1sd =
      ss0$conf.int[i0, "exp(coef)"],
    base_ci_low =
      ss0$conf.int[i0, "lower .95"],
    base_ci_high =
      ss0$conf.int[i0, "upper .95"],
    base_il17rb_p =
      ss0$coefficients[i0, "Pr(>|z|)"],
    joint_adjusted_il17rb_hr_per_1sd =
      ss1$conf.int[i1, "exp(coef)"],
    joint_ci_low =
      ss1$conf.int[i1, "lower .95"],
    joint_ci_high =
      ss1$conf.int[i1, "upper .95"],
    joint_adjusted_il17rb_p =
      ss1$coefficients[i1, "Pr(>|z|)"],
    attenuation_of_abs_logHR_pct =
      attenuation_pct,
    molecular_panel_added_lrt_chisq =
      lr$chisq,
    molecular_panel_added_lrt_df =
      lr$df,
    molecular_panel_added_lrt_p =
      lr$p,
    all_coefficients_finite =
      stab$all_coefficients_finite,
    all_standard_errors_finite =
      stab$all_standard_errors_finite,
    suspicious_large_beta =
      stab$suspicious_large_beta,
    suspicious_large_se =
      stab$suspicious_large_se
  )

  list(
    result = result,
    coefficients = rbind(
      extract_coefficients(
        fit_base,
        cohort_name,
        joint_feature_label,
        "Same-sample clinical + IL17RB base"
      ),
      extract_coefficients(
        fit_joint,
        cohort_name,
        joint_feature_label,
        "Clinical + IL17RB + joint key molecular panel"
      ),
      fill = TRUE
    )
  )
}

joint_results_list <- list()
joint_coef_list <- list()

for (cohort_name in names(cohort_indices)) {
  obj <- fit_joint_key_model(cohort_name)
  joint_results_list[[length(joint_results_list) + 1L]] <- obj$result

  if (nrow(obj$coefficients) > 0L) {
    joint_coef_list[[length(joint_coef_list) + 1L]] <- obj$coefficients
  }
}

joint_results <- rbindlist(
  joint_results_list,
  fill = TRUE,
  use.names = TRUE
)

joint_coefficients <- rbindlist(
  joint_coef_list,
  fill = TRUE,
  use.names = TRUE
)

write_dt(
  joint_results,
  file.path(TABLE_DIR, "08_joint_key_molecular_confounding_model.csv")
)

write_dt(
  joint_coefficients,
  file.path(TABLE_DIR, "09_joint_key_molecular_model_coefficients.csv")
)


# ==============================================================================


# 12. KEY ROBUSTNESS SUMMARY
# ==============================================================================

estimated <- confounding_results[
  status == "ESTIMATED" &
    is.finite(attenuation_of_abs_logHR_pct)
]

key_rows <- list()

for (cohort_name in names(cohort_indices)) {
  dd <- estimated[cohort == cohort_name]

  if (nrow(dd) == 0L) {
    key_rows[[length(key_rows) + 1L]] <- data.table(
      cohort = cohort_name,
      n_estimated_molecular_adjustments = 0L,
      largest_positive_attenuation_pct = NA_real_,
      feature_with_largest_attenuation = NA_character_,
      smallest_adjusted_il17rb_hr = NA_real_,
      largest_adjusted_il17rb_hr = NA_real_
    )
    next
  }

  ii <- which.max(dd$attenuation_of_abs_logHR_pct)

  key_rows[[length(key_rows) + 1L]] <- data.table(
    cohort = cohort_name,
    n_estimated_molecular_adjustments = nrow(dd),
    largest_positive_attenuation_pct =
      dd$attenuation_of_abs_logHR_pct[ii],
    feature_with_largest_attenuation =
      dd$molecular_feature[ii],
    smallest_adjusted_il17rb_hr =
      min(
        dd$molecular_adjusted_il17rb_hr_per_1sd,
        na.rm = TRUE
      ),
    largest_adjusted_il17rb_hr =
      max(
        dd$molecular_adjusted_il17rb_hr_per_1sd,
        na.rm = TRUE
      )
  )
}

key_robustness <- rbindlist(key_rows, fill = TRUE)

write_dt(
  key_robustness,
  file.path(TABLE_DIR, "11_molecular_confounding_key_robustness_summary.csv")
)


# ==============================================================================

# Preserve accepted GSE results before the TCGA sub-analysis reuses common names.
gse_confounding_results_final <- copy(confounding_results)
gse_joint_results_final <- copy(joint_results)
gse_key_robustness_final <- copy(key_robustness)
gse_molecular_specs_final <- copy(molecular_specs)
gse_joint_feature_label_final <- joint_feature_label
freeze_check_final <- copy(freeze_check)



# ==============================================================================
# PART B — TCGA-COAD MOLECULAR / GENOMIC CONFOUNDING
# ==============================================================================

# ==============================================================================
# 0. SETTINGS — TCGA-COAD PART
# ==============================================================================

TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "TCGA")
FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "TCGA")
LOG_DIR <- file.path(FINAL_OUT_ROOT, "logs", "TCGA")

EXTERNAL_ANNOTATION_ROOT <- file.path(PROJECT_ROOT, "external_annotations")
SOURCE_ROOT <- file.path(EXTERNAL_ANNOTATION_ROOT, "cbioportal_cache")

CBIO_STUDY_ID <- "coadread_tcga_pan_can_atlas_2018"
CBIO_ARCHIVE_NAME <- paste0(CBIO_STUDY_ID, ".tar.gz")
CBIO_ARCHIVE <- file.path(SOURCE_ROOT, CBIO_ARCHIVE_NAME)
CBIO_EXTRACT_ROOT <- file.path(SOURCE_ROOT, CBIO_STUDY_ID)

CBIO_URLS <- c(
  paste0("https://datahub.assets.cbioportal.org/", CBIO_ARCHIVE_NAME),
  paste0("https://cbioportal-datahub.s3.amazonaws.com/", CBIO_ARCHIVE_NAME)
)

CMS_LABEL_FILE <- file.path(
  EXTERNAL_ANNOTATION_ROOT,
  "cms_labels_public_all.txt"
)
CMS_SYNAPSE_ENTITY <- "syn4978511"

SCRIPT_VERSION_TCGA <- "04a_TCGA_molecular_genomic_confounding_v1.4_integrated"
SPLINE_DF <- 3L
MIN_EP_PER_DF <- 10

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_ROOT, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "04_TCGA_molecular_confounding_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)

# ==============================================================================
# 1. PACKAGES AND HELPERS
# ==============================================================================

required_cran <- c(
  "data.table",
  "survival",
  "ggplot2",
  "httr2",
  "jsonlite",
  "patchwork"
)

missing_cran <- required_cran[
  !required_cran %in% rownames(installed.packages())
]

if (length(missing_cran) > 0L) {
  message(
    "Installing missing CRAN packages: ",
    paste(missing_cran, collapse = ", ")
  )
  install.packages(missing_cran)
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

log_msg <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}

fail <- function(...) {
  txt <- paste0(...)
  cat("ERROR: ", txt, "\n", file = LOG_FILE, append = TRUE)
  stop(txt, call. = FALSE)
}

warn_log <- function(...) {
  txt <- paste0(...)
  warning(txt, call. = FALSE)
  cat("WARNING: ", txt, "\n", file = LOG_FILE, append = TRUE)
}

write_dt <- function(x, path) {
  fwrite(as.data.table(x), path, na = "")
  log_msg(
    "Wrote: ",
    sub(paste0("^", PROJECT_ROOT, "/?"), "", path)
  )
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

clean_text <- function(x) {
  z <- trimws(as.character(x))
  z[z %in% c(
    "", "NA", "N/A", "na", "n/a", "ND", "nd",
    "--", "'--", "Unknown", "unknown",
    "Not Available", "not available", "[Not Available]",
    "[Not Applicable]", "Not Reported", "not reported"
  )] <- NA_character_
  z
}

fmt_p <- function(p) {
  if (length(p) == 0L || is.na(p)) return("NA")
  if (p < 0.001) {
    return(format(p, scientific = TRUE, digits = 3))
  }
  format(round(p, 3), nsmall = 3)
}

save_plot_png <- function(
  p, base_path, width = 7.2, height = 5.2, dpi = FIG_DPI
) {
  out <- paste0(base_path, ".png")
  ggsave(
    filename = out, plot = p,
    width = width, height = height, units = "in",
    dpi = dpi, bg = "white"
  )
  invisible(out)
}

theme_publication <- function(base_size = 12.5) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 12, colour = COL_BLACK),
      axis.title = element_text(face = "bold", size = 12.5),
      axis.text = element_text(size = 11.2, colour = COL_BLACK),
      legend.title = element_text(face = "bold", size = 11.8),
      legend.text = element_text(size = 11),
      legend.position = "bottom",
      strip.text = element_text(face = "bold", size = 12)
    )
}

tcga_patient_id <- function(x) {
  z <- toupper(clean_text(x))
  out <- rep(NA_character_, length(z))

  good <- !is.na(z) &
    grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", z)

  out[good] <- substr(z[good], 1L, 12L)
  out
}

make_sex_factor <- function(x) {
  z <- tolower(clean_text(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("female", "f")] <- "Female"
  out[z %in% c("male", "m")] <- "Male"
  factor(out, levels = c("Female", "Male"))
}

make_stage_factor <- function(x) {
  z <- clean_text(x)
  z[!z %in% c("I", "II", "III", "IV")] <- NA_character_
  factor(z, levels = c("I", "II", "III", "IV"))
}

model_df <- function(fit) attr(logLik(fit), "df")
model_loglik <- function(fit) as.numeric(logLik(fit))

model_cindex <- function(fit) {
  z <- summary(fit)$concordance
  if (length(z) < 2L) {
    return(c(cindex = NA_real_, se = NA_real_))
  }
  c(
    cindex = unname(z[1]),
    se = unname(z[2])
  )
}

lrt_from_models <- function(smaller, larger) {
  ll0 <- logLik(smaller)
  ll1 <- logLik(larger)

  chisq <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  df_diff <- attr(ll1, "df") - attr(ll0, "df")

  p <- if (df_diff > 0L) {
    pchisq(chisq, df = df_diff, lower.tail = FALSE)
  } else {
    NA_real_
  }

  list(
    chisq = chisq,
    df = df_diff,
    p = p
  )
}

check_fit_stability <- function(fit) {
  cf <- coef(fit)
  se <- sqrt(diag(vcov(fit)))

  data.table(
    all_coefficients_finite = all(is.finite(cf)),
    all_standard_errors_finite = all(is.finite(se)),
    max_abs_beta = max(abs(cf), na.rm = TRUE),
    max_se = max(se, na.rm = TRUE),
    suspicious_large_beta = any(abs(cf) > 10, na.rm = TRUE),
    suspicious_large_se = any(se > 10, na.rm = TRUE)
  )
}

extract_ph <- function(
  fit,
  feature,
  model_name
) {
  zz <- tryCatch(
    cox.zph(
      fit,
      transform = "km",
      terms = TRUE,
      singledf = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(zz)) {
    return(data.table(
      molecular_feature = feature,
      model = model_name,
      term = NA_character_,
      chisq = NA_real_,
      p = NA_real_,
      note = "cox.zph failed"
    ))
  }

  tab <- as.data.table(
    zz$table,
    keep.rownames = "term"
  )

  chisq_col <- grep(
    "^chisq$",
    names(tab),
    ignore.case = TRUE,
    value = TRUE
  )

  p_col <- grep(
    "^p$",
    names(tab),
    ignore.case = TRUE,
    value = TRUE
  )

  data.table(
    molecular_feature = feature,
    model = model_name,
    term = tab$term,
    chisq = if (length(chisq_col) == 1L) {
      tab[[chisq_col]]
    } else {
      NA_real_
    },
    p = if (length(p_col) == 1L) {
      tab[[p_col]]
    } else {
      NA_real_
    },
    note = ""
  )
}

first_matching_column <- function(
  dt,
  exact = character(),
  regex = NULL
) {
  exact_hit <- exact[exact %in% names(dt)]
  if (length(exact_hit) > 0L) {
    return(exact_hit[1])
  }

  if (!is.null(regex)) {
    rg <- grep(
      regex,
      names(dt),
      ignore.case = TRUE,
      value = TRUE,
      perl = TRUE
    )

    if (length(rg) > 0L) {
      return(rg[1])
    }
  }

  NA_character_
}


# ==============================================================================
# 2. VERIFY FROZEN TCGA INPUT
# ==============================================================================

log_msg("============================================================")
log_msg("TCGA MOLECULAR / GENOMIC CONFOUNDING ANALYSIS")
log_msg("============================================================")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("Script version: ", SCRIPT_VERSION_TCGA)

for (f in c(TCGA_RDS, FREEZE_MANIFEST)) {
  if (!file.exists(f)) {
    fail("Required frozen input not found: ", f)
  }
}

freeze_manifest <- fread(FREEZE_MANIFEST)
freeze_row <- freeze_manifest[dataset == "TCGA-COAD"]

if (nrow(freeze_row) != 1L) {
  fail(
    "Expected one TCGA-COAD row in freeze manifest; found ",
    nrow(freeze_row),
    "."
  )
}

expected_md5 <- tolower(freeze_row$md5[1])
observed_md5 <- tolower(unname(tools::md5sum(TCGA_RDS)))

freeze_check <- data.table(
  dataset = "TCGA-COAD",
  file = basename(TCGA_RDS),
  expected_md5 = expected_md5,
  observed_md5 = observed_md5,
  md5_match = identical(expected_md5, observed_md5)
)

write_dt(
  freeze_check,
  file.path(TABLE_DIR, "00_frozen_TCGA_MD5_verification.csv")
)

if (!freeze_check$md5_match) {
  fail("Frozen TCGA object failed MD5 verification.")
}

tcga <- readRDS(TCGA_RDS)

if (is.null(tcga$object_version) || tcga$object_version != "1.2-v3") {
  fail(
    "Unexpected TCGA object version: ",
    ifelse(is.null(tcga$object_version), "<missing>", tcga$object_version)
  )
}

log_msg("Frozen TCGA MD5 verification: PASS")
log_msg("TCGA object version: ", tcga$object_version)


# ==============================================================================
# 3. DOWNLOAD / EXTRACT cBioPortal COADREAD PANCANCER ATLAS STUDY
# ==============================================================================

log_msg("")
log_msg("---- Acquiring curated cBioPortal PanCancer Atlas study ----")

download_attempts <- data.table(
  url = CBIO_URLS,
  attempted = FALSE,
  success = FALSE,
  message = NA_character_
)

download_needed <- !file.exists(CBIO_ARCHIVE) ||
  file.info(CBIO_ARCHIVE)$size < 10000

if (download_needed) {
  if (file.exists(CBIO_ARCHIVE)) {
    unlink(CBIO_ARCHIVE)
  }

  success <- FALSE

  for (i in seq_along(CBIO_URLS)) {
    u <- CBIO_URLS[i]
    download_attempts$attempted[i] <- TRUE

    log_msg("Trying: ", u)

    ans <- tryCatch(
      {
        suppressWarnings(
          download.file(
            u,
            destfile = CBIO_ARCHIVE,
            mode = "wb",
            quiet = FALSE,
            method = "libcurl"
          )
        )

        file.exists(CBIO_ARCHIVE) &&
          file.info(CBIO_ARCHIVE)$size >= 10000
      },
      error = function(e) {
        download_attempts$message[i] <<- conditionMessage(e)
        FALSE
      }
    )

    if (isTRUE(ans)) {
      download_attempts$success[i] <- TRUE
      download_attempts$message[i] <- "downloaded"
      success <- TRUE
      break
    } else {
      if (file.exists(CBIO_ARCHIVE)) unlink(CBIO_ARCHIVE)
    }
  }

  if (!success) {
    write_dt(
      download_attempts,
      file.path(TABLE_DIR, "01_cBioPortal_download_attempts.csv")
    )

    fail(
      "Could not download the cBioPortal study archive. ",
      "Manually download ",
      CBIO_ARCHIVE_NAME,
      " from the cBioPortal Data Sets page and place it at: ",
      CBIO_ARCHIVE
    )
  }
} else {
  download_attempts <- data.table(
    url = "local cached archive",
    attempted = FALSE,
    success = TRUE,
    message = "reused existing archive"
  )
}

write_dt(
  download_attempts,
  file.path(TABLE_DIR, "01_cBioPortal_download_attempts.csv")
)

archive_md5 <- tolower(unname(tools::md5sum(CBIO_ARCHIVE)))

if (dir.exists(CBIO_EXTRACT_ROOT)) {
  unlink(
    CBIO_EXTRACT_ROOT,
    recursive = TRUE,
    force = TRUE
  )
}

dir.create(
  CBIO_EXTRACT_ROOT,
  recursive = TRUE,
  showWarnings = FALSE
)

untar(
  CBIO_ARCHIVE,
  exdir = CBIO_EXTRACT_ROOT
)

all_cbio_files <- list.files(
  CBIO_EXTRACT_ROOT,
  recursive = TRUE,
  full.names = TRUE,
  all.files = FALSE
)

if (length(all_cbio_files) == 0L) {
  fail("cBioPortal archive extracted but no files were found.")
}

file_inventory <- data.table(
  relative_path = sub(
    paste0("^", CBIO_EXTRACT_ROOT, "/?"),
    "",
    all_cbio_files
  ),
  basename = basename(all_cbio_files),
  size_bytes = file.info(all_cbio_files)$size
)

write_dt(
  file_inventory,
  file.path(TABLE_DIR, "02_cBioPortal_study_file_inventory.csv")
)

source_manifest <- data.table(
  source = c(
    "Frozen TCGA-COAD RDS",
    "cBioPortal PanCancer Atlas archive"
  ),
  identifier = c(
    "TCGA_COAD_clean_harmonized.rds",
    CBIO_STUDY_ID
  ),
  local_path = c(
    TCGA_RDS,
    CBIO_ARCHIVE
  ),
  md5 = c(
    observed_md5,
    archive_md5
  ),
  retrieved_or_verified = as.character(Sys.time())
)

write_dt(
  source_manifest,
  file.path(TABLE_DIR, "03_source_provenance_manifest.csv")
)


# ==============================================================================
# 4. LOCATE AND READ cBioPortal FILES
# ==============================================================================

find_cbio_file <- function(
  preferred_basenames = character(),
  regex = NULL,
  required = TRUE
) {
  b <- basename(all_cbio_files)

  for (nm in preferred_basenames) {
    hit <- which(tolower(b) == tolower(nm))
    if (length(hit) > 0L) return(all_cbio_files[hit[1]])
  }

  if (!is.null(regex)) {
    hit <- grep(
      regex,
      b,
      ignore.case = TRUE,
      perl = TRUE
    )
    if (length(hit) > 0L) return(all_cbio_files[hit[1]])
  }

  if (required) {
    fail(
      "Required cBioPortal file not found. Preferred names: ",
      paste(preferred_basenames, collapse = ", "),
      ifelse(is.null(regex), "", paste0("; regex=", regex))
    )
  }

  NA_character_
}

clinical_sample_file <- find_cbio_file(
  preferred_basenames = c("data_clinical_sample.txt"),
  regex = "clinical.*sample.*\\.txt$"
)

clinical_patient_file <- find_cbio_file(
  preferred_basenames = c("data_clinical_patient.txt"),
  regex = "clinical.*patient.*\\.txt$"
)

mutation_file <- find_cbio_file(
  preferred_basenames = c(
    "data_mutations.txt",
    "data_mutations_extended.txt"
  ),
  regex = "^data_mutations.*\\.txt(\\.gz)?$"
)

read_cbio_clinical <- function(path) {
  lines <- readLines(
    path,
    warn = FALSE,
    n = 40L
  )

  header_line <- which(
    grepl(
      "^(PATIENT_ID|SAMPLE_ID)\\t",
      lines
    )
  )

  if (length(header_line) == 0L) {
    # Most sample-level files start PATIENT_ID then SAMPLE_ID.
    header_line <- which(
      grepl(
        "^PATIENT_ID.*\\tSAMPLE_ID",
        lines
      )
    )
  }

  if (length(header_line) == 0L) {
    fail("Could not identify clinical table header in: ", path)
  }

  fread(
    path,
    sep = "\t",
    skip = header_line[1] - 1L,
    header = TRUE,
    fill = TRUE,
    data.table = TRUE,
    check.names = FALSE
  )
}

cbio_sample <- read_cbio_clinical(clinical_sample_file)
cbio_patient <- read_cbio_clinical(clinical_patient_file)

if (!"PATIENT_ID" %in% names(cbio_patient)) {
  fail("cBioPortal patient clinical file lacks PATIENT_ID.")
}

if (
  !"PATIENT_ID" %in% names(cbio_sample) ||
    !"SAMPLE_ID" %in% names(cbio_sample)
) {
  fail(
    "cBioPortal sample clinical file must contain PATIENT_ID and SAMPLE_ID."
  )
}

cbio_patient[, PATIENT_ID := tcga_patient_id(PATIENT_ID)]
cbio_sample[, PATIENT_ID := tcga_patient_id(PATIENT_ID)]
cbio_sample[, SAMPLE_ID := toupper(clean_text(SAMPLE_ID))]

cbio_patient <- cbio_patient[!is.na(PATIENT_ID)]
cbio_sample <- cbio_sample[!is.na(PATIENT_ID)]


# ==============================================================================
# 5. BUILD FROZEN TCGA PATIENT / SELECTED-SAMPLE MAP
# ==============================================================================

tcga_expr <- tcga$log2_tpm1
tcga_meta <- as.data.table(copy(tcga$metadata))
tcga_anno <- as.data.table(copy(tcga$gene_annotation))
tcga_il17_map <- as.data.table(copy(tcga$il17_mapping))

required_tcga_meta <- c(
  "patient_id",
  "age_years",
  "sex",
  "stage_group",
  "os_time_days",
  "os_event",
  "os_eligible"
)

missing_tcga_meta <- setdiff(
  required_tcga_meta,
  names(tcga_meta)
)

if (length(missing_tcga_meta) > 0L) {
  fail(
    "Frozen TCGA metadata missing: ",
    paste(missing_tcga_meta, collapse = ", ")
  )
}

tcga_meta[, patient_id := tcga_patient_id(patient_id)]

if (anyNA(tcga_meta$patient_id)) {
  fail("Frozen TCGA metadata contains unresolvable patient IDs.")
}

selected_map <- as.data.table(
  copy(tcga$selected_primary_samples)
)

if (
  !"patient_id" %in% names(selected_map) ||
    !"sample_barcode" %in% names(selected_map)
) {
  fail(
    "Frozen selected_primary_samples does not contain ",
    "patient_id + sample_barcode."
  )
}

selected_map[, patient_id := tcga_patient_id(patient_id)]
selected_map[, sample_barcode := toupper(clean_text(sample_barcode))]

selected_map <- unique(
  selected_map[, .(
    patient_id,
    selected_sample_barcode = sample_barcode
  )]
)

if (anyDuplicated(selected_map$patient_id)) {
  fail("Frozen selected-primary map has duplicate patient IDs.")
}

patient_map <- merge(
  tcga_meta[, .(patient_id)],
  selected_map,
  by = "patient_id",
  all.x = TRUE
)

patient_map[, in_cbio_patient := patient_id %in% cbio_patient$PATIENT_ID]
patient_map[, in_cbio_sample := patient_id %in% cbio_sample$PATIENT_ID]

merge_accounting <- data.table(
  frozen_tcga_patients = nrow(patient_map),
  overlap_cbio_patient_file = sum(patient_map$in_cbio_patient),
  overlap_cbio_sample_file = sum(patient_map$in_cbio_sample),
  missing_from_cbio_patient_file = sum(!patient_map$in_cbio_patient),
  missing_from_cbio_sample_file = sum(!patient_map$in_cbio_sample)
)

write_dt(
  merge_accounting,
  file.path(TABLE_DIR, "04_TCGA_cBioPortal_patient_merge_accounting.csv")
)


# ==============================================================================
# 6. SELECT ONE cBioPortal SAMPLE-LEVEL CLINICAL ROW PER FROZEN PATIENT
# ==============================================================================

select_cbio_sample_row <- function(
  patient_id,
  selected_barcode
) {
  d <- cbio_sample[PATIENT_ID == patient_id]

  if (nrow(d) == 0L) return(NULL)

  d <- copy(d)
  d[, exact_selected := (
    !is.na(selected_barcode) &
      SAMPLE_ID == selected_barcode
  )]

  # cBioPortal TCGA sample IDs often omit the vial suffix. Compare the
  # sample-level prefix as an additional deterministic matching rule.
  d[, sample_prefix_match := (
    !is.na(selected_barcode) &
      substr(SAMPLE_ID, 1L, 15L) ==
      substr(selected_barcode, 1L, 15L)
  )]

  setorder(
    d,
    -exact_selected,
    -sample_prefix_match,
    SAMPLE_ID
  )

  d[1]
}

selected_cbio_rows <- lapply(
  seq_len(nrow(patient_map)),
  function(i) {
    select_cbio_sample_row(
      patient_map$patient_id[i],
      patient_map$selected_sample_barcode[i]
    )
  }
)

selected_cbio_rows <- selected_cbio_rows[
  !vapply(selected_cbio_rows, is.null, logical(1))
]

cbio_sample_selected <- if (length(selected_cbio_rows) > 0L) {
  rbindlist(selected_cbio_rows, fill = TRUE)
} else {
  data.table()
}

if (nrow(cbio_sample_selected) > 0L) {
  if (anyDuplicated(cbio_sample_selected$PATIENT_ID)) {
    fail("Duplicate patients remain in selected cBioPortal sample table.")
  }
}


# ==============================================================================
# 7. MUTATION PROFILE: KRAS / BRAF
# ==============================================================================

log_msg("")
log_msg("---- Deriving KRAS/BRAF status from profiled mutation cases ----")

case_list_files <- list.files(
  CBIO_EXTRACT_ROOT,
  recursive = TRUE,
  full.names = TRUE,
  pattern = "\\.txt$"
)

case_list_files <- case_list_files[
  grepl(
    "case.?lists?|cases_",
    case_list_files,
    ignore.case = TRUE
  )
]

parse_case_list_ids <- function(path) {
  x <- readLines(path, warn = FALSE)

  row <- grep(
    "^case_list_ids\\s*:",
    x,
    ignore.case = TRUE,
    value = TRUE
  )

  if (length(row) == 0L) return(character())

  txt <- sub(
    "^case_list_ids\\s*:\\s*",
    "",
    row[1],
    ignore.case = TRUE
  )

  # cBioPortal case-list IDs are tab-delimited. Use POSIX whitespace
  # rather than "\\t" inside a TRE character class, which can be interpreted
  # as the literal letter "t" rather than a tab on some R builds.
  ids <- unlist(
    strsplit(
      txt,
      "[[:space:],;]+"
    )
  )

  ids <- toupper(trimws(ids))
  ids[nzchar(ids)]
}

case_list_meta <- rbindlist(
  lapply(
    case_list_files,
    function(f) {
      ids <- parse_case_list_ids(f)
      txt <- paste(
        readLines(f, warn = FALSE, n = 10L),
        collapse = " "
      )

      data.table(
        path = f,
        basename = basename(f),
        n_ids = length(ids),
        mentions_sequenced = grepl(
          "sequenc|mutation",
          paste(basename(f), txt),
          ignore.case = TRUE
        )
      )
    }
  ),
  fill = TRUE
)

sequenced_candidates <- case_list_meta[
  mentions_sequenced == TRUE &
    n_ids > 0L
]

if (nrow(sequenced_candidates) == 0L) {
  fail(
    "Could not identify a cBioPortal case list defining mutation-profiled ",
    "samples. Wild-type calls will not be inferred without a profiled case list."
  )
}

sequenced_candidates[
  ,
  priority := fifelse(
    grepl("sequenced", basename, ignore.case = TRUE),
    1L,
    2L
  )
]

setorder(
  sequenced_candidates,
  priority,
  -n_ids,
  basename
)

sequenced_case_file <- sequenced_candidates$path[1]
sequenced_sample_ids <- parse_case_list_ids(sequenced_case_file)
sequenced_patient_ids <- unique(
  tcga_patient_id(sequenced_sample_ids)
)
sequenced_patient_ids <- sequenced_patient_ids[
  !is.na(sequenced_patient_ids)
]

# The PanCancer Atlas COAD/READ mutation-profile case list should contain
# hundreds of samples. A very small parsed list indicates a delimiter/parser
# failure and must never be used to assign wild-type status.
if (length(sequenced_sample_ids) < 100L) {
  fail(
    "Mutation-profile case-list parsing produced only ",
    length(sequenced_sample_ids),
    " sample IDs. Expected hundreds of COAD/READ profiled samples. ",
    "Wild-type calls were NOT assigned. Inspect ",
    sequenced_case_file,
    " before continuing."
  )
}

case_description <- paste(
  readLines(sequenced_case_file, warn = FALSE),
  collapse = " "
)

expected_case_count <- suppressWarnings(
  as.integer(
    sub(
      ".*\\(([0-9]+) samples?\\).*",
      "\\1",
      case_description
    )
  )
)

if (!is.finite(expected_case_count)) {
  expected_case_count <- NA_integer_
}

case_list_audit <- data.table(
  case_list_file = basename(sequenced_case_file),
  parsed_sample_ids = length(sequenced_sample_ids),
  parsed_patient_ids = length(sequenced_patient_ids),
  expected_count_from_description = expected_case_count,
  count_matches_description = ifelse(
    is.na(expected_case_count),
    NA,
    length(sequenced_sample_ids) == expected_case_count
  )
)

write_dt(
  case_list_audit,
  file.path(TABLE_DIR, "05a_mutation_profile_case_list_audit.csv")
)

if (
  !is.na(expected_case_count) &&
    length(sequenced_sample_ids) != expected_case_count
) {
  fail(
    "Mutation-profile case-list count mismatch: parsed ",
    length(sequenced_sample_ids),
    " but description reports ",
    expected_case_count,
    ". Wild-type calls were NOT assigned."
  )
}

log_msg(
  "Mutation-profile case list: ",
  basename(sequenced_case_file),
  " (",
  length(sequenced_sample_ids),
  " sample IDs; ",
  length(sequenced_patient_ids),
  " patient IDs)"
)

# Read KRAS/BRAF mutation records directly from the SAME verified cBioPortal
# PanCancer Atlas archive that supplied the clinical/molecular annotations.
#
# This is analytically equivalent to querying the cBioPortal mutation endpoint
# for the study's mutation-profiled cases, but is substantially more portable:
# it avoids local SSL/certificate-chain failures and makes the final pipeline
# reproducible from the cached, MD5-recorded public archive.
#
# Wild-type status is still assigned ONLY among patients present in the
# mutation-profile case list above. Unprofiled patients remain missing.

read_cbio_mutation_subset <- function(path) {
  head_lines <- readLines(
    path,
    warn = FALSE,
    n = 300L
  )

  header_hit <- which(
    grepl(
      "Tumor_Sample_Barcode",
      head_lines,
      fixed = TRUE
    ) &
      grepl(
        "\t",
        head_lines,
        fixed = TRUE
      )
  )

  if (length(header_hit) == 0L) {
    fail(
      "Could not identify a MAF-style mutation-table header in: ",
      path
    )
  }

  header_line <- header_hit[1L]

  header_names <- strsplit(
    head_lines[header_line],
    "\t",
    fixed = TRUE
  )[[1L]]

  normalise_header <- function(x) {
    tolower(
      gsub(
        "[^A-Za-z0-9]+",
        "_",
        trimws(x)
      )
    )
  }

  norm <- normalise_header(
    header_names
  )

  first_col <- function(candidates, required = TRUE) {
    hit <- match(
      candidates,
      norm,
      nomatch = 0L
    )

    hit <- hit[
      hit > 0L
    ]

    if (length(hit) > 0L) {
      return(
        header_names[
          hit[1L]
        ]
      )
    }

    if (required) {
      fail(
        "Required mutation-table column not found. Tried: ",
        paste(
          candidates,
          collapse = ", "
        ),
        ". File: ",
        path
      )
    }

    NA_character_
  }

  gene_col <- first_col(
    c(
      "hugo_symbol",
      "gene_symbol",
      "gene"
    ),
    required = FALSE
  )

  entrez_col <- first_col(
    c(
      "entrez_gene_id",
      "entrez_geneid",
      "entrez_id"
    ),
    required = FALSE
  )

  if (
    is.na(gene_col) &&
      is.na(entrez_col)
  ) {
    fail(
      "Mutation table contains neither a gene-symbol nor an Entrez-gene column: ",
      path
    )
  }

  sample_col <- first_col(
    c(
      "tumor_sample_barcode",
      "tumour_sample_barcode",
      "sample_id"
    )
  )

  class_col <- first_col(
    c(
      "variant_classification",
      "mutation_type",
      "variant_type"
    )
  )

  status_col <- first_col(
    c(
      "mutation_status",
      "somatic_status"
    ),
    required = FALSE
  )

  select_cols <- unique(
    na.omit(
      c(
        gene_col,
        entrez_col,
        sample_col,
        class_col,
        status_col
      )
    )
  )

  d <- fread(
    path,
    sep = "\t",
    skip = header_line - 1L,
    header = TRUE,
    select = select_cols,
    fill = TRUE,
    data.table = TRUE,
    check.names = FALSE,
    showProgress = TRUE
  )

  if (!is.na(gene_col)) {
    d[
      ,
      gene_symbol :=
        toupper(
          clean_text(
            get(gene_col)
          )
        )
    ]
  } else {
    d[
      ,
      gene_symbol :=
        NA_character_
    ]
  }

  if (!is.na(entrez_col)) {
    d[
      ,
      entrez_gene_id :=
        suppressWarnings(
          as.integer(
            get(entrez_col)
          )
        )
    ]
  } else {
    d[
      ,
      entrez_gene_id :=
        NA_integer_
    ]
  }

  # Complete the two target-gene identifiers deterministically if one source
  # column is absent/missing.
  d[
    gene_symbol == "KRAS" &
      is.na(entrez_gene_id),
    entrez_gene_id := 3845L
  ]

  d[
    gene_symbol == "BRAF" &
      is.na(entrez_gene_id),
    entrez_gene_id := 673L
  ]

  d[
    entrez_gene_id == 3845L &
      is.na(gene_symbol),
    gene_symbol := "KRAS"
  ]

  d[
    entrez_gene_id == 673L &
      is.na(gene_symbol),
    gene_symbol := "BRAF"
  ]

  d[
    ,
    sample_id :=
      toupper(
        clean_text(
          get(sample_col)
        )
      )
  ]

  d[
    ,
    patient_id :=
      tcga_patient_id(
        sample_id
      )
  ]

  d[
    ,
    mutation_type :=
      clean_text(
        get(class_col)
      )
  ]

  if (!is.na(status_col)) {
    d[
      ,
      mutation_status_source :=
        clean_text(
          get(status_col)
        )
    ]
  } else {
    d[
      ,
      mutation_status_source :=
        NA_character_
    ]
  }

  d[
    gene_symbol %in% c(
      "KRAS",
      "BRAF"
    ) |
      entrez_gene_id %in% c(
        3845L,
        673L
      )
  ]
}

local_mut <- read_cbio_mutation_subset(
  mutation_file
)

if (nrow(local_mut) == 0L) {
  fail(
    "The verified cBioPortal mutation table contains zero KRAS/BRAF records. ",
    "No wild-type calls were assigned."
  )
}

# cBioPortal's MUT concept represents non-synonymous mutations. Reproduce that
# definition explicitly rather than counting synonymous/non-coding records.
nonsynonymous_classes <- c(
  "Missense_Mutation",
  "Nonsense_Mutation",
  "Nonstop_Mutation",
  "Frame_Shift_Del",
  "Frame_Shift_Ins",
  "In_Frame_Del",
  "In_Frame_Ins",
  "Splice_Site",
  "Splice_Region",
  "Translation_Start_Site",
  "Start_Codon_SNP",
  "Start_Codon_Del",
  "Start_Codon_Ins",
  "De_novo_Start_InFrame",
  "De_novo_Start_OutOfFrame"
)

mutation_type_audit <- local_mut[
  ,
  .(
    n_records = .N,
    n_patients = uniqueN(
      patient_id
    )
  ),
  by = .(
    gene_symbol,
    entrez_gene_id,
    mutation_type
  )
]

write_dt(
  mutation_type_audit,
  file.path(
    TABLE_DIR,
    "05c_cBioPortal_archive_mutation_type_audit.csv"
  )
)

local_mut_use <- local_mut[
  !is.na(patient_id) &
    patient_id %in% sequenced_patient_ids &
    entrez_gene_id %in% c(
      3845L,
      673L
    ) &
    mutation_type %in% nonsynonymous_classes
]

# Exclude only records explicitly labelled germline. Do not require a literal
# "Somatic" string because status naming can vary between archive versions.
local_mut_use <- local_mut_use[
  is.na(mutation_status_source) |
    !grepl(
      "germline",
      mutation_status_source,
      ignore.case = TRUE
    )
]

local_record_export <- local_mut_use[
  ,
  .(
    patient_id,
    sample_id,
    gene = fifelse(
      entrez_gene_id == 3845L,
      "KRAS",
      "BRAF"
    ),
    entrez_gene_id,
    mutation_type,
    mutation_status_source
  )
]

write_dt(
  local_record_export,
  file.path(
    TABLE_DIR,
    "05d_cBioPortal_archive_KRAS_BRAF_mutation_records.csv"
  )
)

mutated_kras <- unique(
  local_mut_use[
    entrez_gene_id == 3845L,
    patient_id
  ]
)

mutated_braf <- unique(
  local_mut_use[
    entrez_gene_id == 673L,
    patient_id
  ]
)

if (length(mutated_kras) == 0L) {
  fail(
    "The verified cBioPortal archive yielded no usable KRAS-mutated patients ",
    "after non-synonymous filtering. Inspect tables 05c/05d."
  )
}

if (length(mutated_braf) == 0L) {
  fail(
    "The verified cBioPortal archive yielded no usable BRAF-mutated patients ",
    "after non-synonymous filtering. Inspect tables 05c/05d."
  )
}

log_msg(
  "cBioPortal archive mutation calls: KRAS-mutated patients=",
  length(mutated_kras),
  "; BRAF-mutated patients=",
  length(mutated_braf)
)

mutation_status <- data.table(
  patient_id = tcga_meta$patient_id
)

mutation_status[
  ,
  mutation_profiled :=
    patient_id %in% sequenced_patient_ids
]

mutation_status[
  ,
  KRAS_status := fifelse(
    !mutation_profiled,
    NA_character_,
    fifelse(
      patient_id %in% mutated_kras,
      "Mutated",
      "WT"
    )
  )
]

mutation_status[
  ,
  BRAF_status := fifelse(
    !mutation_profiled,
    NA_character_,
    fifelse(
      patient_id %in% mutated_braf,
      "Mutated",
      "WT"
    )
  )
]

mutation_status[, KRAS_status := factor(
  KRAS_status,
  levels = c("WT", "Mutated")
)]

mutation_status[, BRAF_status := factor(
  BRAF_status,
  levels = c("WT", "Mutated")
)]

# Integrity gate: the local-archive parser must reproduce the predefined
# mutation accounting for the frozen TCGA cohort.
mutation_reproduction_check <- data.table(
  metric = c(
    "Frozen TCGA patients mutation-profiled",
    "KRAS WT",
    "KRAS Mutated",
    "BRAF WT",
    "BRAF Mutated"
  ),
  expected = c(
    393L,
    227L,
    166L,
    336L,
    57L
  ),
  observed = c(
    sum(
      mutation_status$mutation_profiled,
      na.rm = TRUE
    ),
    sum(
      mutation_status$KRAS_status == "WT",
      na.rm = TRUE
    ),
    sum(
      mutation_status$KRAS_status == "Mutated",
      na.rm = TRUE
    ),
    sum(
      mutation_status$BRAF_status == "WT",
      na.rm = TRUE
    ),
    sum(
      mutation_status$BRAF_status == "Mutated",
      na.rm = TRUE
    )
  )
)

mutation_reproduction_check[
  ,
  match := expected == observed
]

write_dt(
  mutation_reproduction_check,
  file.path(
    TABLE_DIR,
    "05e_local_archive_mutation_reproduction_check.csv"
  )
)

if (
  any(
    !mutation_reproduction_check$match
  )
) {
  fail(
    "Local cBioPortal archive mutation parsing did not reproduce the expected ",
    "KRAS/BRAF accounting. Inspect table 05e."
  )
}

log_msg(
  "Local archive mutation reproduction check: PASS ",
  "(profiled=393; KRAS WT/Mutated=227/166; BRAF WT/Mutated=336/57)"
)

mutation_accounting <- rbind(
  mutation_status[
    ,
    .(
      molecular_feature = "KRAS",
      category = as.character(KRAS_status),
      n = .N
    ),
    by = KRAS_status
  ][
    !is.na(KRAS_status),
    .(molecular_feature, category, n)
  ],
  mutation_status[
    ,
    .(
      molecular_feature = "BRAF",
      category = as.character(BRAF_status),
      n = .N
    ),
    by = BRAF_status
  ][
    !is.na(BRAF_status),
    .(molecular_feature, category, n)
  ],
  fill = TRUE
)

write_dt(
  mutation_accounting,
  file.path(TABLE_DIR, "05_KRAS_BRAF_mutation_status_accounting.csv")
)


# Mutation sanity audit within frozen TCGA patients. This distinguishes a true
# single-level factor from a mutation-parser/mapping problem before survival
# modelling.
mutation_sanity <- rbindlist(
  lapply(
    c("KRAS", "BRAF"),
    function(gene) {
      status_col <- paste0(gene, "_status")
      status_vec <- mutation_status[[status_col]]

      data.table(
        gene = gene,
        frozen_patients = nrow(mutation_status),
        profiled_frozen_patients =
          sum(mutation_status$mutation_profiled %in% TRUE),
        status_nonmissing = sum(!is.na(status_vec)),
        wild_type_n = sum(
          as.character(status_vec) == "WT",
          na.rm = TRUE
        ),
        mutated_n = sum(
          as.character(status_vec) == "Mutated",
          na.rm = TRUE
        ),
        observed_levels = paste(
          sort(unique(
            as.character(status_vec[!is.na(status_vec)])
          )),
          collapse = "|"
        )
      )
    }
  ),
  fill = TRUE
)

write_dt(
  mutation_sanity,
  file.path(TABLE_DIR, "05b_KRAS_BRAF_mutation_sanity_audit.csv")
)

for (gene_name in c("KRAS", "BRAF")) {
  zz <- mutation_sanity[get("gene") == gene_name]

  if (
    nrow(zz) != 1L ||
      zz$status_nonmissing < 20L ||
      zz$wild_type_n == 0L ||
      zz$mutated_n == 0L
  ) {
    warn_log(
      gene_name,
      " mutation status does not contain both WT and Mutated categories ",
      "among the frozen profiled TCGA patients. ",
      "This feature will not be used in multivariable Cox models until ",
      "the mutation mapping is verified."
    )
  }
}


# ==============================================================================
# 8. EXTRACT TMB / MSI / CMS ATTRIBUTES FROM CURATED CLINICAL FILES
# ==============================================================================

log_msg("")
log_msg("---- Detecting TMB / MSI / CMS clinical attributes ----")

combined_clinical_names <- unique(
  c(
    names(cbio_sample_selected),
    names(cbio_patient)
  )
)

candidate_attribute_table <- data.table(
  attribute_class = c(
    "TMB",
    "MSI categorical",
    "MANTIS",
    "MSIsensor",
    "CMS"
  ),
  detected_column = c(
    first_matching_column(
      as.data.table(
        setNames(
          replicate(
            length(combined_clinical_names),
            character(0),
            simplify = FALSE
          ),
          combined_clinical_names
        )
      ),
      exact = c(
        "TMB_NONSYNONYMOUS",
        "TMB",
        "TUMOR_MUTATION_BURDEN",
        "MUTATION_BURDEN"
      ),
      regex = "(^|_)TMB($|_)|MUTATION.*BURDEN"
    ),
    first_matching_column(
      as.data.table(
        setNames(
          replicate(
            length(combined_clinical_names),
            character(0),
            simplify = FALSE
          ),
          combined_clinical_names
        )
      ),
      exact = c(
        "MSI_STATUS",
        "MSI_TYPE",
        "MICROSATELLITE_STATUS"
      ),
      regex = "(^MSI.*(STATUS|TYPE)$)|MICROSATELLITE.*(STATUS|TYPE)"
    ),
    first_matching_column(
      as.data.table(
        setNames(
          replicate(
            length(combined_clinical_names),
            character(0),
            simplify = FALSE
          ),
          combined_clinical_names
        )
      ),
      exact = c(
        "MSI_SCORE_MANTIS",
        "MANTIS_SCORE",
        "MSI_MANTIS_SCORE"
      ),
      regex = "MANTIS"
    ),
    first_matching_column(
      as.data.table(
        setNames(
          replicate(
            length(combined_clinical_names),
            character(0),
            simplify = FALSE
          ),
          combined_clinical_names
        )
      ),
      exact = c(
        "MSI_SENSOR_SCORE",
        "MSISENSOR_SCORE"
      ),
      regex = "MSI.*SENSOR|MSISENSOR"
    ),
    first_matching_column(
      as.data.table(
        setNames(
          replicate(
            length(combined_clinical_names),
            character(0),
            simplify = FALSE
          ),
          combined_clinical_names
        )
      ),
      exact = c(
        "CMS",
        "CMS_SUBTYPE",
        "CONSENSUS_MOLECULAR_SUBTYPE"
      ),
      regex = "(^CMS$)|CMS.*SUBTYPE|CONSENSUS.*MOLECULAR.*SUBTYPE"
    )
  )
)

# Helper to fetch one clinical attribute to patient level. Sample-level data
# are preferred for molecular sample attributes; patient-level is fallback.
get_clinical_attribute <- function(colname) {
  if (is.na(colname)) {
    return(data.table(
      patient_id = tcga_meta$patient_id,
      value = NA_character_
    ))
  }

  if (
    nrow(cbio_sample_selected) > 0L &&
      colname %in% names(cbio_sample_selected)
  ) {
    z <- cbio_sample_selected[, .(
      patient_id = PATIENT_ID,
      value = as.character(get(colname))
    )]

    return(
      merge(
        data.table(patient_id = tcga_meta$patient_id),
        z,
        by = "patient_id",
        all.x = TRUE
      )
    )
  }

  if (colname %in% names(cbio_patient)) {
    z <- cbio_patient[, .(
      patient_id = PATIENT_ID,
      value = as.character(get(colname))
    )]

    z <- unique(z, by = "patient_id")

    return(
      merge(
        data.table(patient_id = tcga_meta$patient_id),
        z,
        by = "patient_id",
        all.x = TRUE
      )
    )
  }

  data.table(
    patient_id = tcga_meta$patient_id,
    value = NA_character_
  )
}

attr_tmb <- get_clinical_attribute(
  candidate_attribute_table[
    attribute_class == "TMB",
    detected_column
  ]
)

attr_msi_status <- get_clinical_attribute(
  candidate_attribute_table[
    attribute_class == "MSI categorical",
    detected_column
  ]
)

attr_mantis <- get_clinical_attribute(
  candidate_attribute_table[
    attribute_class == "MANTIS",
    detected_column
  ]
)

attr_msisensor <- get_clinical_attribute(
  candidate_attribute_table[
    attribute_class == "MSIsensor",
    detected_column
  ]
)

attr_cms_clin <- get_clinical_attribute(
  candidate_attribute_table[
    attribute_class == "CMS",
    detected_column
  ]
)

molecular <- data.table(
  patient_id = tcga_meta$patient_id
)

molecular <- merge(
  molecular,
  mutation_status[
    ,
    .(
      patient_id,
      mutation_profiled,
      KRAS_status,
      BRAF_status
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular <- merge(
  molecular,
  attr_tmb[
    ,
    .(
      patient_id,
      TMB_raw = value
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular <- merge(
  molecular,
  attr_msi_status[
    ,
    .(
      patient_id,
      MSI_status_raw = value
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular <- merge(
  molecular,
  attr_mantis[
    ,
    .(
      patient_id,
      MANTIS_raw = value
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular <- merge(
  molecular,
  attr_msisensor[
    ,
    .(
      patient_id,
      MSISENSOR_raw = value
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular <- merge(
  molecular,
  attr_cms_clin[
    ,
    .(
      patient_id,
      CMS_clinical_raw = value
    )
  ],
  by = "patient_id",
  all.x = TRUE
)

molecular[, TMB := safe_num(clean_text(TMB_raw))]
molecular[, MANTIS_score := safe_num(clean_text(MANTIS_raw))]
molecular[, MSISENSOR_score := safe_num(clean_text(MSISENSOR_raw))]

normalise_msi_status <- function(x) {
  z <- toupper(clean_text(x))
  z <- gsub("_", "-", z)
  z <- gsub("\\s+", "", z)

  out <- rep(NA_character_, length(z))

  out[z %in% c(
    "MSI-H", "MSIH", "HIGH", "MSI-HIGH"
  )] <- "MSI-H"

  out[z %in% c(
    "MSS", "STABLE", "MS-STABLE"
  )] <- "MSS"

  out[z %in% c(
    "MSI-L", "MSIL", "LOW", "MSI-LOW"
  )] <- "MSI-L"

  factor(
    out,
    levels = c("MSS", "MSI-L", "MSI-H")
  )
}

molecular[, MSI_status := normalise_msi_status(MSI_status_raw)]

normalise_cms <- function(x) {
  z <- toupper(clean_text(x))

  # Extract an explicit CMS1-CMS4 token only. Do not coerce other labels.
  out <- rep(NA_character_, length(z))

  for (k in 1:4) {
    hit <- grepl(
      paste0("(^|[^0-9])CMS\\s*", k, "([^0-9]|$)"),
      z,
      perl = TRUE
    )
    out[hit & !is.na(hit)] <- paste0("CMS", k)
  }

  factor(
    out,
    levels = paste0("CMS", 1:4)
  )
}

molecular[, CMS := normalise_cms(CMS_clinical_raw)]
molecular[, CMS_source := fifelse(
  !is.na(CMS),
  "cBioPortal curated clinical attribute",
  NA_character_
)]

write_dt(
  candidate_attribute_table,
  file.path(TABLE_DIR, "06_detected_cBioPortal_molecular_attributes.csv")
)


# ==============================================================================
# 9. CMS: PUBLISHED CRCSC TCGA CMS LABELS
# ==============================================================================

cms_source_log <- data.table(
  attempted = FALSE,
  success = FALSE,
  source = "CRCSC published CMS calls (Sage-Bionetworks)",
  local_file = CMS_LABEL_FILE,
  source_url = NA_character_,
  file_md5 = NA_character_,
  n_rows = NA_integer_,
  patient_id_column = NA_character_,
  cms_column = NA_character_,
  n_TCGA_rows = NA_integer_,
  n_TCGA_patients = NA_integer_,
  n_frozen_TCGA_with_CMS = sum(!is.na(molecular$CMS)),
  message = ifelse(
    sum(!is.na(molecular$CMS)) > 0L,
    "Curated cBioPortal CMS clinical attribute already available.",
    "No curated cBioPortal CMS attribute; obtaining published CRCSC CMS calls."
  )
)

# Prefer an explicit curated cBioPortal CMS field if one genuinely exists.
# Otherwise use the published CRCSC label table rather than reclassifying the
# frozen TCGA cohort with a package that is no longer installable from its
# historical GitHub URL.
if (sum(!is.na(molecular$CMS)) == 0L) {
  log_msg("")
  log_msg("---- CMS not in cBioPortal clinical file: acquiring published CRCSC calls ----")

  cms_source_log$attempted <- TRUE

  cms_download_ok <- file.exists(CMS_LABEL_FILE) &&
    file.info(CMS_LABEL_FILE)$size > 1000

  if (cms_download_ok) {
    cms_source_log$source_url <- paste(
      "CRCSC Synapse published CMS calls, entity syn4978511;",
      "local user-downloaded file"
    )
  }

  if (!cms_download_ok) {
    cms_source_log$message <- paste(
      "Published CRCSC TCGA CMS calls were not found locally.",
      "Synapse entity syn4978511 requires a registered Synapse user for download.",
      "No CMS-adjusted model will be fitted unless cms_labels_public_all.txt is",
      "placed in TCGA/04a_external_molecular_sources/ before running this script."
    )
  } else {
    cms_source_log$file_md5 <- tolower(
      unname(tools::md5sum(CMS_LABEL_FILE))
    )

    cms_raw <- tryCatch(
      fread(
        CMS_LABEL_FILE,
        sep = "\t",
        header = TRUE,
        fill = TRUE,
        data.table = TRUE,
        check.names = FALSE
      ),
      error = function(e) NULL
    )

    if (is.null(cms_raw) || nrow(cms_raw) == 0L || ncol(cms_raw) < 2L) {
      cms_source_log$message <- paste(
        "Published CMS file downloaded but could not be parsed as a tabular label table.",
        "CMS analysis remains unavailable."
      )
    } else {
      cms_source_log$n_rows <- nrow(cms_raw)

      # Detect the column containing TCGA sample/patient identifiers by the
      # largest number of values beginning with a TCGA barcode.
      tcga_counts <- vapply(
        names(cms_raw),
        function(nm) {
          z <- toupper(clean_text(cms_raw[[nm]]))
          sum(
            !is.na(z) &
              grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", z)
          )
        },
        integer(1)
      )

      id_col <- names(tcga_counts)[which.max(tcga_counts)]

      # Detect the CMS label column by the largest number of explicit CMS1-4
      # values. This avoids depending on a historical column name.
      cms_counts <- vapply(
        names(cms_raw),
        function(nm) {
          z <- toupper(clean_text(cms_raw[[nm]]))
          z <- gsub("\\s+", "", z)
          sum(z %in% paste0("CMS", 1:4), na.rm = TRUE)
        },
        integer(1)
      )

      cms_col <- names(cms_counts)[which.max(cms_counts)]

      cms_source_log$patient_id_column <- id_col
      cms_source_log$cms_column <- cms_col

      if (
        max(tcga_counts, na.rm = TRUE) < 20L ||
          max(cms_counts, na.rm = TRUE) < 20L
      ) {
        cms_source_log$message <- paste(
          "Published CMS table was parsed, but TCGA-ID or CMS-label columns",
          "could not be identified with adequate support."
        )
      } else {
        cms_labels <- data.table(
          patient_id = tcga_patient_id(cms_raw[[id_col]]),
          cms_raw = cms_raw[[cms_col]]
        )

        cms_labels[, CMS := normalise_cms(cms_raw)]
        cms_labels <- cms_labels[
          !is.na(patient_id) &
            !is.na(CMS)
        ]

        cms_source_log$n_TCGA_rows <- nrow(cms_labels)

        # Resolve patient duplicates conservatively: retain a CMS call only
        # when all available labelled rows for that patient agree.
        cms_patient <- cms_labels[
          ,
          .(
            n_distinct_CMS = uniqueN(as.character(CMS)),
            CMS_value = if (
              uniqueN(as.character(CMS)) == 1L
            ) {
              as.character(CMS[1])
            } else {
              NA_character_
            }
          ),
          by = patient_id
        ]

        cms_source_log$n_TCGA_patients <- nrow(cms_patient)

        cms_patient[, CMS_published := factor(
          CMS_value,
          levels = paste0("CMS", 1:4)
        )]

        molecular <- merge(
          molecular,
          cms_patient[
            ,
            .(
              patient_id,
              CMS_published
            )
          ],
          by = "patient_id",
          all.x = TRUE
        )

        molecular[
          is.na(CMS) & !is.na(CMS_published),
          CMS := CMS_published
        ]

        molecular[
          is.na(CMS_source) & !is.na(CMS_published),
          CMS_source := "CRCSC published CMS call"
        ]

        molecular[, CMS_published := NULL]

        cms_source_log$n_frozen_TCGA_with_CMS <-
          sum(!is.na(molecular$CMS))

        cms_source_log$success <-
          cms_source_log$n_frozen_TCGA_with_CMS >= 20L

        cms_source_log$message <- ifelse(
          cms_source_log$success,
          paste0(
            "Published CRCSC CMS calls matched ",
            cms_source_log$n_frozen_TCGA_with_CMS,
            " frozen TCGA-COAD patients."
          ),
          "Too few published CMS calls matched the frozen TCGA-COAD cohort."
        )
      }
    }
  }
}

write_dt(
  cms_source_log,
  file.path(TABLE_DIR, "07_CMS_source_accounting.csv")
)


# ==============================================================================
# 10. MOLECULAR VARIABLE AVAILABILITY
# ==============================================================================

# Choose one PRIMARY MSI representation without inventing a cutpoint.
if (sum(!is.na(molecular$MSI_status)) >= 2L &&
    nlevels(droplevels(molecular$MSI_status)) >= 2L) {
  PRIMARY_MSI_VAR <- "MSI_status"
  PRIMARY_MSI_LABEL <- "MSI_status"
  PRIMARY_MSI_TYPE <- "categorical"
} else if (sum(is.finite(molecular$MANTIS_score)) >= 20L) {
  PRIMARY_MSI_VAR <- "MANTIS_score"
  PRIMARY_MSI_LABEL <- "MANTIS_score"
  PRIMARY_MSI_TYPE <- "continuous"
} else if (sum(is.finite(molecular$MSISENSOR_score)) >= 20L) {
  PRIMARY_MSI_VAR <- "MSISENSOR_score"
  PRIMARY_MSI_LABEL <- "MSIsensor_score"
  PRIMARY_MSI_TYPE <- "continuous"
} else {
  PRIMARY_MSI_VAR <- NA_character_
  PRIMARY_MSI_LABEL <- "MSI unavailable"
  PRIMARY_MSI_TYPE <- NA_character_
}

molecular_availability <- data.table(
  molecular_feature = c(
    "KRAS_status",
    "BRAF_status",
    "TMB",
    "MSI_status",
    "MANTIS_score",
    "MSIsensor_score",
    "CMS"
  ),
  n_nonmissing = c(
    sum(!is.na(molecular$KRAS_status)),
    sum(!is.na(molecular$BRAF_status)),
    sum(is.finite(molecular$TMB)),
    sum(!is.na(molecular$MSI_status)),
    sum(is.finite(molecular$MANTIS_score)),
    sum(is.finite(molecular$MSISENSOR_score)),
    sum(!is.na(molecular$CMS))
  ),
  n_frozen_patients = nrow(molecular)
)

molecular_availability[
  ,
  completeness_fraction :=
    n_nonmissing / n_frozen_patients
]

molecular_availability[
  ,
  primary_msi_representation :=
    molecular_feature == PRIMARY_MSI_VAR
]

write_dt(
  molecular_availability,
  file.path(TABLE_DIR, "08_TCGA_molecular_variable_availability.csv")
)


# ==============================================================================
# 11. BUILD TCGA OS ANALYSIS FRAME
# ==============================================================================

il17rb_map <- tcga_il17_map[
  canonical_gene == "IL17RB"
]

if (nrow(il17rb_map) != 1L) {
  fail(
    "Expected one TCGA IL17RB mapping; found ",
    nrow(il17rb_map),
    "."
  )
}

il17rb_id <- il17rb_map$gene_id_versioned[1]

if (!il17rb_id %in% rownames(tcga_expr)) {
  fail("Frozen TCGA IL17RB row is missing from expression matrix.")
}

if (!identical(colnames(tcga_expr), tcga_meta$patient_id)) {
  idx <- match(
    colnames(tcga_expr),
    tcga_meta$patient_id
  )

  if (anyNA(idx)) {
    fail("Could not align frozen TCGA metadata to expression columns.")
  }

  tcga_meta <- tcga_meta[idx]
}

il17rb <- as.numeric(tcga_expr[il17rb_id, ])

endpoint_idx <- which(
  tcga_meta$os_eligible %in% TRUE &
    is.finite(safe_num(tcga_meta$os_time_days)) &
    safe_num(tcga_meta$os_time_days) >= 0 &
    tcga_meta$os_event %in% c(0L, 1L)
)

il_mean <- mean(il17rb[endpoint_idx], na.rm = TRUE)
il_sd <- sd(il17rb[endpoint_idx], na.rm = TRUE)

if (!is.finite(il_sd) || il_sd <= 0) {
  fail("TCGA IL17RB SD is zero/undefined.")
}

base <- data.table(
  patient_id = tcga_meta$patient_id,
  time = safe_num(tcga_meta$os_time_days),
  event = as.integer(tcga_meta$os_event),
  os_eligible = tcga_meta$os_eligible %in% TRUE,
  age_years = safe_num(tcga_meta$age_years),
  sex = make_sex_factor(tcga_meta$sex),
  stage_group = make_stage_factor(tcga_meta$stage_group),
  il17rb = il17rb,
  il17rb_z = (il17rb - il_mean) / il_sd
)

analysis_dt <- merge(
  base,
  molecular,
  by = "patient_id",
  all.x = TRUE
)

analysis_dt[
  ,
  core_complete := (
    os_eligible &
      is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_group) &
      is.finite(il17rb_z)
  )
]

core_dt <- analysis_dt[core_complete == TRUE]
core_dt[, age10 := (age_years - mean(age_years)) / 10]

log_msg("")
log_msg(
  "Frozen TCGA OS endpoint eligible: ",
  sum(analysis_dt$os_eligible, na.rm = TRUE)
)
log_msg(
  "Core clinical complete-case N: ",
  nrow(core_dt),
  "; events=",
  sum(core_dt$event == 1L)
)


# ==============================================================================
# 12. IL17RB EXPRESSION ASSOCIATIONS WITH MOLECULAR VARIABLES
# ==============================================================================

log_msg("")
log_msg("---- IL17RB expression vs TCGA molecular variables ----")

expr_test_rows <- list()

run_categorical_expression_test <- function(
  d,
  var,
  label
) {
  x <- d[
    !is.na(get(var)) &
      is.finite(il17rb),
    .(
      il17rb,
      group = droplevels(get(var))
    )
  ]

  if (nrow(x) < 10L || nlevels(x$group) < 2L) {
    return(NULL)
  }

  if (nlevels(x$group) == 2L) {
    wt <- suppressWarnings(
      wilcox.test(
        il17rb ~ group,
        data = x,
        exact = FALSE
      )
    )

    data.table(
      molecular_feature = label,
      variable_type = "categorical",
      n = nrow(x),
      n_levels = nlevels(x$group),
      test = "Wilcoxon rank-sum",
      statistic = unname(wt$statistic),
      p = wt$p.value
    )
  } else {
    kw <- kruskal.test(
      il17rb ~ group,
      data = x
    )

    data.table(
      molecular_feature = label,
      variable_type = "categorical",
      n = nrow(x),
      n_levels = nlevels(x$group),
      test = "Kruskal-Wallis",
      statistic = unname(kw$statistic),
      p = kw$p.value
    )
  }
}

run_continuous_expression_test <- function(
  d,
  var,
  label,
  transform = identity
) {
  y <- transform(d[[var]])

  good <- is.finite(d$il17rb) &
    is.finite(y)

  if (sum(good) < 20L) return(NULL)

  ct <- suppressWarnings(
    cor.test(
      d$il17rb[good],
      y[good],
      method = "spearman",
      exact = FALSE
    )
  )

  data.table(
    molecular_feature = label,
    variable_type = "continuous",
    n = sum(good),
    n_levels = NA_integer_,
    test = "Spearman correlation",
    statistic = unname(ct$estimate),
    p = ct$p.value
  )
}

for (z in list(
  c("KRAS_status", "KRAS"),
  c("BRAF_status", "BRAF"),
  c("MSI_status", "MSI status"),
  c("CMS", "CMS")
)) {
  ans <- run_categorical_expression_test(
    core_dt,
    z[1],
    z[2]
  )
  if (!is.null(ans)) {
    expr_test_rows[[length(expr_test_rows) + 1L]] <- ans
  }
}

if (sum(is.finite(core_dt$TMB)) >= 20L) {
  ans <- run_continuous_expression_test(
    core_dt,
    "TMB",
    "TMB",
    transform = function(x) log1p(x)
  )
  if (!is.null(ans)) {
    expr_test_rows[[length(expr_test_rows) + 1L]] <- ans
  }
}

if (sum(is.finite(core_dt$MANTIS_score)) >= 20L) {
  ans <- run_continuous_expression_test(
    core_dt,
    "MANTIS_score",
    "MANTIS score"
  )
  if (!is.null(ans)) {
    expr_test_rows[[length(expr_test_rows) + 1L]] <- ans
  }
}

if (sum(is.finite(core_dt$MSISENSOR_score)) >= 20L) {
  ans <- run_continuous_expression_test(
    core_dt,
    "MSISENSOR_score",
    "MSIsensor score"
  )
  if (!is.null(ans)) {
    expr_test_rows[[length(expr_test_rows) + 1L]] <- ans
  }
}

expression_tests <- if (length(expr_test_rows) > 0L) {
  rbindlist(expr_test_rows, fill = TRUE)
} else {
  data.table()
}

if (nrow(expression_tests) > 0L) {
  expression_tests[, bh_q := p.adjust(p, method = "BH")]
  expression_tests[, bh_family_size := .N]
}

write_dt(
  expression_tests,
  file.path(TABLE_DIR, "09_IL17RB_TCGA_molecular_expression_associations.csv")
)


# ==============================================================================
# 13. DEFINE MOLECULAR FEATURES FOR SURVIVAL-CONFOUNDING MODELS
# ==============================================================================

feature_specs <- list()

if (
  sum(!is.na(core_dt$KRAS_status)) >= 20L &&
    nlevels(droplevels(core_dt$KRAS_status[!is.na(core_dt$KRAS_status)])) >= 2L
) {
  feature_specs[["KRAS"]] <- list(
    var = "KRAS_status",
    type = "categorical",
    label = "KRAS mutation"
  )
}

if (
  sum(!is.na(core_dt$BRAF_status)) >= 20L &&
    nlevels(droplevels(core_dt$BRAF_status[!is.na(core_dt$BRAF_status)])) >= 2L
) {
  feature_specs[["BRAF"]] <- list(
    var = "BRAF_status",
    type = "categorical",
    label = "BRAF mutation"
  )
}

if (sum(is.finite(core_dt$TMB)) >= 20L) {
  feature_specs[["TMB"]] <- list(
    var = "TMB",
    type = "continuous_log1p",
    label = "TMB (log1p)"
  )
}

if (!is.na(PRIMARY_MSI_VAR)) {
  feature_specs[["MSI"]] <- list(
    var = PRIMARY_MSI_VAR,
    type = PRIMARY_MSI_TYPE,
    label = PRIMARY_MSI_LABEL
  )
}

if (sum(!is.na(core_dt$CMS)) >= 20L) {
  feature_specs[["CMS"]] <- list(
    var = "CMS",
    type = "categorical",
    label = "CMS"
  )
}

if (length(feature_specs) == 0L) {
  fail(
    "No molecular features had sufficient overlap with the frozen TCGA ",
    "clinical complete-case cohort."
  )
}


# ==============================================================================
# 14. ONE-AT-A-TIME TCGA MOLECULAR-CONFOUNDING MODELS
# ==============================================================================

log_msg("")
log_msg("---- One-at-a-time TCGA molecular-confounding Cox models ----")

prepare_feature_data <- function(spec) {
  d <- copy(core_dt)

  if (spec$type == "categorical") {
    d <- d[!is.na(get(spec$var))]
    d[, molecular_factor := droplevels(get(spec$var))]

    if (nlevels(d$molecular_factor) < 2L) {
      return(NULL)
    }
  } else if (spec$type == "continuous_log1p") {
    d <- d[is.finite(get(spec$var)) & get(spec$var) >= 0]
    d[, molecular_cont := log1p(get(spec$var))]
  } else {
    d <- d[is.finite(get(spec$var))]
    d[, molecular_cont := get(spec$var)]
  }

  if (nrow(d) == 0L) return(NULL)

  # Age centring is recalculated within the exact same-sample feature cohort.
  d[, age10 := (age_years - mean(age_years)) / 10]

  # Build the IL17RB spline basis within the exact same-sample feature cohort.
  basis <- splines::ns(
    d$il17rb_z,
    df = SPLINE_DF
  )

  basis <- as.matrix(basis)
  colnames(basis) <- paste0(
    "il17rb_ns",
    seq_len(ncol(basis))
  )

  d <- cbind(
    d,
    as.data.table(basis)
  )

  attr(d, "spline_basis") <- basis
  d
}

fit_feature <- function(
  feature_name,
  spec
) {
  d <- prepare_feature_data(spec)

  if (is.null(d) || nrow(d) == 0L) {
    return(list(
      result = data.table(
        molecular_feature = feature_name,
        feature_label = spec$label,
        status = "NOT_ESTIMABLE",
        reason = "No usable complete cases"
      ),
      ph = data.table()
    ))
  }

  if (spec$type == "categorical") {
    event_by_group <- d[, .(
      n = .N,
      events = sum(event == 1L)
    ), by = molecular_factor]

    if (any(event_by_group$events == 0L)) {
      return(list(
        result = data.table(
          molecular_feature = feature_name,
          feature_label = spec$label,
          status = "NOT_ESTIMABLE",
          reason = "At least one molecular category has zero OS events",
          n = nrow(d),
          events = sum(d$event == 1L)
        ),
        ph = data.table()
      ))
    }

    molecular_term <- "molecular_factor"
  } else {
    molecular_term <- "molecular_cont"
  }

  clinical_formula <- Surv(time, event) ~
    age10 + sex + stage_group

  linear_formula <- Surv(time, event) ~
    age10 + sex + stage_group + il17rb_z

  spline_formula <- Surv(time, event) ~
    age10 + sex + stage_group +
    il17rb_ns1 + il17rb_ns2 + il17rb_ns3

  molecular_only_formula <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_term
    )
  )

  molecular_linear_formula <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_term,
      " + il17rb_z"
    )
  )

  molecular_spline_formula <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_term,
      " + il17rb_ns1 + il17rb_ns2 + il17rb_ns3"
    )
  )

  fit_clin <- coxph(
    clinical_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  fit_lin <- coxph(
    linear_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  fit_spl <- coxph(
    spline_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  fit_mol <- coxph(
    molecular_only_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  fit_mol_lin <- coxph(
    molecular_linear_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  fit_mol_spl <- coxph(
    molecular_spline_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  ss_lin <- summary(fit_lin)
  ss_mol_lin <- summary(fit_mol_lin)

  i_lin <- which(
    rownames(ss_lin$coefficients) == "il17rb_z"
  )
  i_mol_lin <- which(
    rownames(ss_mol_lin$coefficients) == "il17rb_z"
  )

  if (length(i_lin) != 1L || length(i_mol_lin) != 1L) {
    fail("Could not identify linear IL17RB term for ", feature_name)
  }

  lrt_spline_base <- lrt_from_models(
    fit_clin,
    fit_spl
  )

  lrt_nonlin_base <- lrt_from_models(
    fit_lin,
    fit_spl
  )

  lrt_spline_adjusted <- lrt_from_models(
    fit_mol,
    fit_mol_spl
  )

  lrt_nonlin_adjusted <- lrt_from_models(
    fit_mol_lin,
    fit_mol_spl
  )

  beta0 <- ss_lin$coefficients[i_lin, "coef"]
  beta1 <- ss_mol_lin$coefficients[i_mol_lin, "coef"]

  linear_attenuation <- if (abs(beta0) > 1e-12) {
    100 * (abs(beta0) - abs(beta1)) / abs(beta0)
  } else {
    NA_real_
  }

  stab <- check_fit_stability(fit_mol_spl)
  c_mol <- model_cindex(fit_mol)
  c_spl <- model_cindex(fit_mol_spl)

  result <- data.table(
    molecular_feature = feature_name,
    feature_label = spec$label,
    feature_type = spec$type,
    status = "ESTIMATED",
    reason = "",
    n = nrow(d),
    events = sum(d$event == 1L),
    adjusted_spline_model_df = model_df(fit_mol_spl),
    events_per_adjusted_spline_df =
      sum(d$event == 1L) / model_df(fit_mol_spl),
    low_epv_lt10 =
      (
        sum(d$event == 1L) /
          model_df(fit_mol_spl)
      ) < MIN_EP_PER_DF,
    same_sample_linear_il17rb_hr =
      ss_lin$conf.int[i_lin, "exp(coef)"],
    same_sample_linear_il17rb_p =
      ss_lin$coefficients[i_lin, "Pr(>|z|)"],
    molecular_adjusted_linear_il17rb_hr =
      ss_mol_lin$conf.int[i_mol_lin, "exp(coef)"],
    linear_ci_low =
      ss_mol_lin$conf.int[i_mol_lin, "lower .95"],
    linear_ci_high =
      ss_mol_lin$conf.int[i_mol_lin, "upper .95"],
    molecular_adjusted_linear_il17rb_p =
      ss_mol_lin$coefficients[i_mol_lin, "Pr(>|z|)"],
    linear_abs_logHR_attenuation_pct =
      linear_attenuation,
    same_sample_spline_global_p =
      lrt_spline_base$p,
    same_sample_nonlinearity_p =
      lrt_nonlin_base$p,
    molecular_adjusted_spline_global_il17rb_p =
      lrt_spline_adjusted$p,
    molecular_adjusted_nonlinearity_p =
      lrt_nonlin_adjusted$p,
    molecular_only_AIC = AIC(fit_mol),
    molecular_plus_spline_AIC = AIC(fit_mol_spl),
    molecular_only_cindex = c_mol["cindex"],
    molecular_plus_spline_cindex = c_spl["cindex"],
    delta_cindex_spline_given_molecular =
      c_spl["cindex"] - c_mol["cindex"],
    all_coefficients_finite =
      stab$all_coefficients_finite,
    all_standard_errors_finite =
      stab$all_standard_errors_finite,
    suspicious_large_beta =
      stab$suspicious_large_beta,
    suspicious_large_se =
      stab$suspicious_large_se,
    numerically_stable = (
      stab$all_coefficients_finite &
        stab$all_standard_errors_finite &
        !stab$suspicious_large_beta &
        !stab$suspicious_large_se
    )
  )

  list(
    result = result,
    ph = extract_ph(
      fit_mol_spl,
      feature_name,
      "Clinical + molecular + spline IL17RB"
    )
  )
}

feature_fit_list <- list()
ph_list <- list()

for (nm in names(feature_specs)) {
  log_msg("Fitting molecular adjustment: ", nm)

  obj <- fit_feature(
    nm,
    feature_specs[[nm]]
  )

  feature_fit_list[[length(feature_fit_list) + 1L]] <- obj$result

  if (nrow(obj$ph) > 0L) {
    ph_list[[length(ph_list) + 1L]] <- obj$ph
  }
}

feature_results <- rbindlist(
  feature_fit_list,
  fill = TRUE,
  use.names = TRUE
)

feature_ph <- if (length(ph_list) > 0L) {
  rbindlist(ph_list, fill = TRUE)
} else {
  data.table()
}

write_dt(
  feature_results,
  file.path(TABLE_DIR, "10_TCGA_one_at_a_time_molecular_confounding_models.csv")
)

write_dt(
  feature_ph,
  file.path(TABLE_DIR, "11_TCGA_molecular_adjusted_spline_PH_diagnostics.csv")
)


# ==============================================================================
# 15. JOINT KEY-GENOMIC MODEL: KRAS + BRAF + PRIMARY MSI + TMB
# ==============================================================================

log_msg("")
log_msg("---- Joint TCGA key-genomic confounding model ----")

joint_vars <- character()

if ("KRAS" %in% names(feature_specs)) {
  joint_vars <- c(joint_vars, "KRAS_status")
}

if ("BRAF" %in% names(feature_specs)) {
  joint_vars <- c(joint_vars, "BRAF_status")
}

if ("TMB" %in% names(feature_specs)) {
  joint_vars <- c(joint_vars, "TMB")
}

if ("MSI" %in% names(feature_specs)) {
  joint_vars <- c(joint_vars, PRIMARY_MSI_VAR)
}

joint_vars <- unique(joint_vars)

fit_joint_model <- function(include_cms = FALSE) {
  d <- copy(core_dt)

  used <- joint_vars

  # A model labelled "+ CMS" must actually contain CMS.
  if (include_cms) {
    if (!"CMS" %in% names(feature_specs)) {
      return(list(
        result = data.table(
          model = "Joint genomic + CMS",
          status = "NOT_ESTIMABLE",
          reason = "CMS unavailable or insufficiently complete"
        ),
        fit = NULL,
        data = NULL,
        basis = NULL,
        ph = data.table(),
        factor_audit = data.table()
      ))
    }

    used <- c(used, "CMS")
  }

  if (length(used) == 0L) {
    return(list(
      result = data.table(
        model = ifelse(
          include_cms,
          "Joint genomic + CMS",
          "Joint key genomic"
        ),
        status = "NOT_ESTIMABLE",
        reason = "No joint molecular variables available"
      ),
      fit = NULL,
      data = NULL,
      basis = NULL,
      ph = data.table(),
      factor_audit = data.table()
    ))
  }

  for (v in used) {
    if (v %in% c("TMB", "MANTIS_score", "MSISENSOR_score")) {
      d <- d[is.finite(get(v))]
    } else {
      d <- d[!is.na(get(v))]
    }
  }

  if (nrow(d) == 0L) {
    return(list(
      result = data.table(
        model = ifelse(
          include_cms,
          "Joint genomic + CMS",
          "Joint key genomic"
        ),
        status = "NOT_ESTIMABLE",
        reason = "No complete cases"
      ),
      fit = NULL,
      data = NULL,
      basis = NULL,
      ph = data.table(),
      factor_audit = data.table()
    ))
  }

  if ("TMB" %in% used) {
    d <- d[TMB >= 0]
    d[, TMB_log1p := log1p(TMB)]
  }

  # Drop unused factor levels after the exact joint complete-case restriction.
  for (v in intersect(
    c(
      "sex",
      "stage_group",
      "KRAS_status",
      "BRAF_status",
      "MSI_status",
      "CMS"
    ),
    names(d)
  )) {
    d[, (v) := droplevels(get(v))]
  }

  model_label <- ifelse(
    include_cms,
    "Joint genomic + CMS",
    "Joint key genomic"
  )

  # Audit every categorical term after the exact joint complete-case
  # restriction. A Cox model cannot estimate a factor with only one observed
  # level. Record this explicitly instead of letting contrasts<- terminate the
  # script.
  audit_vars <- intersect(
    c(
      "sex",
      "stage_group",
      "KRAS_status",
      "BRAF_status",
      "MSI_status",
      "CMS"
    ),
    c("sex", "stage_group", used)
  )

  factor_audit <- rbindlist(
    lapply(
      audit_vars,
      function(v) {
        x <- droplevels(d[[v]])

        levs <- if (is.factor(x)) {
          levels(x)
        } else {
          sort(unique(as.character(x[!is.na(x)])))
        }

        event_tab <- d[
          !is.na(get(v)),
          .(
            n = .N,
            events = sum(event == 1L)
          ),
          by = c(v)
        ]

        data.table(
          model = model_label,
          factor = v,
          n_observed_levels = length(levs),
          observed_levels = paste(levs, collapse = "|"),
          min_n_per_level = if (nrow(event_tab) > 0L) {
            min(event_tab$n)
          } else {
            NA_integer_
          },
          min_events_per_level = if (nrow(event_tab) > 0L) {
            min(event_tab$events)
          } else {
            NA_integer_
          },
          any_zero_event_level = if (nrow(event_tab) > 0L) {
            any(event_tab$events == 0L)
          } else {
            NA
          }
        )
      }
    ),
    fill = TRUE
  )

  single_level <- factor_audit[
    n_observed_levels < 2L,
    factor
  ]

  if (length(single_level) > 0L) {
    return(list(
      result = data.table(
        model = model_label,
        status = "NOT_ESTIMABLE",
        reason = paste0(
          "Single observed level after joint complete-case restriction: ",
          paste(single_level, collapse = ", ")
        ),
        n = nrow(d),
        events = sum(d$event == 1L)
      ),
      fit = NULL,
      data = d,
      basis = NULL,
      ph = data.table(),
      factor_audit = factor_audit
    ))
  }

  # Reject zero-event categorical levels rather than forcing separation.
  cat_vars <- used[
    used %in% c(
      "KRAS_status",
      "BRAF_status",
      "MSI_status",
      "CMS"
    )
  ]

  for (v in cat_vars) {
    ev <- d[, .(
      events = sum(event == 1L)
    ), by = c(v)]

    if (any(ev$events == 0L)) {
      return(list(
        result = data.table(
          model = ifelse(
            include_cms,
            "Joint genomic + CMS",
            "Joint key genomic"
          ),
          status = "NOT_ESTIMABLE",
          reason = paste0(
            "Zero OS events in at least one level of ",
            v
          ),
          n = nrow(d),
          events = sum(d$event == 1L)
        ),
        fit = NULL,
        data = d,
        basis = NULL,
        ph = data.table(),
        factor_audit = factor_audit
      ))
    }
  }

  d[, age10 := (age_years - mean(age_years)) / 10]

  basis <- splines::ns(
    d$il17rb_z,
    df = SPLINE_DF
  )

  basis_mat <- as.matrix(basis)
  colnames(basis_mat) <- paste0(
    "il17rb_ns",
    seq_len(ncol(basis_mat))
  )

  d <- cbind(
    d,
    as.data.table(basis_mat)
  )

  molecular_terms <- character()

  if ("KRAS_status" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "KRAS_status"
    )
  }

  if ("BRAF_status" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "BRAF_status"
    )
  }

  if ("TMB" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "TMB_log1p"
    )
  }

  if ("MSI_status" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "MSI_status"
    )
  } else if ("MANTIS_score" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "MANTIS_score"
    )
  } else if ("MSISENSOR_score" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "MSISENSOR_score"
    )
  }

  if ("CMS" %in% used) {
    molecular_terms <- c(
      molecular_terms,
      "CMS"
    )
  }

  molecular_rhs <- paste(
    molecular_terms,
    collapse = " + "
  )

  f_mol <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_rhs
    )
  )

  f_mol_lin <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_rhs,
      " + il17rb_z"
    )
  )

  f_mol_spl <- as.formula(
    paste0(
      "Surv(time,event) ~ age10 + sex + stage_group + ",
      molecular_rhs,
      " + il17rb_ns1 + il17rb_ns2 + il17rb_ns3"
    )
  )

  m0 <- coxph(
    f_mol,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  m1 <- coxph(
    f_mol_lin,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  m2 <- coxph(
    f_mol_spl,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control = coxph.control(iter.max = 50)
  )

  lrt_global <- lrt_from_models(m0, m2)
  lrt_nonlin <- lrt_from_models(m1, m2)

  ss1 <- summary(m1)
  i1 <- which(rownames(ss1$coefficients) == "il17rb_z")

  stab <- check_fit_stability(m2)
  epdf <- sum(d$event == 1L) / model_df(m2)

  status <- if (
    epdf >= MIN_EP_PER_DF &&
      stab$all_coefficients_finite &&
      stab$all_standard_errors_finite &&
      !stab$suspicious_large_beta &&
      !stab$suspicious_large_se
  ) {
    "ESTIMATED_STABLE"
  } else {
    "ESTIMATED_CAUTION"
  }

  c0 <- model_cindex(m0)
  c2 <- model_cindex(m2)

  result <- data.table(
    model = ifelse(
      include_cms,
      "Joint genomic + CMS",
      "Joint key genomic"
    ),
    included_molecular_terms = paste(
      molecular_terms,
      collapse = " + "
    ),
    primary_MSI_representation = PRIMARY_MSI_LABEL,
    status = status,
    reason = ifelse(
      epdf < MIN_EP_PER_DF,
      paste0(
        "Events/model-df < ",
        MIN_EP_PER_DF,
        "; interpret cautiously"
      ),
      ""
    ),
    n = nrow(d),
    events = sum(d$event == 1L),
    model_df = model_df(m2),
    events_per_model_df = epdf,
    low_epv_lt10 = epdf < MIN_EP_PER_DF,
    molecular_adjusted_linear_IL17RB_HR =
      ss1$conf.int[i1, "exp(coef)"],
    linear_ci_low =
      ss1$conf.int[i1, "lower .95"],
    linear_ci_high =
      ss1$conf.int[i1, "upper .95"],
    molecular_adjusted_linear_IL17RB_p =
      ss1$coefficients[i1, "Pr(>|z|)"],
    molecular_adjusted_spline_global_IL17RB_p =
      lrt_global$p,
    molecular_adjusted_nonlinearity_p =
      lrt_nonlin$p,
    molecular_only_AIC = AIC(m0),
    molecular_plus_spline_AIC = AIC(m2),
    molecular_only_cindex = c0["cindex"],
    molecular_plus_spline_cindex = c2["cindex"],
    delta_cindex_spline_given_molecular =
      c2["cindex"] - c0["cindex"],
    all_coefficients_finite =
      stab$all_coefficients_finite,
    all_standard_errors_finite =
      stab$all_standard_errors_finite,
    suspicious_large_beta =
      stab$suspicious_large_beta,
    suspicious_large_se =
      stab$suspicious_large_se
  )

  list(
    result = result,
    fit = m2,
    data = d,
    basis = basis,
    ph = extract_ph(
      m2,
      ifelse(
        include_cms,
        "Joint_genomic_plus_CMS",
        "Joint_key_genomic"
      ),
      "Clinical + joint molecular + spline IL17RB"
    ),
    factor_audit = factor_audit
  )
}

joint_key <- fit_joint_model(
  include_cms = FALSE
)

joint_cms <- fit_joint_model(
  include_cms = TRUE
)

joint_results <- rbindlist(
  list(
    joint_key$result,
    joint_cms$result
  ),
  fill = TRUE,
  use.names = TRUE
)

joint_factor_audit <- rbindlist(
  Filter(
    function(x) !is.null(x) && nrow(x) > 0L,
    list(
      joint_key$factor_audit,
      joint_cms$factor_audit
    )
  ),
  fill = TRUE
)

write_dt(
  joint_factor_audit,
  file.path(TABLE_DIR, "12a_TCGA_joint_factor_level_audit.csv")
)

write_dt(
  joint_results,
  file.path(TABLE_DIR, "12_TCGA_joint_molecular_confounding_models.csv")
)

joint_ph <- rbindlist(
  Filter(
    function(x) !is.null(x) && nrow(x) > 0L,
    list(
      joint_key$ph,
      joint_cms$ph
    )
  ),
  fill = TRUE
)

write_dt(
  joint_ph,
  file.path(TABLE_DIR, "13_TCGA_joint_molecular_PH_diagnostics.csv")
)


# ==============================================================================
# 16. JOINT-MODEL TCGA SPLINE CURVE / PERCENTILE HRS
# ==============================================================================

make_joint_spline_curve <- function(
  obj,
  label
) {
  if (is.null(obj$fit) || is.null(obj$data) || is.null(obj$basis)) {
    return(NULL)
  }

  fit <- obj$fit
  d <- obj$data
  basis <- obj$basis

  spline_coef_names <- grep(
    "^il17rb_ns",
    names(coef(fit)),
    value = TRUE
  )

  if (length(spline_coef_names) != SPLINE_DF) {
    return(NULL)
  }

  beta <- coef(fit)[spline_coef_names]
  V <- vcov(fit)[
    spline_coef_names,
    spline_coef_names,
    drop = FALSE
  ]

  ref_z <- median(d$il17rb_z)

  grid_z <- seq(
    quantile(d$il17rb_z, 0.01),
    quantile(d$il17rb_z, 0.99),
    length.out = 300
  )

  Bgrid <- predict(
    basis,
    newx = grid_z
  )

  Bref <- as.numeric(
    predict(
      basis,
      newx = ref_z
    )
  )

  X <- sweep(
    as.matrix(Bgrid),
    2,
    Bref,
    "-"
  )

  loghr <- as.numeric(X %*% beta)

  se <- sqrt(
    rowSums(
      (X %*% V) * X
    )
  )

  curve <- data.table(
    model = label,
    il17rb_z = grid_z,
    il17rb_log2_tpm1 =
      grid_z * il_sd + il_mean,
    hr_relative_to_median = exp(loghr),
    ci_low = exp(loghr - 1.96 * se),
    ci_high = exp(loghr + 1.96 * se)
  )

  probs <- c(0.10, 0.25, 0.50, 0.75, 0.90)

  pz <- as.numeric(
    quantile(
      d$il17rb_z,
      probs = probs,
      names = FALSE
    )
  )

  Bp <- predict(
    basis,
    newx = pz
  )

  Xp <- sweep(
    as.matrix(Bp),
    2,
    Bref,
    "-"
  )

  lhp <- as.numeric(Xp %*% beta)

  sep <- sqrt(
    rowSums(
      (Xp %*% V) * Xp
    )
  )

  pct <- data.table(
    model = label,
    percentile = paste0(
      as.integer(probs * 100),
      "th"
    ),
    il17rb_z = pz,
    il17rb_log2_tpm1 =
      pz * il_sd + il_mean,
    hr_relative_to_median = exp(lhp),
    ci_low = exp(lhp - 1.96 * sep),
    ci_high = exp(lhp + 1.96 * sep)
  )

  list(
    curve = curve,
    percentile = pct
  )
}

curve_key <- make_joint_spline_curve(
  joint_key,
  "Joint key genomic"
)

curve_cms <- make_joint_spline_curve(
  joint_cms,
  "Joint genomic + CMS"
)

curve_list <- Filter(
  Negate(is.null),
  list(curve_key, curve_cms)
)

if (length(curve_list) > 0L) {
  curve_dt <- rbindlist(
    lapply(curve_list, `[[`, "curve"),
    fill = TRUE
  )

  pct_dt <- rbindlist(
    lapply(curve_list, `[[`, "percentile"),
    fill = TRUE
  )

  write_dt(
    curve_dt,
    file.path(TABLE_DIR, "14_TCGA_joint_molecular_spline_curve_data.csv")
  )

  write_dt(
    pct_dt,
    file.path(TABLE_DIR, "15_TCGA_joint_molecular_spline_percentile_HRs.csv")
  )

  p_curve <- ggplot(
    curve_dt,
    aes(
      x = il17rb_log2_tpm1,
      y = hr_relative_to_median,
      colour = model,
      fill = model
    )
  ) +
    geom_ribbon(
      aes(
        ymin = ci_low,
        ymax = ci_high
      ),
      alpha = 0.15,
      colour = NA
    ) +
    geom_line(linewidth = 1.05) +
    geom_hline(
      yintercept = 1,
      linetype = 2,
      colour = COL_GREY
    ) +
    facet_wrap(
      ~ model,
      scales = "free_y"
    ) +
    scale_y_log10() +
    labs(
      x = "IL17RB expression, log2(TPM + 1)",
      y = "Adjusted HR relative to median IL17RB (log scale)",
      title = "TCGA-COAD: IL17RB spline after molecular adjustment"
    ) +
    theme_publication()

  save_plot_png(
    p_curve,
    file.path(
      FIG_DIR,
      "TCGA_IL17RB_joint_molecular_adjusted_spline"
    ),
    width = 8.2,
    height = 5.0
  )
}


# ==============================================================================
# 17. COMPACT KEY-RESULT TABLE
# ==============================================================================

key_result <- feature_results[
  status == "ESTIMATED",
  .(
    molecular_feature,
    feature_label,
    n,
    events,
    low_epv_lt10,
    same_sample_linear_il17rb_hr,
    molecular_adjusted_linear_il17rb_hr,
    molecular_adjusted_linear_il17rb_p,
    linear_abs_logHR_attenuation_pct,
    same_sample_spline_global_p,
    molecular_adjusted_spline_global_il17rb_p,
    same_sample_nonlinearity_p,
    molecular_adjusted_nonlinearity_p,
    delta_cindex_spline_given_molecular,
    numerically_stable
  )
]

write_dt(
  key_result,
  file.path(TABLE_DIR, "16_TCGA_molecular_confounding_key_results.csv")
)


# ==============================================================================

# ==============================================================================
# FINAL INTEGRATED PUBLICATION OUTPUTS
# ==============================================================================

FINAL_REPORTING_DIR <- file.path(
  FINAL_OUT_ROOT, "figures", "individual", "final_reporting_panels"
)
dir.create(FINAL_REPORTING_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- GSE final molecular-adjusted forests ----
make_gse_final_forest <- function(cohort_name) {
  dd <- gse_confounding_results_final[
    cohort == cohort_name &
      status == "ESTIMATED" &
      is.finite(molecular_adjusted_il17rb_hr_per_1sd)
  ]
  if (nrow(dd) == 0L) return(NULL)

  dd[, feature_label_final := molecular_feature]
  dd[molecular_feature == "CIT_subtype", feature_label_final := "CIT subtype"]
  dd[molecular_feature == "tumour_location", feature_label_final := "Tumour location"]
  dd[, feature_plot := factor(feature_label_final, levels = rev(feature_label_final))]

  this_colour <- unname(COHORT_COLOURS[cohort_name])

  p <- ggplot(
    dd,
    aes(x = molecular_adjusted_il17rb_hr_per_1sd, y = feature_plot)
  ) +
    geom_vline(xintercept = 1, linetype = 2, colour = COL_GREY) +
    geom_errorbar(
      aes(xmin = adjusted_ci_low, xmax = adjusted_ci_high),
      orientation = "y", width = 0.16, linewidth = 0.85,
      colour = this_colour
    ) +
    geom_point(size = 3.6, colour = this_colour) +
    scale_x_log10() +
    labs(
      x = "Molecular-adjusted IL17RB HR per 1-SD increase",
      y = NULL,
      title = paste0(gsub("_", " ", cohort_name), ": measured molecular confounding"),
      subtitle = "Each molecular feature is adjusted separately using the same complete-case patients"
    ) +
    theme_publication()

  path <- save_plot_png(
    p,
    file.path(
      FINAL_REPORTING_DIR,
      paste0(cohort_name, "_molecular_adjusted_IL17RB_forest_FINAL")
    ),
    width = 8.3, height = 5.6
  )

  list(plot = p, path = path)
}

gse_final_plots <- lapply(
  c("GSE_Discovery", "GSE_Validation", "GSE_Pooled"),
  make_gse_final_forest
)
names(gse_final_plots) <- c("GSE_Discovery", "GSE_Validation", "GSE_Pooled")

# ---- TCGA molecular-adjusted linear forest ----
tcga_linear_plot_dt <- feature_results[
  status == "ESTIMATED" &
    is.finite(molecular_adjusted_linear_il17rb_hr)
]

tcga_linear_plot_dt[
  ,
  feature_plot := factor(feature_label, levels = rev(feature_label))
]

p_tcga_linear_forest <- ggplot(
  tcga_linear_plot_dt,
  aes(x = molecular_adjusted_linear_il17rb_hr, y = feature_plot)
) +
  geom_vline(xintercept = 1, linetype = 2, colour = COL_GREY) +
  geom_errorbar(
    aes(xmin = linear_ci_low, xmax = linear_ci_high),
    orientation = "y", width = 0.16, linewidth = 0.85,
    colour = COL_TCGA
  ) +
  geom_point(size = 3.6, colour = COL_TCGA) +
  scale_x_log10() +
  labs(
    x = "Molecular-adjusted linear IL17RB HR per 1-SD increase",
    y = NULL,
    title = "TCGA-COAD: molecular-adjusted linear IL17RB estimates",
    subtitle = "Linear estimates are retained for comparability; the spline analysis is primary in TCGA"
  ) +
  theme_publication()

tcga_linear_forest_path <- save_plot_png(
  p_tcga_linear_forest,
  file.path(FINAL_REPORTING_DIR, "TCGA_molecular_adjusted_linear_IL17RB_forest_FINAL"),
  width = 8.4, height = 5.5
)

# ---- TCGA molecular-adjusted spline evidence ----
tcga_spline_evidence <- feature_results[
  status == "ESTIMATED" &
    is.finite(molecular_adjusted_spline_global_il17rb_p) &
    is.finite(molecular_adjusted_nonlinearity_p),
  .(
    feature_label,
    global_p = molecular_adjusted_spline_global_il17rb_p,
    nonlinearity_p = molecular_adjusted_nonlinearity_p
  )
]

tcga_spline_long <- melt(
  tcga_spline_evidence,
  id.vars = "feature_label",
  variable.name = "test",
  value.name = "p"
)
tcga_spline_long[
  ,
  test := factor(
    test,
    levels = c("global_p", "nonlinearity_p"),
    labels = c("Global spline association", "Spline vs linear non-linearity")
  )
]
tcga_spline_long[, neglog10_p := -log10(p)]
tcga_spline_long[
  ,
  feature_plot := factor(feature_label, levels = rev(unique(feature_label)))
]

p_tcga_spline_evidence <- ggplot(
  tcga_spline_long,
  aes(x = neglog10_p, y = feature_plot, colour = test, shape = test)
) +
  geom_vline(xintercept = -log10(0.05), linetype = 2, colour = COL_GREY) +
  geom_point(size = 3.7) +
  scale_colour_manual(
    values = c(
      "Global spline association" = COL_TCGA,
      "Spline vs linear non-linearity" = COL_PURPLE
    )
  ) +
  labs(
    x = expression(-log[10](italic(P))),
    y = NULL,
    colour = NULL,
    shape = NULL,
    title = "TCGA-COAD: spline evidence after molecular adjustment",
    subtitle = "Dashed line marks P=0.05; each molecular feature is adjusted separately"
  ) +
  theme_publication()

tcga_spline_evidence_path <- save_plot_png(
  p_tcga_spline_evidence,
  file.path(FINAL_REPORTING_DIR, "TCGA_molecular_adjusted_spline_evidence_FINAL"),
  width = 8.4, height = 5.5
)

# ---- Final colour joint TCGA spline panel ----
if (exists("curve_dt") && nrow(curve_dt) > 0L) {
  p_tcga_joint_final <- ggplot(
    curve_dt,
    aes(
      x = il17rb_log2_tpm1,
      y = hr_relative_to_median,
      colour = model,
      fill = model
    )
  ) +
    geom_ribbon(
      aes(ymin = ci_low, ymax = ci_high),
      alpha = 0.14, colour = NA
    ) +
    geom_line(linewidth = 1.05) +
    geom_hline(yintercept = 1, linetype = 2, colour = COL_GREY) +
    facet_wrap(~ model, scales = "free_y") +
    scale_y_log10() +
    labs(
      x = "IL17RB expression, log2(TPM + 1)",
      y = "Adjusted HR relative to median IL17RB",
      title = "TCGA-COAD: joint molecular-adjusted IL17RB spline",
      subtitle = "Joint genomic model and supportive joint + CMS sensitivity"
    ) +
    theme_publication() +
    theme(legend.position = "none")

  tcga_joint_final_path <- save_plot_png(
    p_tcga_joint_final,
    file.path(FINAL_REPORTING_DIR, "TCGA_joint_molecular_adjusted_IL17RB_spline_FINAL"),
    width = 9.4, height = 5.5
  )
} else {
  p_tcga_joint_final <- NULL
  tcga_joint_final_path <- NA_character_
}

# ---- Convenience composite main figure ----
if (
  !is.null(gse_final_plots$GSE_Discovery) &&
  !is.null(gse_final_plots$GSE_Validation)
) {
  p_main_04 <-
    (
      gse_final_plots$GSE_Discovery$plot +
      gse_final_plots$GSE_Validation$plot
    ) /
    (
      p_tcga_linear_forest +
      p_tcga_spline_evidence
    ) +
    plot_annotation(
      title = "Robustness of IL17RB prognostic associations to measured molecular context",
      subtitle = "GSE39582 and TCGA-COAD are analysed independently; persistence after adjustment does not establish causal independence",
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(size = 12.5),
        plot.tag = element_text(face = "bold", size = 18)
      )
    )

  main_04_path <- save_plot_png(
    p_main_04,
    file.path(COMPOSITE_FIG_DIR, "Bulk_Main_Figure_04_molecular_confounding"),
    width = 14.8, height = 10.6
  )

  published_main_04 <- copy_public_figure(
    main_04_path,
    PUBLIC_MAIN_FIG_DIR,
    "Bulk_Main_Figure_04_molecular_confounding.png"
  )
} else {
  main_04_path <- NA_character_
  published_main_04 <- NA_character_
}

# ---- Convenience supplementary composite ----
if (
  !is.null(gse_final_plots$GSE_Pooled) &&
  !is.null(p_tcga_joint_final)
) {
  p_supp_04 <-
    gse_final_plots$GSE_Pooled$plot +
    p_tcga_joint_final +
    plot_annotation(
      title = "Pooled and joint molecular-confounding sensitivities",
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(face = "bold", size = 17),
        plot.tag = element_text(face = "bold", size = 18)
      )
    )

  supp_04_path <- save_plot_png(
    p_supp_04,
    file.path(COMPOSITE_FIG_DIR, "Bulk_Supp_Figure_04_joint_molecular_sensitivity"),
    width = 14.8, height = 6.4
  )

  published_supp_04 <- copy_public_figure(
    supp_04_path,
    PUBLIC_SUPP_FIG_DIR,
    "Bulk_Supp_Figure_04_joint_molecular_sensitivity.png"
  )
} else {
  supp_04_path <- NA_character_
  published_supp_04 <- NA_character_
}

# ==============================================================================
# FINAL INTEGRATED REPORTING TABLES / MANIFESTS
# ==============================================================================

gse_final_reporting <- gse_confounding_results_final[
  status == "ESTIMATED",
  .(
    cohort,
    molecular_feature,
    n,
    events,
    base_il17rb_hr_per_1sd,
    molecular_adjusted_il17rb_hr_per_1sd,
    adjusted_ci_low,
    adjusted_ci_high,
    molecular_adjusted_il17rb_p,
    attenuation_of_abs_logHR_pct,
    numerically_stable
  )
]

fwrite(
  gse_final_reporting,
  file.path(FINAL_OUT_ROOT, "tables", "GSE39582", "12_FINAL_GSE_molecular_confounding_reporting.csv"),
  na = ""
)

fwrite(
  key_result,
  file.path(FINAL_OUT_ROOT, "tables", "TCGA", "18_FINAL_TCGA_molecular_confounding_reporting.csv"),
  na = ""
)

figure_manifest <- data.table(
  figure = c(
    "GSE_Discovery_molecular_adjusted_IL17RB_forest_FINAL",
    "GSE_Validation_molecular_adjusted_IL17RB_forest_FINAL",
    "GSE_Pooled_molecular_adjusted_IL17RB_forest_FINAL",
    "TCGA_molecular_adjusted_linear_IL17RB_forest_FINAL",
    "TCGA_molecular_adjusted_spline_evidence_FINAL",
    "TCGA_joint_molecular_adjusted_IL17RB_spline_FINAL",
    "Bulk_Main_Figure_04_molecular_confounding",
    "Bulk_Supp_Figure_04_joint_molecular_sensitivity"
  ),
  intended_role = c(
    "Individual main-paper candidate",
    "Individual main-paper candidate",
    "Individual supplementary candidate",
    "Individual main-paper candidate",
    "Individual main-paper candidate",
    "Individual supplementary candidate",
    "Convenience main composite",
    "Convenience supplementary composite"
  ),
  path = c(
    if (!is.null(gse_final_plots$GSE_Discovery)) gse_final_plots$GSE_Discovery$path else NA_character_,
    if (!is.null(gse_final_plots$GSE_Validation)) gse_final_plots$GSE_Validation$path else NA_character_,
    if (!is.null(gse_final_plots$GSE_Pooled)) gse_final_plots$GSE_Pooled$path else NA_character_,
    tcga_linear_forest_path,
    tcga_spline_evidence_path,
    tcga_joint_final_path,
    published_main_04,
    published_supp_04
  )
)

fwrite(
  figure_manifest,
  file.path(FINAL_OUT_ROOT, "tables", "04_final_figure_manifest.csv"),
  na = ""
)

integrated_manifest <- data.table(
  parameter = c(
    "script_version",
    "GSE_clinical_adjustment",
    "GSE_stage_parameterisation",
    "GSE_features",
    "GSE_joint_panel",
    "GSE_CIT_rule",
    "TCGA_external_source",
    "TCGA_external_study",
    "TCGA_archive_md5",
    "TCGA_KRAS_BRAF_rule",
    "TCGA_primary_MSI_representation",
    "TCGA_CMS_rule",
    "TCGA_clinical_adjustment",
    "TCGA_IL17RB_primary_functional_form",
    "TCGA_joint_panel",
    "same_sample_rule",
    "cross_cohort_batch_correction",
    "causal_independence_claim",
    "figure_format",
    "figure_dpi"
  ),
  value = c(
    FINAL_SCRIPT_VERSION,
    "age + sex + early/advanced stage",
    "Early=0/I/II; Advanced=III/IV",
    paste(gse_molecular_specs_final$feature, collapse = "; "),
    gse_joint_feature_label_final,
    "CIT C1-C6 retained as CIT; not relabelled CMS",
    "cBioPortal DataHub PanCancer Atlas COAD/READ archive",
    CBIO_STUDY_ID,
    archive_md5,
    "Non-synonymous coding/splice mutations from the verified cBioPortal archive among mutation-profiled patients only; unprofiled patients remain missing",
    PRIMARY_MSI_LABEL,
    "Published CRCSC/Sage-Bionetworks CMS labels; unlabelled patients remain missing",
    "age + sex + detailed pathological stage",
    "3-df natural cubic spline; linear model retained for comparability",
    "KRAS + BRAF + TMB + primary MSI; supportive + CMS sensitivity",
    "Base and molecular-augmented models use identical complete-case patients for each feature",
    "None",
    "No; persistence supports robustness to measured confounding only",
    "PNG only",
    as.character(FIG_DPI)
  )
)

fwrite(
  integrated_manifest,
  file.path(FINAL_OUT_ROOT, "tables", "05_integrated_analysis_manifest.csv"),
  na = ""
)

capture.output(
  sessionInfo(),
  file = file.path(FINAL_OUT_ROOT, "logs", "sessionInfo_final.txt")
)

# ==============================================================================
# FINAL END-OF-RUN SUMMARY
# ==============================================================================

gse_joint_disc <- gse_joint_results_final[cohort == "GSE_Discovery"]
gse_joint_val <- gse_joint_results_final[cohort == "GSE_Validation"]
tcga_joint_key <- joint_results[model == "Joint key genomic"]
tcga_joint_cms <- joint_results[model == "Joint genomic + CMS"]

summary_lines_final <- c(
  "============================================================",
  "FINAL SCRIPT 04 COMPLETE: MOLECULAR / GENOMIC CONFOUNDING",
  "============================================================",
  "",
  paste0(
    "Frozen GSE MD5:  ",
    freeze_check_final[dataset == "GSE39582", observed_md5]
  ),
  paste0(
    "Frozen TCGA MD5: ",
    freeze_check_final[dataset == "TCGA-COAD", observed_md5]
  ),
  "",
  "GSE39582:",
  paste0(
    "Measured molecular features: ",
    paste(gse_molecular_specs_final$feature, collapse = ", ")
  ),
  paste0(
    "Discovery adjusted IL17RB HR range across separate molecular models: ",
    format(
      round(
        min(
          gse_confounding_results_final[
            cohort == "GSE_Discovery" & status == "ESTIMATED",
            molecular_adjusted_il17rb_hr_per_1sd
          ],
          na.rm = TRUE
        ),
        3
      ),
      nsmall = 3
    ),
    " to ",
    format(
      round(
        max(
          gse_confounding_results_final[
            cohort == "GSE_Discovery" & status == "ESTIMATED",
            molecular_adjusted_il17rb_hr_per_1sd
          ],
          na.rm = TRUE
        ),
        3
      ),
      nsmall = 3
    )
  ),
  paste0(
    "GSE Discovery joint MMR+KRAS+BRAF+location HR=",
    format(round(gse_joint_disc$joint_adjusted_il17rb_hr_per_1sd, 3), nsmall = 3),
    " (95% CI ",
    format(round(gse_joint_disc$joint_ci_low, 3), nsmall = 3),
    "-",
    format(round(gse_joint_disc$joint_ci_high, 3), nsmall = 3),
    "), P=",
    fmt_p(gse_joint_disc$joint_adjusted_il17rb_p)
  ),
  paste0(
    "GSE Validation joint HR=",
    format(round(gse_joint_val$joint_adjusted_il17rb_hr_per_1sd, 3), nsmall = 3),
    " (95% CI ",
    format(round(gse_joint_val$joint_ci_low, 3), nsmall = 3),
    "-",
    format(round(gse_joint_val$joint_ci_high, 3), nsmall = 3),
    "), P=",
    fmt_p(gse_joint_val$joint_adjusted_il17rb_p)
  ),
  "",
  "TCGA-COAD:",
  paste0("cBioPortal study: ", CBIO_STUDY_ID),
  paste0("cBioPortal archive MD5: ", archive_md5),
  paste0("Primary MSI representation: ", PRIMARY_MSI_LABEL),
  paste0(
    "CMS classified/available: ",
    sum(!is.na(molecular$CMS)),
    "/",
    nrow(molecular)
  ),
  "One-at-a-time molecular-adjusted TCGA results:"
)

for (i in seq_len(nrow(feature_results))) {
  rr <- feature_results[i]
  if (rr$status == "ESTIMATED") {
    summary_lines_final <- c(
      summary_lines_final,
      paste0(
        rr$molecular_feature,
        ": N=", rr$n,
        ", events=", rr$events,
        ", adjusted linear HR=",
        format(round(rr$molecular_adjusted_linear_il17rb_hr, 3), nsmall = 3),
        ", linear P=", fmt_p(rr$molecular_adjusted_linear_il17rb_p),
        ", spline global P=", fmt_p(rr$molecular_adjusted_spline_global_il17rb_p),
        ", non-linearity P=", fmt_p(rr$molecular_adjusted_nonlinearity_p)
      )
    )
  }
}

summary_lines_final <- c(
  summary_lines_final,
  "",
  paste0(
    "TCGA joint key genomic: status=", tcga_joint_key$status,
    ", N=", tcga_joint_key$n,
    ", events=", tcga_joint_key$events,
    ", spline global P=", fmt_p(tcga_joint_key$molecular_adjusted_spline_global_IL17RB_p),
    ", non-linearity P=", fmt_p(tcga_joint_key$molecular_adjusted_nonlinearity_p)
  ),
  paste0(
    "TCGA joint genomic + CMS: status=", tcga_joint_cms$status,
    ", N=", tcga_joint_cms$n,
    ", events=", tcga_joint_cms$events,
    ", spline global P=", fmt_p(tcga_joint_cms$molecular_adjusted_spline_global_IL17RB_p),
    ", non-linearity P=", fmt_p(tcga_joint_cms$molecular_adjusted_nonlinearity_p)
  ),
  "",
  "Analysis notes:",
  "- IL17RB expression may vary across molecular strata; molecular context is not assumed irrelevant.",
  "- GSE one-at-a-time and compact joint analyses assess robustness to measured confounding.",
  "- In TCGA, the spline is the key functional-form analysis; linear HRs are retained for comparability.",
  "- No MSI or TMB cutpoint is optimised against survival.",
  "- KRAS/BRAF WT is assigned only among mutation-profiled patients.",
  "- CMS uses published CRCSC labels; unlabelled patients remain missing.",
  "- Persistence after molecular adjustment does not establish causal or molecular independence.",
  "- GSE39582 and TCGA-COAD remain analytically separate; no cross-platform batch correction is used.",
  "",
  "Key publication outputs:",
  "- outputs_04/figures/individual/final_reporting_panels/",
  "- public_assets/main_figures/Bulk_Main_Figure_04_molecular_confounding.png",
  "- public_assets/supplementary_figures/Bulk_Supp_Figure_04_joint_molecular_sensitivity.png",
  "",
  "Script 04 outputs completed.",
  "============================================================"
)

writeLines(
  summary_lines_final,
  con = file.path(FINAL_OUT_ROOT, "SCRIPT04_FINAL_SUMMARY.txt")
)

cat(paste(summary_lines_final, collapse = "\n"), "\n")
cat("\nScript 04 finished successfully.\n")
