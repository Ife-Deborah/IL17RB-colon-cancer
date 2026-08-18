#!/usr/bin/env Rscript

# ==============================================================================
# 03_IL17RB_multivariable_clinical_final.R
#
# INPUTS
#   harmonized_data/GSE39582_clean_harmonized.rds
#   harmonized_data/TCGA_COAD_clean_harmonized.rds
#   harmonized_data/bulk_dataset_freeze_manifest.csv
#
# PRIMARY ANALYSIS
#   Cohort-specific multivariable Cox models adjusting for:
#       age + sex + detailed pathological stage + continuous IL17RB
#
# STAGE-STABILITY SENSITIVITY
#   Because the predefined GSE39582 Validation subset contains zero observed
#   deaths in Stage I, the fully categorical detailed-stage model is unstable in
#   that smaller subset. The established stability sensitivity therefore uses:
#       Early    = Stage 0 / I / II
#       Advanced = Stage III / IV
#
# REPORTING PRINCIPLE
#   - GSE Discovery: detailed-stage adjusted model is primary.
#   - GSE Validation: binary-stage result is the stable adjusted sensitivity
#     used for reporting; the detailed-stage estimate is retained for audit.
#   - GSE pooled: detailed-stage model is primary; binary stage is sensitivity.
#   - TCGA-COAD: detailed-stage clinical adjustment is primary.
#   - TCGA is reported with both adjusted linear and adjusted natural-spline
#     IL17RB terms because Script 02 established significant non-linearity.
#
# ADDITIONAL SENSITIVITY
#   GSE39582 models additionally adjust for recorded adjuvant chemotherapy.
#   These analyses assess robustness to recorded treatment but DO NOT establish
#   treatment independence because treatment allocation is observational.
#
# IMPORTANT LIMITS
#   - No molecular/genomic adjustment is performed here (Script 04).
#   - No nomogram, calibration, time-dependent AUC, NRI or DCA here (Script 05).
#   - Apparent C-index differences are descriptive; formal predictive validation
#     is reserved for Script 05.
#   - No cross-cohort batch correction or expression-matrix merging.
#   - No outcome-derived IL17RB cut-point.
#
# FINAL OUTPUT STRUCTURE
#   outputs_03/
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
#   PNG only, 600 dpi. Colour-blind-safe colours are used throughout.
#   Figure labels and panel text are sized for publication readability.
#
# ==============================================================================


# ==============================================================================
# 0. SETTINGS
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

PROJECT_ROOT <- normalizePath(
  getwd(),
  winslash = "/",
  mustWork = TRUE
)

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

OUT_ROOT <- file.path(PROJECT_ROOT, "outputs_03")
TABLE_DIR <- file.path(OUT_ROOT, "tables")
FIG_DIR <- file.path(OUT_ROOT, "figures")
INDIVIDUAL_FIG_DIR <- file.path(FIG_DIR, "individual")
COMPOSITE_FIG_DIR <- file.path(FIG_DIR, "composite")
LOG_DIR <- file.path(OUT_ROOT, "logs")

PUBLIC_ASSET_ROOT <- file.path(PROJECT_ROOT, "public_assets")
PUBLIC_MAIN_FIG_DIR <- file.path(PUBLIC_ASSET_ROOT, "main_figures")
PUBLIC_SUPP_FIG_DIR <- file.path(PUBLIC_ASSET_ROOT, "supplementary_figures")

SCRIPT_VERSION <- "03_IL17RB_multivariable_clinical_final_v1.0"

TCGA_SPLINE_DF <- 3L
GSE_SPLINE_DF <- 3L
FIG_DPI <- 600L

# Colour-blind-safe palette.
COL_DISCOVERY <- "#0072B2"
COL_VALIDATION <- "#D55E00"
COL_POOLED <- "#CC79A7"
COL_TCGA <- "#009E73"
COL_DETAILED <- "#0072B2"
COL_BINARY <- "#D55E00"
COL_TREATMENT <- "#CC79A7"
COL_GREY <- "#777777"
COL_BLACK <- "#222222"

COHORT_COLOURS <- c(
  GSE_Discovery = COL_DISCOVERY,
  GSE_Validation = COL_VALIDATION,
  GSE_Pooled = COL_POOLED,
  TCGA_COAD = COL_TCGA
)

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INDIVIDUAL_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(COMPOSITE_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_MAIN_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_SUPP_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "03_final_multivariable_clinical_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)


# ==============================================================================
# 1. PACKAGES AND HELPERS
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
  fwrite(as.data.table(x), path, na = "")
  log_msg(
    "Wrote: ",
    sub(paste0("^", PROJECT_ROOT, "/?"), "", path)
  )
}

fmt_p <- function(p) {
  if (length(p) == 0L || is.na(p)) return("NA")
  if (p < 0.001) {
    return(format(p, scientific = TRUE, digits = 3))
  }
  format(round(p, 3), nsmall = 3)
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

save_plot_png <- function(
  p,
  base_path,
  width = 7.2,
  height = 5.2,
  dpi = FIG_DPI
) {
  out <- paste0(base_path, ".png")

  ggsave(
    filename = out,
    plot = p,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )

  invisible(out)
}

copy_public_figure <- function(
  source_png,
  destination_dir,
  destination_name
) {
  if (!file.exists(source_png)) {
    fail("Cannot publish missing figure: ", source_png)
  }

  dest <- file.path(
    destination_dir,
    destination_name
  )

  ok <- file.copy(
    source_png,
    dest,
    overwrite = TRUE
  )

  if (!isTRUE(ok)) {
    fail(
      "Failed to copy publication figure to: ",
      dest
    )
  }

  log_msg(
    "Published figure: ",
    sub(
      paste0("^", PROJECT_ROOT, "/?"),
      "",
      dest
    )
  )

  dest
}

theme_publication <- function(
  base_size = 12.5
) {
  theme_classic(
    base_size = base_size,
    base_family = "sans"
  ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 15
      ),
      plot.subtitle = element_text(
        size = 12.2,
        colour = COL_BLACK
      ),
      axis.title = element_text(
        face = "bold",
        size = 12.5
      ),
      axis.text = element_text(
        size = 11.3,
        colour = COL_BLACK
      ),
      legend.title = element_text(
        face = "bold",
        size = 11.8
      ),
      legend.text = element_text(
        size = 11.2
      ),
      legend.position = "bottom",
      strip.text = element_text(
        face = "bold",
        size = 12.5
      )
    )
}

panel_annotation_theme <- theme(
  plot.tag = element_text(
    face = "bold",
    size = 18
  ),
  plot.title = element_text(
    face = "bold"
  )
)

make_binary_stage <- function(x) {
  z <- as.character(x)

  out <- rep(
    NA_character_,
    length(z)
  )

  out[
    z %in% c(
      "0",
      "I",
      "II"
    )
  ] <- "Early"

  out[
    z %in% c(
      "III",
      "IV"
    )
  ] <- "Advanced"

  factor(
    out,
    levels = c(
      "Early",
      "Advanced"
    )
  )
}

check_fit_stability <- function(fit) {
  cf <- coef(fit)
  vv <- vcov(fit)
  se <- sqrt(diag(vv))

  data.table(
    all_coefficients_finite = all(
      is.finite(cf)
    ),
    all_standard_errors_finite = all(
      is.finite(se)
    ),
    max_abs_beta = if (
      length(cf) > 0L
    ) {
      max(abs(cf), na.rm = TRUE)
    } else {
      NA_real_
    },
    max_se = if (
      length(se) > 0L
    ) {
      max(se, na.rm = TRUE)
    } else {
      NA_real_
    },
    suspicious_large_beta = any(
      abs(cf) > 10,
      na.rm = TRUE
    ),
    suspicious_large_se = any(
      se > 10,
      na.rm = TRUE
    )
  )
}


make_stage_factor <- function(x) {
  z <- as.character(x)
  z[is.na(z) | trimws(z) == ""] <- NA_character_

  # Preserve only harmonised v3 stage groups.
  valid <- c("0", "I", "II", "III", "IV")
  z[!is.na(z) & !z %in% valid] <- NA_character_

  observed <- valid[valid %in% unique(z[!is.na(z)])]

  if (length(observed) == 0L) {
    return(factor(rep(NA_character_, length(z))))
  }

  f <- factor(z, levels = observed)

  # Stage I is the conventional reference when available.
  if ("I" %in% levels(f)) {
    f <- relevel(f, ref = "I")
  }

  f
}

make_sex_factor <- function(x) {
  z <- as.character(x)
  z[!z %in% c("Female", "Male")] <- NA_character_
  f <- factor(z, levels = c("Female", "Male"))
  droplevels(f)
}

make_chemo_factor <- function(x) {
  z <- as.character(x)
  z[!z %in% c("No", "Yes")] <- NA_character_
  f <- factor(z, levels = c("No", "Yes"))
  droplevels(f)
}

model_df <- function(fit) {
  attr(logLik(fit), "df")
}

model_loglik <- function(fit) {
  as.numeric(logLik(fit))
}

model_cindex <- function(fit) {
  ss <- summary(fit)$concordance

  if (length(ss) < 2L) {
    return(c(cindex = NA_real_, se = NA_real_))
  }

  c(
    cindex = unname(ss[1]),
    se = unname(ss[2])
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

extract_cox_coefficients <- function(
  fit,
  cohort,
  model_name,
  analysis_role
) {
  ss <- summary(fit)

  if (is.null(ss$coefficients) || nrow(ss$coefficients) == 0L) {
    return(data.table())
  }

  cf <- as.data.frame(ss$coefficients)
  ci <- as.data.frame(ss$conf.int)

  data.table(
    cohort = cohort,
    analysis_role = analysis_role,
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

extract_ph <- function(
  fit,
  cohort,
  model_name
) {
  zz <- cox.zph(
    fit,
    transform = "km",
    terms = TRUE,
    singledf = FALSE
  )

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
    model = model_name,
    term = tab$term,
    chisq = if (length(chisq_col) == 1L) tab[[chisq_col]] else NA_real_,
    p = if (length(p_col) == 1L) tab[[p_col]] else NA_real_
  )
}


# ==============================================================================
# 2. VERIFY FROZEN INPUTS
# ==============================================================================

log_msg("============================================================")
log_msg("IL17RB MULTIVARIABLE CLINICAL PROGNOSTIC ANALYSIS")
log_msg("============================================================")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("Script version: ", SCRIPT_VERSION)

for (f in c(GSE_RDS, TCGA_RDS, FREEZE_MANIFEST)) {
  if (!file.exists(f)) {
    fail("Required input not found: ", f)
  }
}

freeze_manifest <- fread(FREEZE_MANIFEST)

if (
  "portable_freeze" %in% names(freeze_manifest) &&
    any(freeze_manifest$portable_freeze %in% FALSE)
) {
  fail(
    "Freeze manifest contains a non-portable object. ",
    "Rerun final Script 01 before Script 03."
  )
}


verify_md5 <- function(dataset_name, path) {
  row <- freeze_manifest[dataset == dataset_name]

  if (nrow(row) != 1L) {
    fail(
      "Expected exactly one freeze-manifest row for ",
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
  fail(
    "At least one frozen input failed MD5 verification. ",
    "Do not continue."
  )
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
# 3. EXTRACT EXPRESSION AND METADATA
# ==============================================================================

gse_expr <- gse$gene_expression
gse_meta <- as.data.table(copy(gse$metadata))

tcga_expr <- tcga$log2_tpm1
tcga_meta <- as.data.table(copy(tcga$metadata))
tcga_il17_map <- as.data.table(copy(tcga$il17_mapping))

required_gse_meta <- c(
  "sample_id",
  "tissue_class",
  "cohort_label",
  "age_years",
  "sex",
  "stage_group",
  "adjuvant_chemotherapy",
  "os_time_months",
  "os_event",
  "os_eligible"
)

required_tcga_meta <- c(
  "patient_id",
  "age_years",
  "sex",
  "stage_group",
  "os_time_days",
  "os_event",
  "os_eligible"
)

if (length(setdiff(required_gse_meta, names(gse_meta))) > 0L) {
  fail(
    "GSE metadata is missing required variables: ",
    paste(
      setdiff(required_gse_meta, names(gse_meta)),
      collapse = ", "
    )
  )
}

if (length(setdiff(required_tcga_meta, names(tcga_meta))) > 0L) {
  fail(
    "TCGA metadata is missing required variables: ",
    paste(
      setdiff(required_tcga_meta, names(tcga_meta)),
      collapse = ", "
    )
  )
}

if (!"IL17RB" %in% rownames(gse_expr)) {
  fail("IL17RB is absent from frozen GSE gene-expression matrix.")
}

if (!identical(colnames(gse_expr), gse_meta$sample_id)) {
  idx <- match(colnames(gse_expr), gse_meta$sample_id)
  if (anyNA(idx)) {
    fail("Could not align GSE metadata to expression matrix.")
  }
  gse_meta <- gse_meta[idx]
}

if (!identical(colnames(tcga_expr), tcga_meta$patient_id)) {
  idx <- match(colnames(tcga_expr), tcga_meta$patient_id)
  if (anyNA(idx)) {
    fail("Could not align TCGA metadata to expression matrix.")
  }
  tcga_meta <- tcga_meta[idx]
}

tcga_il17rb_map <- tcga_il17_map[canonical_gene == "IL17RB"]

if (nrow(tcga_il17rb_map) != 1L) {
  fail(
    "Expected exactly one IL17RB feature in frozen TCGA mapping; found ",
    nrow(tcga_il17rb_map),
    "."
  )
}

tcga_il17rb_gene_id <- tcga_il17rb_map$gene_id_versioned[1]

if (!tcga_il17rb_gene_id %in% rownames(tcga_expr)) {
  fail(
    "Mapped TCGA IL17RB feature is absent from expression matrix: ",
    tcga_il17rb_gene_id
  )
}

gse_il17rb <- as.numeric(gse_expr["IL17RB", ])
tcga_il17rb <- as.numeric(tcga_expr[tcga_il17rb_gene_id, ])


# ==============================================================================
# 4. DEFINE OS COHORTS AND STANDARDISE IL17RB
# ==============================================================================

log_msg("")
log_msg("---- Defining clinical multivariable cohorts ----")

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

tcga_idx <- which(
  tcga_meta$os_eligible %in% TRUE
)

standardise_on_endpoint_cohort <- function(x, idx) {
  m <- mean(x[idx], na.rm = TRUE)
  s <- sd(x[idx], na.rm = TRUE)

  if (!is.finite(s) || s <= 0) {
    fail("Expression SD is zero/undefined in an analysis cohort.")
  }

  z <- rep(NA_real_, length(x))
  z[idx] <- (x[idx] - m) / s

  list(z = z, mean = m, sd = s)
}

gse_disc_scale <- standardise_on_endpoint_cohort(
  gse_il17rb,
  gse_discovery_idx
)

gse_val_scale <- standardise_on_endpoint_cohort(
  gse_il17rb,
  gse_validation_idx
)

gse_pool_scale <- standardise_on_endpoint_cohort(
  gse_il17rb,
  gse_pooled_idx
)

tcga_scale <- standardise_on_endpoint_cohort(
  tcga_il17rb,
  tcga_idx
)


# ==============================================================================
# 5. PREPARE CORE COMPLETE-CASE DATA
# ==============================================================================

build_core_data <- function(
  meta,
  expression,
  expression_z,
  idx,
  id_var,
  time_var,
  event_var,
  cohort_name,
  analysis_role,
  time_unit
) {
  d <- data.table(
    id = as.character(meta[[id_var]][idx]),
    time = safe_num(meta[[time_var]][idx]),
    event = as.integer(meta[[event_var]][idx]),
    age_years = safe_num(meta$age_years[idx]),
    sex = make_sex_factor(meta$sex[idx]),
    stage_group = make_stage_factor(meta$stage_group[idx]),
    il17rb = as.numeric(expression[idx]),
    il17rb_z = as.numeric(expression_z[idx])
  )

  n_endpoint <- nrow(d)

  d[, complete_core := (
    is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_group) &
      is.finite(il17rb_z)
  )]

  d_cc <- d[complete_core == TRUE]

  if (nrow(d_cc) == 0L) {
    fail("No complete cases for ", cohort_name, ".")
  }

  d_cc[, age10 := (age_years - mean(age_years)) / 10]

  stage_counts <- d_cc[, .N, by = stage_group][order(stage_group)]

  list(
    data = d_cc,
    accounting = data.table(
      cohort = cohort_name,
      analysis_role = analysis_role,
      endpoint = "OS",
      endpoint_eligible_n = n_endpoint,
      core_complete_case_n = nrow(d_cc),
      core_excluded_missing_clinical = n_endpoint - nrow(d_cc),
      events_core = sum(d_cc$event == 1L),
      censored_core = sum(d_cc$event == 0L),
      expression_mean_endpoint_cohort = mean(expression[idx], na.rm = TRUE),
      expression_sd_endpoint_cohort = sd(expression[idx], na.rm = TRUE),
      time_unit = time_unit
    ),
    stage_counts = data.table(
      cohort = cohort_name,
      stage_group = stage_counts$stage_group,
      n = stage_counts$N
    )
  )
}

core_data <- list(
  GSE_Discovery = build_core_data(
    meta = gse_meta,
    expression = gse_il17rb,
    expression_z = gse_disc_scale$z,
    idx = gse_discovery_idx,
    id_var = "sample_id",
    time_var = "os_time_months",
    event_var = "os_event",
    cohort_name = "GSE_Discovery",
    analysis_role = "Primary development",
    time_unit = "months"
  ),
  GSE_Validation = build_core_data(
    meta = gse_meta,
    expression = gse_il17rb,
    expression_z = gse_val_scale$z,
    idx = gse_validation_idx,
    id_var = "sample_id",
    time_var = "os_time_months",
    event_var = "os_event",
    cohort_name = "GSE_Validation",
    analysis_role = "Predefined GSE validation subset",
    time_unit = "months"
  ),
  GSE_Pooled = build_core_data(
    meta = gse_meta,
    expression = gse_il17rb,
    expression_z = gse_pool_scale$z,
    idx = gse_pooled_idx,
    id_var = "sample_id",
    time_var = "os_time_months",
    event_var = "os_event",
    cohort_name = "GSE_Pooled",
    analysis_role = "Pooled GSE sensitivity",
    time_unit = "months"
  ),
  TCGA_COAD = build_core_data(
    meta = tcga_meta,
    expression = tcga_il17rb,
    expression_z = tcga_scale$z,
    idx = tcga_idx,
    id_var = "patient_id",
    time_var = "os_time_days",
    event_var = "os_event",
    cohort_name = "TCGA_COAD",
    analysis_role = "Independent external cohort",
    time_unit = "days"
  )
)

core_accounting <- rbindlist(
  lapply(core_data, `[[`, "accounting"),
  fill = TRUE
)

stage_accounting <- rbindlist(
  lapply(core_data, `[[`, "stage_counts"),
  fill = TRUE
)

write_dt(
  core_accounting,
  file.path(TABLE_DIR, "01_core_multivariable_cohort_accounting.csv")
)

write_dt(
  stage_accounting,
  file.path(TABLE_DIR, "02_core_stage_distribution.csv")
)

for (nm in names(core_data)) {
  dd <- core_data[[nm]]$data
  log_msg(
    nm,
    ": endpoint N=",
    core_data[[nm]]$accounting$endpoint_eligible_n,
    ", complete-case N=",
    nrow(dd),
    ", events=",
    sum(dd$event == 1L)
  )
}


# ==============================================================================
# 6. FIT CORE CLINICAL-ONLY AND CLINICAL + LINEAR IL17RB MODELS
# ==============================================================================

log_msg("")
log_msg("---- Core multivariable linear IL17RB models ----")

fit_core_models <- function(
  d,
  cohort_name,
  analysis_role
) {
  clinical_formula <- Surv(time, event) ~ age10 + sex + stage_group
  augmented_formula <- Surv(time, event) ~ age10 + sex + stage_group + il17rb_z

  fit_clinical <- coxph(
    clinical_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  fit_augmented <- coxph(
    augmented_formula,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  lr <- lrt_from_models(
    fit_clinical,
    fit_augmented
  )

  c0 <- model_cindex(fit_clinical)
  c1 <- model_cindex(fit_augmented)

  ss <- summary(fit_augmented)
  il_idx <- which(
    rownames(ss$coefficients) == "il17rb_z"
  )

  if (length(il_idx) != 1L) {
    fail(
      "Could not locate IL17RB coefficient in ",
      cohort_name,
      " augmented model."
    )
  }

  il_hr <- ss$conf.int[il_idx, "exp(coef)"]
  il_low <- ss$conf.int[il_idx, "lower .95"]
  il_high <- ss$conf.int[il_idx, "upper .95"]
  il_p <- ss$coefficients[il_idx, "Pr(>|z|)"]

  events <- sum(d$event == 1L)
  augmented_df <- model_df(fit_augmented)

  result <- data.table(
    cohort = cohort_name,
    analysis_role = analysis_role,
    n = nrow(d),
    events = events,
    adjusted_il17rb_hr_per_1sd = il_hr,
    ci_low = il_low,
    ci_high = il_high,
    wald_p = il_p,
    clinical_model_df = model_df(fit_clinical),
    augmented_model_df = augmented_df,
    events_per_augmented_model_df = events / augmented_df,
    low_epv_lt10 = (events / augmented_df) < 10,
    clinical_loglik = model_loglik(fit_clinical),
    augmented_loglik = model_loglik(fit_augmented),
    incremental_lrt_chisq = lr$chisq,
    incremental_lrt_df = lr$df,
    incremental_lrt_p = lr$p,
    clinical_AIC = AIC(fit_clinical),
    augmented_AIC = AIC(fit_augmented),
    delta_AIC_augmented_minus_clinical =
      AIC(fit_augmented) - AIC(fit_clinical),
    clinical_cindex = c0["cindex"],
    clinical_cindex_se = c0["se"],
    augmented_cindex = c1["cindex"],
    augmented_cindex_se = c1["se"],
    delta_cindex_apparent = c1["cindex"] - c0["cindex"]
  )

  list(
    clinical = fit_clinical,
    augmented = fit_augmented,
    result = result,
    coefficients = rbind(
      extract_cox_coefficients(
        fit_clinical,
        cohort_name,
        "Clinical only",
        analysis_role
      ),
      extract_cox_coefficients(
        fit_augmented,
        cohort_name,
        "Clinical + linear IL17RB",
        analysis_role
      ),
      fill = TRUE
    ),
    ph = extract_ph(
      fit_augmented,
      cohort_name,
      "Clinical + linear IL17RB"
    )
  )
}

core_fits <- list()

for (nm in names(core_data)) {
  role <- core_data[[nm]]$accounting$analysis_role
  core_fits[[nm]] <- fit_core_models(
    core_data[[nm]]$data,
    nm,
    role
  )
}

core_results <- rbindlist(
  lapply(core_fits, `[[`, "result"),
  fill = TRUE
)

core_coefficients <- rbindlist(
  lapply(core_fits, `[[`, "coefficients"),
  fill = TRUE
)

core_ph <- rbindlist(
  lapply(core_fits, `[[`, "ph"),
  fill = TRUE
)

write_dt(
  core_results,
  file.path(TABLE_DIR, "03_adjusted_IL17RB_linear_core_models.csv")
)

write_dt(
  core_coefficients,
  file.path(TABLE_DIR, "04_core_model_all_coefficients.csv")
)

write_dt(
  core_ph,
  file.path(TABLE_DIR, "05_core_augmented_PH_diagnostics.csv")
)


# ==============================================================================
# 7. ADJUSTED IL17RB FOREST PLOT
# ==============================================================================

forest_dt <- copy(core_results)

forest_dt[, cohort_plot := factor(
  cohort,
  levels = rev(c(
    "GSE_Discovery",
    "GSE_Validation",
    "GSE_Pooled",
    "TCGA_COAD"
  )),
  labels = rev(c(
    "GSE discovery",
    "GSE predefined validation",
    "GSE pooled sensitivity",
    "TCGA-COAD"
  ))
)]

p_forest <- ggplot(
  forest_dt,
  aes(
    x = adjusted_il17rb_hr_per_1sd,
    y = cohort_plot,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      xmin = ci_low,
      xmax = ci_high
    ),
    orientation = "y",
    width = 0.16
  ) +
  geom_point(size = 3.4) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x = "Adjusted hazard ratio per 1-SD increase in IL17RB (log scale)",
    y = NULL,
    title = "IL17RB and overall survival after clinical adjustment",
    subtitle = "Adjusted for age, sex and pathological stage group"
  ) +
  theme_publication()

p_detailed_forest <- p_forest

save_plot_png(
  p_detailed_forest,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_adjusted_linear_OS_forest_detailed_stage"
  ),
  width = 7.2,
  height = 4.6
)


# ==============================================================================
# 8. ADJUSTED FUNCTIONAL-FORM ANALYSIS
# ==============================================================================

log_msg("")
log_msg("---- Adjusted IL17RB functional-form analysis ----")

fit_adjusted_spline <- function(
  d,
  cohort_name,
  spline_df
) {
  # Create the spline basis explicitly so the same basis can be used for
  # relative-hazard prediction.
  basis <- splines::ns(
    d$il17rb_z,
    df = spline_df
  )

  basis_mat <- as.matrix(basis)
  colnames(basis_mat) <- paste0(
    "il17rb_ns",
    seq_len(ncol(basis_mat))
  )

  d2 <- cbind(
    copy(d),
    as.data.table(basis_mat)
  )

  spline_terms <- paste(
    colnames(basis_mat),
    collapse = " + "
  )

  spline_formula <- as.formula(
    paste0(
      "Surv(time, event) ~ age10 + sex + stage_group + ",
      spline_terms
    )
  )

  fit_spline <- coxph(
    spline_formula,
    data = d2,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  fit_clinical <- core_fits[[cohort_name]]$clinical
  fit_linear <- core_fits[[cohort_name]]$augmented

  lr_global <- lrt_from_models(
    fit_clinical,
    fit_spline
  )

  lr_nonlin <- lrt_from_models(
    fit_linear,
    fit_spline
  )

  c_clin <- model_cindex(fit_clinical)
  c_linear <- model_cindex(fit_linear)
  c_spline <- model_cindex(fit_spline)

  result <- data.table(
    cohort = cohort_name,
    n = nrow(d),
    events = sum(d$event == 1L),
    spline_df = spline_df,
    clinical_model_df = model_df(fit_clinical),
    linear_model_df = model_df(fit_linear),
    spline_model_df = model_df(fit_spline),
    clinical_AIC = AIC(fit_clinical),
    linear_AIC = AIC(fit_linear),
    spline_AIC = AIC(fit_spline),
    spline_vs_clinical_lrt_chisq = lr_global$chisq,
    spline_vs_clinical_lrt_df = lr_global$df,
    spline_vs_clinical_global_p = lr_global$p,
    spline_vs_linear_lrt_chisq = lr_nonlin$chisq,
    spline_vs_linear_lrt_df = lr_nonlin$df,
    spline_vs_linear_nonlinearity_p = lr_nonlin$p,
    clinical_cindex = c_clin["cindex"],
    linear_cindex = c_linear["cindex"],
    spline_cindex = c_spline["cindex"],
    delta_cindex_spline_vs_clinical =
      c_spline["cindex"] - c_clin["cindex"],
    delta_cindex_spline_vs_linear =
      c_spline["cindex"] - c_linear["cindex"],
    spline_model_events_per_df =
      sum(d$event == 1L) / model_df(fit_spline),
    low_epv_lt10 =
      (sum(d$event == 1L) / model_df(fit_spline)) < 10
  )

  list(
    fit = fit_spline,
    basis = basis,
    data = d2,
    result = result,
    ph = extract_ph(
      fit_spline,
      cohort_name,
      paste0(
        "Clinical + spline IL17RB df=",
        spline_df
      )
    )
  )
}

spline_fits <- list(
  GSE_Discovery = fit_adjusted_spline(
    core_data$GSE_Discovery$data,
    "GSE_Discovery",
    GSE_SPLINE_DF
  ),
  GSE_Validation = fit_adjusted_spline(
    core_data$GSE_Validation$data,
    "GSE_Validation",
    GSE_SPLINE_DF
  ),
  GSE_Pooled = fit_adjusted_spline(
    core_data$GSE_Pooled$data,
    "GSE_Pooled",
    GSE_SPLINE_DF
  ),
  TCGA_COAD = fit_adjusted_spline(
    core_data$TCGA_COAD$data,
    "TCGA_COAD",
    TCGA_SPLINE_DF
  )
)

spline_results <- rbindlist(
  lapply(spline_fits, `[[`, "result"),
  fill = TRUE
)

spline_ph <- rbindlist(
  lapply(spline_fits, `[[`, "ph"),
  fill = TRUE
)

write_dt(
  spline_results,
  file.path(TABLE_DIR, "06_adjusted_IL17RB_spline_functional_form_tests.csv")
)

write_dt(
  spline_ph,
  file.path(TABLE_DIR, "07_adjusted_spline_PH_diagnostics.csv")
)


# ==============================================================================
# 9. TCGA ADJUSTED SPLINE RELATIVE-HAZARD ESTIMATES
# ==============================================================================

log_msg("")
log_msg("---- TCGA adjusted spline relative-hazard estimates ----")

tcga_spline <- spline_fits$TCGA_COAD
tcga_d <- core_data$TCGA_COAD$data

basis <- tcga_spline$basis
fit <- tcga_spline$fit

grid_z <- seq(
  quantile(tcga_d$il17rb_z, 0.01, na.rm = TRUE),
  quantile(tcga_d$il17rb_z, 0.99, na.rm = TRUE),
  length.out = 300
)

ref_z <- median(tcga_d$il17rb_z)
ref_raw <- median(tcga_d$il17rb)

basis_grid <- predict(
  basis,
  newx = grid_z
)

basis_ref <- as.numeric(
  predict(
    basis,
    newx = ref_z
  )
)

# The IL17RB spline coefficients are the last spline_df coefficients because
# the model formula is age + sex + stage + spline basis. Locate by term name
# rather than relying on coefficient position.
coef_names <- names(coef(fit))
spline_coef_names <- grep(
  "^il17rb_ns",
  coef_names,
  value = TRUE
)

if (length(spline_coef_names) != TCGA_SPLINE_DF) {
  fail(
    "Could not identify all TCGA adjusted IL17RB spline coefficients."
  )
}

beta_spline <- coef(fit)[spline_coef_names]
V_spline <- vcov(fit)[
  spline_coef_names,
  spline_coef_names,
  drop = FALSE
]

xdiff <- sweep(
  as.matrix(basis_grid),
  2,
  basis_ref,
  FUN = "-"
)

log_hr <- as.numeric(
  xdiff %*% beta_spline
)

se_log_hr <- sqrt(
  rowSums(
    (xdiff %*% V_spline) * xdiff
  )
)

# Convert z back to raw log2(TPM+1) using the original endpoint-cohort scale
# from Script 02, not the smaller complete-case sample SD.
tcga_expr_mean <- tcga_scale$mean
tcga_expr_sd <- tcga_scale$sd

tcga_curve <- data.table(
  il17rb_z = grid_z,
  il17rb_log2_tpm1 =
    grid_z * tcga_expr_sd + tcga_expr_mean,
  hr_relative_to_median = exp(log_hr),
  ci_low = exp(log_hr - 1.96 * se_log_hr),
  ci_high = exp(log_hr + 1.96 * se_log_hr),
  reference_z = ref_z,
  reference_log2_tpm1 = ref_raw
)

write_dt(
  tcga_curve,
  file.path(TABLE_DIR, "08_TCGA_adjusted_spline_curve_data.csv")
)

percentile_probs <- c(0.10, 0.25, 0.50, 0.75, 0.90)

percentile_z <- as.numeric(
  quantile(
    tcga_d$il17rb_z,
    probs = percentile_probs,
    na.rm = TRUE,
    names = FALSE
  )
)

basis_pct <- predict(
  basis,
  newx = percentile_z
)

xdiff_pct <- sweep(
  as.matrix(basis_pct),
  2,
  basis_ref,
  FUN = "-"
)

log_hr_pct <- as.numeric(
  xdiff_pct %*% beta_spline
)

se_pct <- sqrt(
  rowSums(
    (xdiff_pct %*% V_spline) * xdiff_pct
  )
)

tcga_percentiles <- data.table(
  percentile = paste0(
    as.integer(percentile_probs * 100),
    "th"
  ),
  il17rb_z = percentile_z,
  il17rb_log2_tpm1 =
    percentile_z * tcga_expr_sd + tcga_expr_mean,
  adjusted_hr_relative_to_median = exp(log_hr_pct),
  ci_low = exp(log_hr_pct - 1.96 * se_pct),
  ci_high = exp(log_hr_pct + 1.96 * se_pct),
  adjustment = "age + sex + stage_group"
)

write_dt(
  tcga_percentiles,
  file.path(TABLE_DIR, "09_TCGA_adjusted_spline_percentile_HRs.csv")
)

tcga_spline_row <- spline_results[cohort == "TCGA_COAD"]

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
    linewidth = 1.1,
    colour = COL_TCGA
  ) +
  geom_hline(
    yintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_vline(
    xintercept = ref_raw,
    linetype = 3,
    colour = COL_GREY
  ) +
  geom_rug(
    data = tcga_d,
    aes(
      x = il17rb,
      y = NULL
    ),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.16,
    colour = COL_TCGA
  ) +
  scale_y_log10() +
  labs(
    x = "IL17RB expression, log2(TPM + 1)",
    y = "Adjusted hazard ratio relative to median IL17RB (log scale)",
    title = "TCGA-COAD: adjusted non-linear IL17RB–overall survival association",
    subtitle = paste0(
      "Adjusted for age, sex and stage; global IL17RB P=",
      fmt_p(
        tcga_spline_row$spline_vs_clinical_global_p
      ),
      "; non-linearity P=",
      fmt_p(
        tcga_spline_row$spline_vs_linear_nonlinearity_p
      )
    )
  ) +
  theme_publication()

p_tcga_spline_detailed <- p_tcga_spline

save_plot_png(
  p_tcga_spline_detailed,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "TCGA_IL17RB_adjusted_spline_OS_detailed_stage"
  ),
  width = 7.2,
  height = 5.4
)


# ==============================================================================
# 10. GSE TREATMENT-ADJUSTED SENSITIVITY ANALYSIS
# ==============================================================================

log_msg("")
log_msg("---- GSE treatment-adjusted sensitivity analysis ----")

build_gse_treatment_data <- function(
  idx,
  expression_z,
  cohort_name
) {
  d <- data.table(
    id = gse_meta$sample_id[idx],
    time = safe_num(gse_meta$os_time_months[idx]),
    event = as.integer(gse_meta$os_event[idx]),
    age_years = safe_num(gse_meta$age_years[idx]),
    sex = make_sex_factor(gse_meta$sex[idx]),
    stage_group = make_stage_factor(
      gse_meta$stage_group[idx]
    ),
    chemo = make_chemo_factor(
      gse_meta$adjuvant_chemotherapy[idx]
    ),
    il17rb_z = as.numeric(expression_z[idx])
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_group) &
      !is.na(chemo) &
      is.finite(il17rb_z)
  ]

  if (nrow(d) == 0L) {
    fail(
      "No complete cases for treatment sensitivity: ",
      cohort_name
    )
  }

  d[, age10 := (age_years - mean(age_years)) / 10]

  d
}

treatment_inputs <- list(
  GSE_Discovery = build_gse_treatment_data(
    gse_discovery_idx,
    gse_disc_scale$z,
    "GSE_Discovery"
  ),
  GSE_Validation = build_gse_treatment_data(
    gse_validation_idx,
    gse_val_scale$z,
    "GSE_Validation"
  ),
  GSE_Pooled = build_gse_treatment_data(
    gse_pooled_idx,
    gse_pool_scale$z,
    "GSE_Pooled"
  )
)

fit_treatment_sensitivity <- function(
  d,
  cohort_name
) {
  clinical_treatment <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_group + chemo,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  augmented_treatment <- coxph(
    Surv(time, event) ~
      age10 + sex + stage_group + chemo + il17rb_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE
  )

  lr <- lrt_from_models(
    clinical_treatment,
    augmented_treatment
  )

  ss <- summary(augmented_treatment)
  i <- which(
    rownames(ss$coefficients) == "il17rb_z"
  )

  if (length(i) != 1L) {
    fail(
      "Could not locate IL17RB term in treatment model: ",
      cohort_name
    )
  }

  c0 <- model_cindex(clinical_treatment)
  c1 <- model_cindex(augmented_treatment)

  data.table(
    cohort = cohort_name,
    analysis = "Treatment-adjusted sensitivity",
    n = nrow(d),
    events = sum(d$event == 1L),
    adjusted_il17rb_hr_per_1sd =
      ss$conf.int[i, "exp(coef)"],
    ci_low =
      ss$conf.int[i, "lower .95"],
    ci_high =
      ss$conf.int[i, "upper .95"],
    wald_p =
      ss$coefficients[i, "Pr(>|z|)"],
    incremental_lrt_chisq = lr$chisq,
    incremental_lrt_df = lr$df,
    incremental_lrt_p = lr$p,
    clinical_treatment_cindex = c0["cindex"],
    augmented_treatment_cindex = c1["cindex"],
    delta_cindex_apparent =
      c1["cindex"] - c0["cindex"],
    model_df = model_df(augmented_treatment),
    events_per_model_df =
      sum(d$event == 1L) /
      model_df(augmented_treatment),
    low_epv_lt10 =
      (
        sum(d$event == 1L) /
          model_df(augmented_treatment)
      ) < 10,
    caution = paste(
      "Recorded adjuvant chemotherapy is observational;",
      "this sensitivity analysis does not establish treatment independence."
    )
  )
}

treatment_results <- rbindlist(
  lapply(
    names(treatment_inputs),
    function(nm) {
      fit_treatment_sensitivity(
        treatment_inputs[[nm]],
        nm
      )
    }
  ),
  fill = TRUE
)

write_dt(
  treatment_results,
  file.path(TABLE_DIR, "10_GSE_treatment_adjusted_IL17RB_sensitivity.csv")
)

treatment_results_detailed <- copy(treatment_results)


# ==============================================================================
# 11. COMPACT KEY-RESULT TABLE
# ==============================================================================

key_results <- merge(
  core_results[, .(
    cohort,
    analysis_role,
    n,
    events,
    adjusted_linear_hr_per_1sd =
      adjusted_il17rb_hr_per_1sd,
    linear_ci_low = ci_low,
    linear_ci_high = ci_high,
    linear_wald_p = wald_p,
    linear_incremental_lrt_p =
      incremental_lrt_p,
    clinical_cindex,
    linear_augmented_cindex =
      augmented_cindex,
    linear_delta_cindex =
      delta_cindex_apparent,
    linear_low_epv_lt10 =
      low_epv_lt10
  )],
  spline_results[, .(
    cohort,
    adjusted_spline_global_p =
      spline_vs_clinical_global_p,
    adjusted_nonlinearity_p =
      spline_vs_linear_nonlinearity_p,
    spline_cindex,
    spline_delta_cindex_vs_clinical =
      delta_cindex_spline_vs_clinical,
    spline_low_epv_lt10 =
      low_epv_lt10
  )],
  by = "cohort",
  all.x = TRUE
)

write_dt(
  key_results,
  file.path(TABLE_DIR, "11_multivariable_key_results.csv")
)




# ==============================================================================
# 12. DETAILED-STAGE NUMERICAL-STABILITY AUDIT
# ==============================================================================

log_msg("")
log_msg("---- Detailed-stage numerical-stability audit ----")

detailed_stability <- rbindlist(
  lapply(
    names(core_fits),
    function(nm) {
      st <- check_fit_stability(
        core_fits[[nm]]$augmented
      )

      data.table(
        cohort = nm,
        n = core_results[
          cohort == nm,
          n
        ],
        events = core_results[
          cohort == nm,
          events
        ],
        all_coefficients_finite =
          st$all_coefficients_finite,
        all_standard_errors_finite =
          st$all_standard_errors_finite,
        max_abs_beta =
          st$max_abs_beta,
        max_se =
          st$max_se,
        suspicious_large_beta =
          st$suspicious_large_beta,
        suspicious_large_se =
          st$suspicious_large_se,
        model_numerically_stable =
          st$all_coefficients_finite &
          st$all_standard_errors_finite &
          !st$suspicious_large_beta &
          !st$suspicious_large_se
      )
    }
  ),
  fill = TRUE
)

write_dt(
  detailed_stability,
  file.path(
    TABLE_DIR,
    "12_detailed_stage_model_stability_audit.csv"
  )
)


# ==============================================================================
# 13. ORIGINAL-STAGE EVENT ACCOUNTING
# ==============================================================================

log_msg("")
log_msg("---- Auditing OS events within original stage categories ----")

stage_order <- c(
  "0",
  "I",
  "II",
  "III",
  "IV"
)

stage_event_table_one <- function(
  meta,
  idx,
  stage_var,
  event_var,
  cohort_name
) {
  d <- data.table(
    stage_group =
      as.character(
        meta[[stage_var]][idx]
      ),
    event =
      as.integer(
        meta[[event_var]][idx]
      )
  )

  d <- d[
    !is.na(stage_group) &
      stage_group %in% stage_order &
      event %in% c(
        0L,
        1L
      )
  ]

  out <- d[
    ,
    .(
      n = .N,
      events = sum(
        event == 1L
      ),
      censored = sum(
        event == 0L
      ),
      event_fraction = mean(
        event == 1L
      ),
      zero_events =
        sum(
          event == 1L
        ) == 0L,
      zero_censored =
        sum(
          event == 0L
        ) == 0L
    ),
    by = stage_group
  ]

  out[
    ,
    cohort := cohort_name
  ]

  out[
    ,
    stage_group := factor(
      stage_group,
      levels = stage_order
    )
  ]

  setorder(
    out,
    stage_group
  )

  out[
    ,
    stage_group :=
      as.character(
        stage_group
      )
  ]

  out
}

original_stage_events <- rbindlist(
  list(
    stage_event_table_one(
      gse_meta,
      gse_discovery_idx,
      "stage_group",
      "os_event",
      "GSE_Discovery"
    ),
    stage_event_table_one(
      gse_meta,
      gse_validation_idx,
      "stage_group",
      "os_event",
      "GSE_Validation"
    ),
    stage_event_table_one(
      gse_meta,
      gse_pooled_idx,
      "stage_group",
      "os_event",
      "GSE_Pooled"
    ),
    stage_event_table_one(
      tcga_meta,
      tcga_idx,
      "stage_group",
      "os_event",
      "TCGA_COAD"
    )
  ),
  fill = TRUE
)

write_dt(
  original_stage_events,
  file.path(
    TABLE_DIR,
    "13_original_stage_OS_event_accounting.csv"
  )
)

validation_zero_event_stages <-
  original_stage_events[
    cohort == "GSE_Validation" &
      zero_events == TRUE,
    stage_group
  ]

if (
  length(
    validation_zero_event_stages
  ) > 0L
) {
  log_msg(
    "GSE Validation original stage category/categories with ZERO OS events: ",
    paste(
      validation_zero_event_stages,
      collapse = ", "
    )
  )
}


# ==============================================================================
# 14. BUILD EARLY/ADVANCED-STAGE COMPLETE-CASE DATA
# ==============================================================================

log_msg("")
log_msg("---- Building early/advanced-stage stability cohorts ----")

build_binary_stage_data <- function(
  meta,
  expression,
  expression_z,
  idx,
  id_var,
  time_var,
  event_var,
  cohort_name,
  analysis_role
) {
  d <- data.table(
    id =
      as.character(
        meta[[id_var]][idx]
      ),
    time =
      safe_num(
        meta[[time_var]][idx]
      ),
    event =
      as.integer(
        meta[[event_var]][idx]
      ),
    age_years =
      safe_num(
        meta$age_years[idx]
      ),
    sex =
      make_sex_factor(
        meta$sex[idx]
      ),
    original_stage =
      as.character(
        meta$stage_group[idx]
      ),
    stage_binary =
      make_binary_stage(
        meta$stage_group[idx]
      ),
    il17rb =
      as.numeric(
        expression[idx]
      ),
    il17rb_z =
      as.numeric(
        expression_z[idx]
      )
  )

  endpoint_n <- nrow(d)

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_binary) &
      is.finite(il17rb_z)
  ]

  if (nrow(d) == 0L) {
    fail(
      "No complete cases in binary-stage model for ",
      cohort_name,
      "."
    )
  }

  d[
    ,
    age10 :=
      (
        age_years -
          mean(age_years)
      ) / 10
  ]

  binary_counts <- d[
    ,
    .(
      n = .N,
      events = sum(
        event == 1L
      ),
      censored = sum(
        event == 0L
      ),
      event_fraction = mean(
        event == 1L
      ),
      zero_events =
        sum(
          event == 1L
        ) == 0L,
      zero_censored =
        sum(
          event == 0L
        ) == 0L
    ),
    by = stage_binary
  ]

  binary_counts[
    ,
    cohort := cohort_name
  ]

  accounting <- data.table(
    cohort = cohort_name,
    analysis_role = analysis_role,
    endpoint_eligible_n =
      endpoint_n,
    complete_case_n =
      nrow(d),
    excluded_missing_core_clinical =
      endpoint_n -
      nrow(d),
    events =
      sum(
        d$event == 1L
      ),
    censored =
      sum(
        d$event == 0L
      ),
    early_n =
      sum(
        d$stage_binary == "Early"
      ),
    early_events =
      sum(
        d$event == 1L &
          d$stage_binary == "Early"
      ),
    advanced_n =
      sum(
        d$stage_binary == "Advanced"
      ),
    advanced_events =
      sum(
        d$event == 1L &
          d$stage_binary == "Advanced"
      )
  )

  list(
    data = d,
    accounting = accounting,
    binary_counts = binary_counts
  )
}

binary_data <- list(
  GSE_Discovery = build_binary_stage_data(
    gse_meta,
    gse_il17rb,
    gse_disc_scale$z,
    gse_discovery_idx,
    "sample_id",
    "os_time_months",
    "os_event",
    "GSE_Discovery",
    "Primary development"
  ),
  GSE_Validation = build_binary_stage_data(
    gse_meta,
    gse_il17rb,
    gse_val_scale$z,
    gse_validation_idx,
    "sample_id",
    "os_time_months",
    "os_event",
    "GSE_Validation",
    "Predefined GSE validation subset"
  ),
  GSE_Pooled = build_binary_stage_data(
    gse_meta,
    gse_il17rb,
    gse_pool_scale$z,
    gse_pooled_idx,
    "sample_id",
    "os_time_months",
    "os_event",
    "GSE_Pooled",
    "Pooled GSE sensitivity"
  ),
  TCGA_COAD = build_binary_stage_data(
    tcga_meta,
    tcga_il17rb,
    tcga_scale$z,
    tcga_idx,
    "patient_id",
    "os_time_days",
    "os_event",
    "TCGA_COAD",
    "Independent external cohort"
  )
)

binary_accounting <- rbindlist(
  lapply(
    binary_data,
    `[[`,
    "accounting"
  ),
  fill = TRUE
)

binary_stage_events <- rbindlist(
  lapply(
    binary_data,
    `[[`,
    "binary_counts"
  ),
  fill = TRUE
)

write_dt(
  binary_accounting,
  file.path(
    TABLE_DIR,
    "14_binary_stage_cohort_accounting.csv"
  )
)

write_dt(
  binary_stage_events,
  file.path(
    TABLE_DIR,
    "15_binary_stage_OS_event_accounting.csv"
  )
)


# ==============================================================================
# 15. CORE BINARY-STAGE LINEAR IL17RB MODELS
# ==============================================================================

log_msg("")
log_msg("---- Fitting binary-stage clinical + IL17RB models ----")

fit_binary_linear_models <- function(
  d,
  cohort_name,
  analysis_role
) {
  fit_clinical <- coxph(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_binary,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control =
      coxph.control(
        iter.max = 50
      )
  )

  fit_augmented <- coxph(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_binary +
      il17rb_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control =
      coxph.control(
        iter.max = 50
      )
  )

  lr <- lrt_from_models(
    fit_clinical,
    fit_augmented
  )

  c0 <- model_cindex(
    fit_clinical
  )

  c1 <- model_cindex(
    fit_augmented
  )

  ss <- summary(
    fit_augmented
  )

  il_row <- which(
    rownames(
      ss$coefficients
    ) == "il17rb_z"
  )

  if (length(il_row) != 1L) {
    fail(
      "Could not identify IL17RB term in binary-stage model for ",
      cohort_name,
      "."
    )
  }

  stab_clin <- check_fit_stability(
    fit_clinical
  )

  stab_aug <- check_fit_stability(
    fit_augmented
  )

  result <- data.table(
    cohort = cohort_name,
    analysis_role = analysis_role,
    n = nrow(d),
    events =
      sum(
        d$event == 1L
      ),
    adjusted_il17rb_hr_per_1sd =
      ss$conf.int[
        il_row,
        "exp(coef)"
      ],
    ci_low =
      ss$conf.int[
        il_row,
        "lower .95"
      ],
    ci_high =
      ss$conf.int[
        il_row,
        "upper .95"
      ],
    wald_p =
      ss$coefficients[
        il_row,
        "Pr(>|z|)"
      ],
    clinical_model_df =
      model_df(
        fit_clinical
      ),
    augmented_model_df =
      model_df(
        fit_augmented
      ),
    events_per_augmented_model_df =
      sum(
        d$event == 1L
      ) /
      model_df(
        fit_augmented
      ),
    low_epv_lt10 =
      (
        sum(
          d$event == 1L
        ) /
          model_df(
            fit_augmented
          )
      ) < 10,
    incremental_lrt_chisq =
      lr$chisq,
    incremental_lrt_df =
      lr$df,
    incremental_lrt_p =
      lr$p,
    clinical_AIC =
      AIC(
        fit_clinical
      ),
    augmented_AIC =
      AIC(
        fit_augmented
      ),
    delta_AIC_augmented_minus_clinical =
      AIC(
        fit_augmented
      ) -
      AIC(
        fit_clinical
      ),
    clinical_cindex =
      c0["cindex"],
    augmented_cindex =
      c1["cindex"],
    delta_cindex_apparent =
      c1["cindex"] -
      c0["cindex"],
    clinical_all_coefficients_finite =
      stab_clin$all_coefficients_finite,
    clinical_all_standard_errors_finite =
      stab_clin$all_standard_errors_finite,
    clinical_suspicious_large_beta =
      stab_clin$suspicious_large_beta,
    clinical_suspicious_large_se =
      stab_clin$suspicious_large_se,
    augmented_all_coefficients_finite =
      stab_aug$all_coefficients_finite,
    augmented_all_standard_errors_finite =
      stab_aug$all_standard_errors_finite,
    augmented_suspicious_large_beta =
      stab_aug$suspicious_large_beta,
    augmented_suspicious_large_se =
      stab_aug$suspicious_large_se
  )

  list(
    clinical = fit_clinical,
    augmented = fit_augmented,
    result = result,
    coefficients = rbind(
      extract_cox_coefficients(
        fit_clinical,
        cohort_name,
        "Binary stage: clinical only",
        analysis_role
      ),
      extract_cox_coefficients(
        fit_augmented,
        cohort_name,
        "Binary stage: clinical + linear IL17RB",
        analysis_role
      ),
      fill = TRUE
    ),
    ph = extract_ph(
      fit_augmented,
      cohort_name,
      "Binary stage: clinical + linear IL17RB"
    )
  )
}

binary_fits <- list()

for (nm in names(
  binary_data
)) {
  binary_fits[[nm]] <-
    fit_binary_linear_models(
      binary_data[[nm]]$data,
      nm,
      binary_data[[nm]]$accounting$analysis_role
    )
}

binary_linear_results <- rbindlist(
  lapply(
    binary_fits,
    `[[`,
    "result"
  ),
  fill = TRUE
)

binary_coefficients <- rbindlist(
  lapply(
    binary_fits,
    `[[`,
    "coefficients"
  ),
  fill = TRUE
)

binary_ph <- rbindlist(
  lapply(
    binary_fits,
    `[[`,
    "ph"
  ),
  fill = TRUE
)

write_dt(
  binary_linear_results,
  file.path(
    TABLE_DIR,
    "16_binary_stage_adjusted_IL17RB_linear_models.csv"
  )
)

write_dt(
  binary_coefficients,
  file.path(
    TABLE_DIR,
    "17_binary_stage_model_coefficients.csv"
  )
)

write_dt(
  binary_ph,
  file.path(
    TABLE_DIR,
    "18_binary_stage_linear_PH_diagnostics.csv"
  )
)

binary_stability <- binary_linear_results[
  ,
  .(
    cohort,
    n,
    events,
    adjusted_il17rb_hr_per_1sd,
    ci_low,
    ci_high,
    wald_p,
    incremental_lrt_p,
    augmented_cindex,
    delta_cindex_apparent,
    low_epv_lt10,
    augmented_all_coefficients_finite,
    augmented_all_standard_errors_finite,
    augmented_suspicious_large_beta,
    augmented_suspicious_large_se
  )
]

binary_stability[
  ,
  model_numerically_stable :=
    augmented_all_coefficients_finite &
    augmented_all_standard_errors_finite &
    !augmented_suspicious_large_beta &
    !augmented_suspicious_large_se
]

write_dt(
  binary_stability,
  file.path(
    TABLE_DIR,
    "19_binary_stage_stability_key_results.csv"
  )
)


# ==============================================================================
# 16. GSE BINARY-STAGE TREATMENT-ADJUSTED SENSITIVITY
# ==============================================================================

log_msg("")
log_msg("---- GSE binary-stage treatment-adjusted sensitivity ----")

build_gse_binary_treatment_data <- function(
  idx,
  expression_z,
  cohort_name
) {
  d <- data.table(
    id =
      gse_meta$sample_id[idx],
    time =
      safe_num(
        gse_meta$os_time_months[idx]
      ),
    event =
      as.integer(
        gse_meta$os_event[idx]
      ),
    age_years =
      safe_num(
        gse_meta$age_years[idx]
      ),
    sex =
      make_sex_factor(
        gse_meta$sex[idx]
      ),
    stage_binary =
      make_binary_stage(
        gse_meta$stage_group[idx]
      ),
    chemo =
      make_chemo_factor(
        gse_meta$adjuvant_chemotherapy[idx]
      ),
    il17rb_z =
      as.numeric(
        expression_z[idx]
      )
  )

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_binary) &
      !is.na(chemo) &
      is.finite(il17rb_z)
  ]

  if (nrow(d) == 0L) {
    fail(
      "No complete cases in binary-stage treatment model for ",
      cohort_name,
      "."
    )
  }

  d[
    ,
    age10 :=
      (
        age_years -
          mean(age_years)
      ) / 10
  ]

  d
}

binary_treatment_data <- list(
  GSE_Discovery =
    build_gse_binary_treatment_data(
      gse_discovery_idx,
      gse_disc_scale$z,
      "GSE_Discovery"
    ),
  GSE_Validation =
    build_gse_binary_treatment_data(
      gse_validation_idx,
      gse_val_scale$z,
      "GSE_Validation"
    ),
  GSE_Pooled =
    build_gse_binary_treatment_data(
      gse_pooled_idx,
      gse_pool_scale$z,
      "GSE_Pooled"
    )
)

fit_binary_treatment_model <- function(
  d,
  cohort_name
) {
  m0 <- coxph(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_binary +
      chemo,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control =
      coxph.control(
        iter.max = 50
      )
  )

  m1 <- coxph(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_binary +
      chemo +
      il17rb_z,
    data = d,
    ties = "efron",
    x = TRUE,
    model = TRUE,
    control =
      coxph.control(
        iter.max = 50
      )
  )

  lr <- lrt_from_models(
    m0,
    m1
  )

  c0 <- model_cindex(m0)
  c1 <- model_cindex(m1)

  ss <- summary(m1)

  i <- which(
    rownames(
      ss$coefficients
    ) == "il17rb_z"
  )

  if (length(i) != 1L) {
    fail(
      "Could not identify IL17RB in binary-stage treatment model for ",
      cohort_name,
      "."
    )
  }

  stab <- check_fit_stability(
    m1
  )

  data.table(
    cohort = cohort_name,
    n = nrow(d),
    events =
      sum(
        d$event == 1L
      ),
    adjusted_il17rb_hr_per_1sd =
      ss$conf.int[
        i,
        "exp(coef)"
      ],
    ci_low =
      ss$conf.int[
        i,
        "lower .95"
      ],
    ci_high =
      ss$conf.int[
        i,
        "upper .95"
      ],
    wald_p =
      ss$coefficients[
        i,
        "Pr(>|z|)"
      ],
    incremental_lrt_p =
      lr$p,
    clinical_treatment_cindex =
      c0["cindex"],
    augmented_treatment_cindex =
      c1["cindex"],
    delta_cindex_apparent =
      c1["cindex"] -
      c0["cindex"],
    model_df =
      model_df(m1),
    events_per_model_df =
      sum(
        d$event == 1L
      ) /
      model_df(m1),
    low_epv_lt10 =
      (
        sum(
          d$event == 1L
        ) /
          model_df(m1)
      ) < 10,
    all_coefficients_finite =
      stab$all_coefficients_finite,
    all_standard_errors_finite =
      stab$all_standard_errors_finite,
    suspicious_large_beta =
      stab$suspicious_large_beta,
    suspicious_large_se =
      stab$suspicious_large_se,
    caution = paste(
      "Recorded adjuvant chemotherapy is observational;",
      "this sensitivity analysis does not establish treatment independence."
    )
  )
}

binary_treatment_results <- rbindlist(
  lapply(
    names(
      binary_treatment_data
    ),
    function(nm) {
      fit_binary_treatment_model(
        binary_treatment_data[[nm]],
        nm
      )
    }
  ),
  fill = TRUE
)

write_dt(
  binary_treatment_results,
  file.path(
    TABLE_DIR,
    "20_GSE_binary_stage_treatment_adjusted_IL17RB.csv"
  )
)


# ==============================================================================
# 17. TCGA BINARY-STAGE ADJUSTED SPLINE
# ==============================================================================

log_msg("")
log_msg("---- TCGA binary-stage adjusted spline analysis ----")

tcga_binary_d <-
  binary_data$TCGA_COAD$data

tcga_binary_clinical <-
  binary_fits$TCGA_COAD$clinical

tcga_binary_linear <-
  binary_fits$TCGA_COAD$augmented

tcga_binary_basis <- splines::ns(
  tcga_binary_d$il17rb_z,
  df = TCGA_SPLINE_DF
)

tcga_binary_basis_mat <-
  as.matrix(
    tcga_binary_basis
  )

colnames(
  tcga_binary_basis_mat
) <- paste0(
  "il17rb_ns",
  seq_len(
    ncol(
      tcga_binary_basis_mat
    )
  )
)

tcga_binary_spline_data <- cbind(
  copy(
    tcga_binary_d
  ),
  as.data.table(
    tcga_binary_basis_mat
  )
)

tcga_binary_spline_formula <-
  as.formula(
    paste0(
      "Surv(time, event) ~ age10 + sex + stage_binary + ",
      paste(
        colnames(
          tcga_binary_basis_mat
        ),
        collapse = " + "
      )
    )
  )

tcga_binary_spline <- coxph(
  tcga_binary_spline_formula,
  data = tcga_binary_spline_data,
  ties = "efron",
  x = TRUE,
  model = TRUE,
  control =
    coxph.control(
      iter.max = 50
    )
)

tcga_binary_lr_global <-
  lrt_from_models(
    tcga_binary_clinical,
    tcga_binary_spline
  )

tcga_binary_lr_nonlin <-
  lrt_from_models(
    tcga_binary_linear,
    tcga_binary_spline
  )

tcga_binary_c_clin <-
  model_cindex(
    tcga_binary_clinical
  )

tcga_binary_c_lin <-
  model_cindex(
    tcga_binary_linear
  )

tcga_binary_c_spl <-
  model_cindex(
    tcga_binary_spline
  )

tcga_binary_stab <-
  check_fit_stability(
    tcga_binary_spline
  )

tcga_binary_spline_result <- data.table(
  cohort = "TCGA_COAD",
  n =
    nrow(
      tcga_binary_d
    ),
  events =
    sum(
      tcga_binary_d$event == 1L
    ),
  adjustment =
    "age + sex + early/advanced stage",
  spline_df =
    TCGA_SPLINE_DF,
  spline_vs_clinical_global_p =
    tcga_binary_lr_global$p,
  spline_vs_linear_nonlinearity_p =
    tcga_binary_lr_nonlin$p,
  clinical_AIC =
    AIC(
      tcga_binary_clinical
    ),
  linear_AIC =
    AIC(
      tcga_binary_linear
    ),
  spline_AIC =
    AIC(
      tcga_binary_spline
    ),
  clinical_cindex =
    tcga_binary_c_clin["cindex"],
  linear_cindex =
    tcga_binary_c_lin["cindex"],
  spline_cindex =
    tcga_binary_c_spl["cindex"],
  delta_cindex_spline_vs_clinical =
    tcga_binary_c_spl["cindex"] -
    tcga_binary_c_clin["cindex"],
  delta_cindex_spline_vs_linear =
    tcga_binary_c_spl["cindex"] -
    tcga_binary_c_lin["cindex"],
  spline_model_df =
    model_df(
      tcga_binary_spline
    ),
  events_per_spline_model_df =
    sum(
      tcga_binary_d$event == 1L
    ) /
    model_df(
      tcga_binary_spline
    ),
  low_epv_lt10 =
    (
      sum(
        tcga_binary_d$event == 1L
      ) /
        model_df(
          tcga_binary_spline
        )
    ) < 10,
  all_coefficients_finite =
    tcga_binary_stab$all_coefficients_finite,
  all_standard_errors_finite =
    tcga_binary_stab$all_standard_errors_finite,
  suspicious_large_beta =
    tcga_binary_stab$suspicious_large_beta,
  suspicious_large_se =
    tcga_binary_stab$suspicious_large_se
)

write_dt(
  tcga_binary_spline_result,
  file.path(
    TABLE_DIR,
    "21_TCGA_binary_stage_adjusted_spline_tests.csv"
  )
)

tcga_binary_spline_ph <-
  extract_ph(
    tcga_binary_spline,
    "TCGA_COAD",
    "Binary stage: clinical + spline IL17RB"
  )

write_dt(
  tcga_binary_spline_ph,
  file.path(
    TABLE_DIR,
    "22_TCGA_binary_stage_adjusted_spline_PH.csv"
  )
)


# ==============================================================================
# 18. TCGA BINARY-STAGE SPLINE CURVE AND PERCENTILE HRS
# ==============================================================================

tcga_binary_spline_coef_names <- grep(
  "^il17rb_ns",
  names(
    coef(
      tcga_binary_spline
    )
  ),
  value = TRUE
)

if (
  length(
    tcga_binary_spline_coef_names
  ) != TCGA_SPLINE_DF
) {
  fail(
    "Could not identify all TCGA binary-stage spline coefficients."
  )
}

tcga_binary_beta_spline <-
  coef(
    tcga_binary_spline
  )[
    tcga_binary_spline_coef_names
  ]

tcga_binary_V_spline <-
  vcov(
    tcga_binary_spline
  )[
    tcga_binary_spline_coef_names,
    tcga_binary_spline_coef_names,
    drop = FALSE
  ]

tcga_binary_grid_z <- seq(
  quantile(
    tcga_binary_d$il17rb_z,
    0.01,
    na.rm = TRUE
  ),
  quantile(
    tcga_binary_d$il17rb_z,
    0.99,
    na.rm = TRUE
  ),
  length.out = 300
)

tcga_binary_ref_z <-
  median(
    tcga_binary_d$il17rb_z
  )

tcga_binary_ref_raw <-
  median(
    tcga_binary_d$il17rb
  )

tcga_binary_basis_grid <- predict(
  tcga_binary_basis,
  newx = tcga_binary_grid_z
)

tcga_binary_basis_ref <-
  as.numeric(
    predict(
      tcga_binary_basis,
      newx = tcga_binary_ref_z
    )
  )

tcga_binary_xdiff <- sweep(
  as.matrix(
    tcga_binary_basis_grid
  ),
  2,
  tcga_binary_basis_ref,
  FUN = "-"
)

tcga_binary_log_hr <-
  as.numeric(
    tcga_binary_xdiff %*%
      tcga_binary_beta_spline
  )

tcga_binary_se_log_hr <- sqrt(
  rowSums(
    (
      tcga_binary_xdiff %*%
        tcga_binary_V_spline
    ) *
      tcga_binary_xdiff
  )
)

tcga_binary_curve <- data.table(
  il17rb_z =
    tcga_binary_grid_z,
  il17rb_log2_tpm1 =
    tcga_binary_grid_z *
      tcga_scale$sd +
      tcga_scale$mean,
  adjusted_hr_relative_to_median =
    exp(
      tcga_binary_log_hr
    ),
  ci_low =
    exp(
      tcga_binary_log_hr -
        1.96 *
        tcga_binary_se_log_hr
    ),
  ci_high =
    exp(
      tcga_binary_log_hr +
        1.96 *
        tcga_binary_se_log_hr
    )
)

write_dt(
  tcga_binary_curve,
  file.path(
    TABLE_DIR,
    "23_TCGA_binary_stage_adjusted_spline_curve.csv"
  )
)

tcga_binary_pct_probs <- c(
  0.10,
  0.25,
  0.50,
  0.75,
  0.90
)

tcga_binary_pct_z <-
  as.numeric(
    quantile(
      tcga_binary_d$il17rb_z,
      probs =
        tcga_binary_pct_probs,
      na.rm = TRUE,
      names = FALSE
    )
  )

tcga_binary_pct_basis <- predict(
  tcga_binary_basis,
  newx = tcga_binary_pct_z
)

tcga_binary_pct_diff <- sweep(
  as.matrix(
    tcga_binary_pct_basis
  ),
  2,
  tcga_binary_basis_ref,
  FUN = "-"
)

tcga_binary_pct_log_hr <-
  as.numeric(
    tcga_binary_pct_diff %*%
      tcga_binary_beta_spline
  )

tcga_binary_pct_se <- sqrt(
  rowSums(
    (
      tcga_binary_pct_diff %*%
        tcga_binary_V_spline
    ) *
      tcga_binary_pct_diff
  )
)

tcga_binary_pct_table <- data.table(
  percentile =
    paste0(
      as.integer(
        tcga_binary_pct_probs *
          100
      ),
      "th"
    ),
  il17rb_z =
    tcga_binary_pct_z,
  il17rb_log2_tpm1 =
    tcga_binary_pct_z *
      tcga_scale$sd +
      tcga_scale$mean,
  adjusted_hr_relative_to_median =
    exp(
      tcga_binary_pct_log_hr
    ),
  ci_low =
    exp(
      tcga_binary_pct_log_hr -
        1.96 *
        tcga_binary_pct_se
    ),
  ci_high =
    exp(
      tcga_binary_pct_log_hr +
        1.96 *
        tcga_binary_pct_se
    ),
  adjustment =
    "age + sex + early/advanced stage"
)

write_dt(
  tcga_binary_pct_table,
  file.path(
    TABLE_DIR,
    "24_TCGA_binary_stage_adjusted_spline_percentile_HRs.csv"
  )
)


# ==============================================================================
# 19. FINAL COLOUR FIGURES
# ==============================================================================

log_msg("")
log_msg("---- Creating final colour figures ----")

# 19.1 Binary-stage adjusted forest
binary_forest_dt <- copy(
  binary_linear_results
)

binary_forest_dt[
  ,
  cohort_plot := factor(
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
        "TCGA-COAD"
      )
    )
  )
]

p_binary_forest <- ggplot(
  binary_forest_dt,
  aes(
    x =
      adjusted_il17rb_hr_per_1sd,
    y =
      cohort_plot,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      xmin = ci_low,
      xmax = ci_high
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.8
  ) +
  geom_point(
    size = 3.4
  ) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x =
      "Adjusted hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    title =
      "Stage-stability adjusted IL17RB associations",
    subtitle =
      "Age + sex + early (0/I/II) versus advanced (III/IV) stage"
  ) +
  theme_publication()

binary_forest_path <- save_plot_png(
  p_binary_forest,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_binary_stage_adjusted_OS_forest"
  ),
  width = 8.1,
  height = 5.1
)

# 19.2 TCGA binary-stage adjusted spline
p_tcga_binary_spline <- ggplot(
  tcga_binary_curve,
  aes(
    x = il17rb_log2_tpm1,
    y =
      adjusted_hr_relative_to_median
  )
) +
  geom_ribbon(
    aes(
      ymin = ci_low,
      ymax = ci_high
    ),
    fill = COL_BINARY,
    alpha = 0.15
  ) +
  geom_line(
    linewidth = 1.1,
    colour = COL_BINARY
  ) +
  geom_hline(
    yintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_vline(
    xintercept =
      tcga_binary_ref_raw,
    linetype = 3,
    colour = COL_GREY
  ) +
  geom_rug(
    data =
      tcga_binary_d,
    aes(
      x = il17rb,
      y = NULL
    ),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.16,
    colour = COL_BINARY
  ) +
  scale_y_log10() +
  labs(
    x =
      "IL17RB expression, log2(TPM + 1)",
    y =
      "Adjusted hazard ratio relative to median IL17RB",
    title =
      "TCGA-COAD: binary-stage spline sensitivity",
    subtitle = paste0(
      "Global IL17RB P=",
      fmt_p(
        tcga_binary_spline_result$
          spline_vs_clinical_global_p
      ),
      "; non-linearity P=",
      fmt_p(
        tcga_binary_spline_result$
          spline_vs_linear_nonlinearity_p
      )
    )
  ) +
  theme_publication()

tcga_binary_spline_path <-
  save_plot_png(
    p_tcga_binary_spline,
    file.path(
      INDIVIDUAL_FIG_DIR,
      "TCGA_IL17RB_binary_stage_adjusted_spline_OS"
    ),
    width = 8.1,
    height = 5.8
  )

# 19.3 Final reporting forest:
#      Validation uses stable binary-stage estimate; other primary rows use
#      detailed stage. This is explicitly encoded in the plot text.
reporting_forest <- rbind(
  core_results[
    cohort %in% c(
      "GSE_Discovery",
      "GSE_Pooled",
      "TCGA_COAD"
    ),
    .(
      cohort,
      n,
      events,
      hr =
        adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      p =
        wald_p,
      stage_model =
        "Detailed stage"
    )
  ],
  binary_linear_results[
    cohort ==
      "GSE_Validation",
    .(
      cohort,
      n,
      events,
      hr =
        adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      p =
        wald_p,
      stage_model =
        "Early/advanced stability model"
    )
  ],
  fill = TRUE
)

reporting_forest[
  ,
  cohort_plot := factor(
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
        "GSE predefined validation*",
        "GSE pooled sensitivity",
        "TCGA-COAD independent cohort"
      )
    )
  )
]

p_reporting_forest <- ggplot(
  reporting_forest,
  aes(
    x = hr,
    y = cohort_plot,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      xmin = ci_low,
      xmax = ci_high
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.85
  ) +
  geom_point(
    size = 3.6
  ) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x =
      "Adjusted hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    title =
      "Clinically adjusted IL17RB–overall survival associations",
    subtitle =
      "*Validation uses the stable early/advanced-stage sensitivity because Stage I had zero deaths"
  ) +
  theme_publication()

reporting_forest_path <-
  save_plot_png(
    p_reporting_forest,
    file.path(
      INDIVIDUAL_FIG_DIR,
      "IL17RB_final_reporting_adjusted_OS_forest"
    ),
    width = 8.4,
    height = 5.3
  )

# 19.4 Detailed-versus-binary stage comparison
stage_compare <- rbind(
  core_results[
    ,
    .(
      cohort,
      hr =
        adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      p = wald_p,
      parameterisation =
        "Detailed stage"
    )
  ],
  binary_linear_results[
    ,
    .(
      cohort,
      hr =
        adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      p = wald_p,
      parameterisation =
        "Early/advanced stage"
    )
  ],
  fill = TRUE
)

stage_compare[
  ,
  cohort_plot := factor(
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
        "TCGA-COAD"
      )
    )
  )
]

stage_compare[
  ,
  parameterisation := factor(
    parameterisation,
    levels = c(
      "Detailed stage",
      "Early/advanced stage"
    )
  )
]

pd <- position_dodge(
  width = 0.48
)

p_stage_compare <- ggplot(
  stage_compare,
  aes(
    x = hr,
    y = cohort_plot,
    colour = parameterisation,
    shape = parameterisation
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      xmin = ci_low,
      xmax = ci_high
    ),
    orientation = "y",
    width = 0.17,
    position = pd,
    linewidth = 0.75
  ) +
  geom_point(
    position = pd,
    size = 3.3
  ) +
  scale_colour_manual(
    values = c(
      "Detailed stage" =
        COL_DETAILED,
      "Early/advanced stage" =
        COL_BINARY
    )
  ) +
  scale_x_log10() +
  labs(
    x =
      "Adjusted hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    colour =
      "Stage parameterisation",
    shape =
      "Stage parameterisation",
    title =
      "Sensitivity to pathological-stage parameterisation",
    subtitle =
      "Direction and magnitude are compared without replacing valid detailed-stage models"
  ) +
  theme_publication()

stage_compare_path <- save_plot_png(
  p_stage_compare,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "IL17RB_detailed_vs_binary_stage_comparison"
  ),
  width = 8.4,
  height = 5.5
)

# 19.5 Binary-stage treatment-adjusted forest
treatment_plot_dt <- copy(
  binary_treatment_results
)

treatment_plot_dt[
  ,
  cohort_plot := factor(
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

p_treatment <- ggplot(
  treatment_plot_dt,
  aes(
    x =
      adjusted_il17rb_hr_per_1sd,
    y =
      cohort_plot,
    colour = cohort
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      xmin = ci_low,
      xmax = ci_high
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.8
  ) +
  geom_point(
    size = 3.4
  ) +
  scale_colour_manual(
    values = COHORT_COLOURS,
    guide = "none"
  ) +
  scale_x_log10() +
  labs(
    x =
      "Adjusted hazard ratio per 1-SD increase in IL17RB",
    y = NULL,
    title =
      "Recorded-treatment-adjusted GSE39582 sensitivity",
    subtitle =
      "Age + sex + early/advanced stage + recorded adjuvant chemotherapy"
  ) +
  theme_publication()

treatment_plot_path <- save_plot_png(
  p_treatment,
  file.path(
    INDIVIDUAL_FIG_DIR,
    "GSE_IL17RB_binary_stage_treatment_adjusted_forest"
  ),
  width = 8.2,
  height = 4.9
)

# --------------------------------------------------------------------------
# 19.6 Final main composite
# --------------------------------------------------------------------------

p_main_03 <-
  (
    p_reporting_forest +
      p_tcga_spline_detailed
  ) /
  p_stage_compare +
  plot_layout(
    heights = c(
      1,
      0.92
    )
  ) +
  plot_annotation(
    title =
      "Clinical adjustment and stage-stability analysis of IL17RB",
    subtitle =
      "Detailed pathological stage is primary where stable; TCGA retains a nonlinear IL17RB specification",
    tag_levels = "A",
    theme = panel_annotation_theme
  )

main_composite_path <- save_plot_png(
  p_main_03,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Main_Figure_03_multivariable_clinical"
  ),
  width = 13.6,
  height = 10.3
)

# --------------------------------------------------------------------------
# 19.7 Supplementary stability/treatment composite
# --------------------------------------------------------------------------

p_supp_03 <-
  (
    p_detailed_forest +
      p_binary_forest
  ) /
  (
    p_treatment +
      p_tcga_binary_spline
  ) +
  plot_annotation(
    title =
      "Clinical-model stability and treatment-adjustment sensitivities",
    subtitle =
      "Treatment adjustment is observational and does not establish treatment independence",
    tag_levels = "A",
    theme = panel_annotation_theme
  )

supp_composite_path <- save_plot_png(
  p_supp_03,
  file.path(
    COMPOSITE_FIG_DIR,
    "Bulk_Supp_Figure_03_stage_treatment_sensitivity"
  ),
  width = 13.6,
  height = 10.3
)

published_main <- copy_public_figure(
  main_composite_path,
  PUBLIC_MAIN_FIG_DIR,
  "Bulk_Main_Figure_03_multivariable_clinical.png"
)

published_supp <- copy_public_figure(
  supp_composite_path,
  PUBLIC_SUPP_FIG_DIR,
  "Bulk_Supp_Figure_03_stage_treatment_sensitivity.png"
)


# ==============================================================================
# 20. FINAL REPORTING TABLE
# ==============================================================================

final_reporting_table <- rbind(
  core_results[
    cohort %in% c(
      "GSE_Discovery",
      "GSE_Pooled",
      "TCGA_COAD"
    ),
    .(
      cohort,
      reporting_model =
        "Detailed pathological stage",
      n,
      events,
      adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      wald_p,
      incremental_lrt_p,
      augmented_cindex,
      delta_cindex_apparent
    )
  ],
  binary_linear_results[
    cohort ==
      "GSE_Validation",
    .(
      cohort,
      reporting_model =
        "Early/advanced stage stability sensitivity",
      n,
      events,
      adjusted_il17rb_hr_per_1sd,
      ci_low,
      ci_high,
      wald_p,
      incremental_lrt_p,
      augmented_cindex,
      delta_cindex_apparent
    )
  ],
  fill = TRUE
)

final_reporting_table[
  ,
  cohort_order := match(
    cohort,
    c(
      "GSE_Discovery",
      "GSE_Validation",
      "GSE_Pooled",
      "TCGA_COAD"
    )
  )
]

setorder(
  final_reporting_table,
  cohort_order
)

final_reporting_table[
  ,
  cohort_order := NULL
]

write_dt(
  final_reporting_table,
  file.path(
    TABLE_DIR,
    "25_FINAL_adjusted_IL17RB_reporting_results.csv"
  )
)


# ==============================================================================
# 21. EXPECTED-RESULT INTEGRITY CHECK
# ==============================================================================

expected_counts <- data.table(
  cohort = c(
    "GSE_Discovery",
    "GSE_Validation",
    "GSE_Pooled",
    "TCGA_COAD"
  ),
  detailed_n_expected = c(
    442L,
    119L,
    561L,
    444L
  ),
  detailed_events_expected = c(
    149L,
    42L,
    191L,
    97L
  )
)

observed_counts <- core_results[
  ,
  .(
    cohort,
    detailed_n_observed = n,
    detailed_events_observed =
      events
  )
]

count_check <- merge(
  expected_counts,
  observed_counts,
  by = "cohort",
  all.x = TRUE
)

count_check[
  ,
  match :=
    detailed_n_expected ==
      detailed_n_observed &
    detailed_events_expected ==
      detailed_events_observed
]

write_dt(
  count_check,
  file.path(
    TABLE_DIR,
    "26_primary_multivariable_count_integrity_check.csv"
  )
)

if (any(!count_check$match)) {
  fail(
    "Primary multivariable cohort/event counts differ from the accepted analysis. ",
    "Inspect table 26 before proceeding."
  )
}


# ==============================================================================
# 22. ANALYSIS AND FIGURE MANIFESTS
# ==============================================================================

analysis_manifest <- data.table(
  parameter = c(
    "script_version",
    "primary_endpoint",
    "primary_clinical_covariates",
    "age_parameterisation",
    "primary_stage_parameterisation",
    "stage_stability_parameterisation",
    "validation_stage_issue",
    "sex_parameterisation",
    "IL17RB_primary_scale",
    "GSE_primary_IL17RB_form",
    "TCGA_reported_IL17RB_forms",
    "TCGA_spline_df",
    "GSE_treatment_sensitivity",
    "treatment_independence_claim",
    "cross_cohort_batch_correction",
    "molecular_adjustment",
    "nomogram_or_DCA",
    "C_index_status",
    "figure_format",
    "figure_dpi"
  ),
  value = c(
    SCRIPT_VERSION,
    "Overall survival",
    "age_years + sex + pathological stage",
    "Continuous; HR per 10-year increase; centred within model sample",
    "Detailed categorical harmonised stage; Stage I reference where available",
    "Early = 0/I/II; Advanced = III/IV",
    "Stage I has zero OS events in the predefined GSE Validation subset; detailed-stage coefficients are unstable there",
    "Female reference; Male comparison",
    "Cohort-specific 1-SD increase based on each OS-eligible endpoint cohort",
    "Continuous linear",
    "Linear and natural cubic spline",
    as.character(TCGA_SPLINE_DF),
    "age + sex + stage + recorded adjuvant chemotherapy + IL17RB",
    "No; treatment-adjusted analyses are observational robustness sensitivities only",
    "None",
    "No",
    "No",
    "Apparent Harrell C-index only; formal validation is performed in Script 05",
    "PNG only",
    as.character(FIG_DPI)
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
    "Bulk_Main_Figure_03_multivariable_clinical",
    "Bulk_Supp_Figure_03_stage_treatment_sensitivity"
  ),
  intended_role = c(
    "Main-paper candidate",
    "Supplementary candidate"
  ),
  path = c(
    published_main,
    published_supp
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
# 23. FINAL END-OF-RUN SUMMARY
# ==============================================================================

cohort_order <- c(
  "GSE_Discovery",
  "GSE_Validation",
  "GSE_Pooled",
  "TCGA_COAD"
)

summary_lines <- c(
  "============================================================",
  "FINAL SCRIPT 03 COMPLETE: MULTIVARIABLE CLINICAL ANALYSIS",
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
  "Primary detailed-stage adjusted linear IL17RB results:"
)

for (
  nm in cohort_order
) {
  rr <- core_results[
    cohort == nm
  ]

  summary_lines <- c(
    summary_lines,
    paste0(
      nm,
      ": N=",
      rr$n,
      ", events=",
      rr$events,
      ", HR/1SD=",
      format(
        round(
          rr$adjusted_il17rb_hr_per_1sd,
          3
        ),
        nsmall = 3
      ),
      " (95% CI ",
      format(
        round(
          rr$ci_low,
          3
        ),
        nsmall = 3
      ),
      "-",
      format(
        round(
          rr$ci_high,
          3
        ),
        nsmall = 3
      ),
      "), Wald P=",
      fmt_p(
        rr$wald_p
      ),
      ", incremental LRT P=",
      fmt_p(
        rr$incremental_lrt_p
      ),
      ", apparent delta C=",
      format(
        round(
          rr$delta_cindex_apparent,
          3
        ),
        nsmall = 3
      )
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "Binary-stage stability sensitivity:"
)

for (
  nm in cohort_order
) {
  rr <- binary_linear_results[
    cohort == nm
  ]

  stable <- binary_stability[
    cohort == nm,
    model_numerically_stable
  ]

  summary_lines <- c(
    summary_lines,
    paste0(
      nm,
      ": N=",
      rr$n,
      ", events=",
      rr$events,
      ", HR/1SD=",
      format(
        round(
          rr$adjusted_il17rb_hr_per_1sd,
          3
        ),
        nsmall = 3
      ),
      " (95% CI ",
      format(
        round(
          rr$ci_low,
          3
        ),
        nsmall = 3
      ),
      "-",
      format(
        round(
          rr$ci_high,
          3
        ),
        nsmall = 3
      ),
      "), Wald P=",
      fmt_p(
        rr$wald_p
      ),
      ", stable=",
      ifelse(
        stable,
        "YES",
        "NO"
      )
    )
  )
}

tcga_primary_spline <-
  spline_results[
    cohort == "TCGA_COAD"
  ]

summary_lines <- c(
  summary_lines,
  "",
  paste0(
    "GSE Validation original stage category/categories with ZERO OS events: ",
    if (
      length(
        validation_zero_event_stages
      ) > 0L
    ) {
      paste(
        validation_zero_event_stages,
        collapse = ", "
      )
    } else {
      "None"
    }
  ),
  "",
  "TCGA detailed-stage adjusted functional form:",
  paste0(
    "Spline vs clinical-only global IL17RB P=",
    fmt_p(
      tcga_primary_spline$
        spline_vs_clinical_global_p
    )
  ),
  paste0(
    "Spline vs linear non-linearity P=",
    fmt_p(
      tcga_primary_spline$
        spline_vs_linear_nonlinearity_p
    )
  ),
  paste0(
    "Clinical C-index=",
    format(
      round(
        tcga_primary_spline$
          clinical_cindex,
        3
      ),
      nsmall = 3
    ),
    "; linear+clinical=",
    format(
      round(
        tcga_primary_spline$
          linear_cindex,
        3
      ),
      nsmall = 3
    ),
    "; spline+clinical=",
    format(
      round(
        tcga_primary_spline$
          spline_cindex,
        3
      ),
      nsmall = 3
    )
  ),
  "",
  "TCGA binary-stage spline sensitivity:",
  paste0(
    "Global IL17RB P=",
    fmt_p(
      tcga_binary_spline_result$
        spline_vs_clinical_global_p
    ),
    "; non-linearity P=",
    fmt_p(
      tcga_binary_spline_result$
        spline_vs_linear_nonlinearity_p
    )
  ),
  "",
  "Analysis notes:",
  "- Detailed pathological stage remains the primary parameterisation where numerically stable.",
  "- The GSE Validation detailed-stage model is not used as the primary adjusted validation estimate because Stage I has zero observed deaths.",
  "- The stable Validation sensitivity groups stages as Early (0/I/II) versus Advanced (III/IV).",
  "- TCGA does not support a simple statistically significant adjusted linear IL17RB effect at the 0.05 level, but it supports an adjusted nonlinear IL17RB-OS relationship.",
  "- Recorded chemotherapy adjustment assesses robustness only and does not establish treatment independence.",
  "- Apparent C-index changes are descriptive; predictive validation is reserved for Script 05.",
  "- No molecular/genomic adjustment, nomogram, calibration, NRI or DCA was performed here.",
  "",
  "Key publication outputs:",
  "- public_assets/main_figures/Bulk_Main_Figure_03_multivariable_clinical.png",
  "- public_assets/supplementary_figures/Bulk_Supp_Figure_03_stage_treatment_sensitivity.png",
  "",
  "Script 03 outputs completed.",
  "============================================================"
)

writeLines(
  summary_lines,
  con = file.path(
    OUT_ROOT,
    "SCRIPT03_FINAL_SUMMARY.txt"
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
  "Script 03 finished successfully."
)
