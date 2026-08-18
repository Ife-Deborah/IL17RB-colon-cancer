#!/usr/bin/env Rscript

# ==============================================================================
# 05_IL17RB_model_validation_nomogram_final.R
#
# The GSE39582 Discovery model is developed once and transported unchanged
# to the predefined GSE39582 Validation subset. TCGA-COAD is used for
# external model-structure assessment and cross-platform discrimination
# sensitivity, not direct absolute-risk validation.
#
# Primary detailed-stage model:
#   Clinical:          age + sex + detailed pathological stage
#   Clinical+IL17RB:   age + sex + detailed pathological stage + IL17RB
#
# Validation metrics:
#   Harrell C-index, 3/5-year IPCW AUC, IPCW Brier score, calibration,
#   paired bootstrap incremental-performance CIs and IPCW DCA.
#
# Final nomogram:
#   age + sex + Early/Advanced stage + IL17RB
#   Early=0/I/II; Advanced=III/IV
#   3- and 5-year OS. The binary-stage display avoids the sparse Stage-0
#   graphical instability; it does not replace primary detailed-stage inference.
#
# Reproducibility:
#   All bootstrap analyses are regenerated fresh. No previous bootstrap output
#   is reused. No outcome-derived IL17RB cut-point and no NRI are used.
#
# Outputs:
#   outputs_05/tables/core_model_validation/
#   outputs_05/tables/incremental_bootstrap/
#   outputs_05/tables/nomogram/
#   outputs_05/tables/final_reporting/
#   outputs_05/figures/individual/core_model_validation/
#   outputs_05/figures/individual/nomogram/
#   outputs_05/figures/individual/final_reporting/
#   outputs_05/logs/
#
# Figures are saved as 600-dpi PNG files with individual panels retained.
# ==============================================================================


# ==============================================================================
# 0. SETTINGS
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

GSE_RDS <- file.path(PROJECT_ROOT, "harmonized_data", "GSE39582_clean_harmonized.rds")
TCGA_RDS <- file.path(PROJECT_ROOT, "harmonized_data", "TCGA_COAD_clean_harmonized.rds")
FREEZE_MANIFEST <- file.path(PROJECT_ROOT, "harmonized_data", "bulk_dataset_freeze_manifest.csv")

FINAL_OUT_ROOT <- file.path(PROJECT_ROOT, "outputs_05")
TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "core_model_validation")
FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "core_model_validation")
LOG_DIR <- file.path(FINAL_OUT_ROOT, "logs", "core_model_validation")
FINAL_TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "final_reporting")
FINAL_FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "final_reporting")

PUBLIC_MAIN_FIG_DIR <- file.path(PROJECT_ROOT, "public_assets", "main_figures")
PUBLIC_SUPP_FIG_DIR <- file.path(PROJECT_ROOT, "public_assets", "supplementary_figures")

FINAL_SCRIPT_VERSION <- "05_IL17RB_model_validation_nomogram_final_v1.0"
SCRIPT_VERSION <- FINAL_SCRIPT_VERSION

BOOT_B <- 1000L
VALIDATION_BOOT_B <- 1000L
BOOT_SEED <- 20260811L
REUSE_EXISTING_BOOTSTRAP <- FALSE

GSE_HORIZONS_MONTHS <- c(36, 60)
TCGA_HORIZONS_DAYS <- c(round(3 * 365.25), round(5 * 365.25))
DCA_THRESHOLDS <- seq(0.05, 0.50, by = 0.01)
CALIBRATION_GROUPS <- 5L
FIG_DPI <- 600L

COL_CLINICAL <- "#0072B2"
COL_AUGMENTED <- "#D55E00"
COL_SPLINE <- "#009E73"
COL_BINARY <- "#CC79A7"
COL_GREY <- "#777777"
COL_BLACK <- "#222222"

MODEL_COLOURS <- c(
  "Clinical" = COL_CLINICAL,
  "Clinical + IL17RB" = COL_AUGMENTED,
  "Clinical + linear IL17RB" = COL_AUGMENTED,
  "Clinical + spline IL17RB" = COL_SPLINE,
  "Treat all" = COL_GREY,
  "Treat none" = COL_BLACK
)

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FINAL_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FINAL_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_MAIN_FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PUBLIC_SUPP_FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "05_core_model_validation_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)


# ==============================================================================
# 1. PACKAGES AND GENERIC HELPERS
# ==============================================================================

required_cran <- c(
  "data.table",
  "survival",
  "ggplot2",
  "rms",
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

still_missing <- required_cran[
  !required_cran %in% rownames(installed.packages())
]

if (length(still_missing) > 0L) {
  stop(
    "Required package(s) remain unavailable: ",
    paste(still_missing, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(rms)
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

save_plot_png <- function(p, base_path, width = 7.5, height = 5.5, dpi = FIG_DPI) {
  out <- paste0(base_path, ".png")
  ggsave(out, p, width = width, height = height, units = "in", dpi = dpi, bg = "white")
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


fmt_p <- function(p) {
  if (length(p) == 0L || is.na(p)) return("NA")

  if (p < 0.001) {
    return(format(p, scientific = TRUE, digits = 3))
  }

  format(round(p, 3), nsmall = 3)
}

make_sex_factor <- function(x) {
  z <- as.character(x)
  z[!z %in% c("Female", "Male")] <- NA_character_
  factor(z, levels = c("Female", "Male"))
}

# Fixed development-compatible levels.
# Stage I is the reference, matching Script 03.
make_stage_factor_fixed <- function(x) {
  z <- as.character(x)
  valid <- c("0", "I", "II", "III", "IV")

  z[
    is.na(z) |
      trimws(z) == "" |
      !z %in% valid
  ] <- NA_character_

  factor(
    z,
    levels = c("I", "II", "III", "IV", "0")
  )
}

make_binary_stage <- function(x) {
  z <- as.character(x)
  out <- rep(NA_character_, length(z))

  out[z %in% c("0", "I", "II")] <- "Early"
  out[z %in% c("III", "IV")] <- "Advanced"

  factor(
    out,
    levels = c("Early", "Advanced")
  )
}

model_df <- function(fit) attr(logLik(fit), "df")

lrt_from_models <- function(smaller, larger) {
  ll0 <- logLik(smaller)
  ll1 <- logLik(larger)

  chisq <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  df_diff <- attr(ll1, "df") - attr(ll0, "df")

  p <- if (df_diff > 0L) {
    pchisq(
      chisq,
      df = df_diff,
      lower.tail = FALSE
    )
  } else {
    NA_real_
  }

  list(
    chisq = chisq,
    df = df_diff,
    p = p
  )
}

extract_coefficients <- function(
  fit,
  model_name
) {
  # survival::coxph objects expose the familiar summary(fit)$coefficients /
  # $conf.int structure. rms::cph does not; summary(cph) is a different
  # object. Use coef() + vcov() generically so this works for both classes.
  beta <- as.numeric(coef(fit))
  term <- names(coef(fit))

  if (length(beta) == 0L) {
    return(data.table())
  }

  V <- tryCatch(
    as.matrix(vcov(fit)),
    error = function(e) NULL
  )

  if (
    is.null(V) ||
      nrow(V) != length(beta)
  ) {
    se <- rep(NA_real_, length(beta))
  } else {
    se <- sqrt(diag(V))
  }

  z <- beta / se
  p <- 2 * pnorm(
    abs(z),
    lower.tail = FALSE
  )

  data.table(
    model = model_name,
    term = term,
    beta = beta,
    se = se,
    z = z,
    p = p,
    hr = exp(beta),
    ci_low = exp(beta - 1.96 * se),
    ci_high = exp(beta + 1.96 * se)
  )
}


# ==============================================================================
# 2. SURVIVAL-PREDICTION METRIC HELPERS
# ==============================================================================

harrell_c <- function(
  time,
  event,
  marker
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L) &
    is.finite(marker)

  if (sum(good) < 5L || sum(event[good] == 1L) < 2L) {
    return(c(cindex = NA_real_, se = NA_real_))
  }

  d <- data.frame(
    time = time[good],
    event = event[good],
    marker = marker[good]
  )

  cc <- survival::concordance(
    Surv(time, event) ~ marker,
    data = d,
    reverse = TRUE,
    timewt = "n"
  )

  c(
    cindex = unname(cc$concordance),
    se = sqrt(unname(cc$var))
  )
}

get_baseline_hazard_at <- function(
  fit,
  horizon
) {
  bh <- survival::basehaz(
    fit,
    centered = FALSE
  )

  idx <- which(
    is.finite(bh$time) &
      bh$time <= horizon
  )

  if (length(idx) == 0L) {
    return(0)
  }

  bh$hazard[max(idx)]
}

predict_cox_risk <- function(
  fit,
  newdata,
  horizons
) {
  lp <- as.numeric(
    predict(
      fit,
      newdata = newdata,
      type = "lp",
      reference = "zero"
    )
  )

  out <- data.table(
    row_id = seq_len(nrow(newdata)),
    lp = lp
  )

  for (h in horizons) {
    h0 <- get_baseline_hazard_at(
      fit,
      h
    )

    surv <- exp(
      -h0 * exp(lp)
    )

    out[
      ,
      (paste0("risk_", h)) := 1 - surv
    ]
  }

  out
}

# Kaplan-Meier estimate of the censoring survival distribution G(t).
make_censoring_km <- function(
  time,
  event
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L)

  fit <- survival::survfit(
    Surv(
      time[good],
      1L - event[good]
    ) ~ 1
  )

  list(
    time = fit$time,
    surv = fit$surv
  )
}

eval_G <- function(
  km,
  t,
  left = FALSE
) {
  if (!is.finite(t)) return(NA_real_)

  idx <- if (left) {
    which(km$time < t)
  } else {
    which(km$time <= t)
  }

  if (length(idx) == 0L) return(1)

  g <- km$surv[max(idx)]

  if (!is.finite(g)) return(NA_real_)

  max(g, 1e-6)
}

ipcw_components <- function(
  time,
  event,
  horizon
) {
  km <- make_censoring_km(
    time,
    event
  )

  n <- length(time)

  case <- (
    is.finite(time) &
      event == 1L &
      time <= horizon
  )

  control <- (
    is.finite(time) &
      time > horizon
  )

  w_case <- rep(0, n)
  w_control <- rep(0, n)

  case_idx <- which(case)

  if (length(case_idx) > 0L) {
    w_case[case_idx] <- vapply(
      case_idx,
      function(i) {
        1 / eval_G(
          km,
          time[i],
          left = TRUE
        )
      },
      numeric(1)
    )
  }

  g_t <- eval_G(
    km,
    horizon,
    left = FALSE
  )

  control_idx <- which(control)

  if (length(control_idx) > 0L) {
    w_control[control_idx] <- 1 / g_t
  }

  list(
    case = case,
    control = control,
    w_case = w_case,
    w_control = w_control,
    G_horizon = g_t
  )
}

ipcw_brier <- function(
  time,
  event,
  risk,
  horizon
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L) &
    is.finite(risk)

  time <- time[good]
  event <- event[good]
  risk <- risk[good]

  comp <- ipcw_components(
    time,
    event,
    horizon
  )

  pred_surv <- 1 - risk

  term_case <- comp$w_case * (
    0 - pred_surv
  )^2

  term_control <- comp$w_control * (
    1 - pred_surv
  )^2

  mean(
    term_case + term_control
  )
}

ipcw_auc <- function(
  time,
  event,
  marker,
  horizon
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L) &
    is.finite(marker)

  time <- time[good]
  event <- event[good]
  marker <- marker[good]

  comp <- ipcw_components(
    time,
    event,
    horizon
  )

  case_idx <- which(comp$case)
  control_idx <- which(comp$control)

  if (
    length(case_idx) == 0L ||
      length(control_idx) == 0L
  ) {
    return(NA_real_)
  }

  mc <- marker[case_idx]
  mn <- marker[control_idx]

  wc <- comp$w_case[case_idx]
  wn <- comp$w_control[control_idx]

  cmp <- outer(
    mc,
    mn,
    FUN = "-"
  )

  score <- (cmp > 0) +
    0.5 * (cmp == 0)

  weights <- outer(
    wc,
    wn,
    FUN = "*"
  )

  den <- sum(weights)

  if (!is.finite(den) || den <= 0) {
    return(NA_real_)
  }

  sum(
    weights * score
  ) / den
}

calibration_slope <- function(
  time,
  event,
  lp
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L) &
    is.finite(lp)

  d <- data.frame(
    time = time[good],
    event = event[good],
    lp = lp[good]
  )

  if (
    nrow(d) < 10L ||
      sum(d$event == 1L) < 5L ||
      sd(d$lp) <= 0
  ) {
    return(
      c(
        slope = NA_real_,
        se = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        p = NA_real_
      )
    )
  }

  fit <- tryCatch(
    coxph(
      Surv(time, event) ~ lp,
      data = d,
      ties = "efron"
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(
      c(
        slope = NA_real_,
        se = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        p = NA_real_
      )
    )
  }

  ss <- summary(fit)

  beta <- ss$coefficients["lp", "coef"]
  se <- ss$coefficients["lp", "se(coef)"]
  p <- ss$coefficients["lp", "Pr(>|z|)"]

  c(
    slope = beta,
    se = se,
    ci_low = beta - 1.96 * se,
    ci_high = beta + 1.96 * se,
    p = p
  )
}

km_risk_at <- function(
  time,
  event,
  horizon
) {
  good <- is.finite(time) &
    event %in% c(0L, 1L)

  d <- data.frame(
    time = time[good],
    event = event[good]
  )

  if (nrow(d) == 0L) {
    return(
      c(
        risk = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_
      )
    )
  }

  sf <- survfit(
    Surv(time, event) ~ 1,
    data = d
  )

  ss <- summary(
    sf,
    times = horizon,
    extend = TRUE
  )

  if (length(ss$surv) == 0L) {
    return(
      c(
        risk = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_
      )
    )
  }

  c(
    risk = 1 - ss$surv[1],
    ci_low = 1 - ss$upper[1],
    ci_high = 1 - ss$lower[1]
  )
}

grouped_calibration <- function(
  d,
  risk,
  horizon,
  cohort,
  model_name,
  groups = CALIBRATION_GROUPS
) {
  good <- is.finite(d$time) &
    d$event %in% c(0L, 1L) &
    is.finite(risk)

  x <- copy(d[good])
  x[, pred_risk := risk[good]]

  if (nrow(x) < groups * 5L) {
    groups <- max(
      2L,
      floor(nrow(x) / 5L)
    )
  }

  # Rank-based grouping avoids duplicated quantile-cut problems.
  x[
    ,
    cal_group := pmin(
      groups,
      ceiling(
        frank(
          pred_risk,
          ties.method = "average"
        ) /
          .N *
          groups
      )
    )
  ]

  ans <- x[
    ,
    {
      obs <- km_risk_at(
        time,
        event,
        horizon
      )

      list(
        n = .N,
        events = sum(event == 1L),
        mean_predicted_risk = mean(pred_risk),
        median_predicted_risk = median(pred_risk),
        observed_risk = obs["risk"],
        observed_ci_low = obs["ci_low"],
        observed_ci_high = obs["ci_high"]
      )
    },
    by = cal_group
  ]

  ans[
    ,
    `:=`(
      cohort = cohort,
      model = model_name,
      horizon = horizon
    )
  ]

  setcolorder(
    ans,
    c(
      "cohort",
      "model",
      "horizon",
      "cal_group",
      "n",
      "events",
      "mean_predicted_risk",
      "median_predicted_risk",
      "observed_risk",
      "observed_ci_low",
      "observed_ci_high"
    )
  )

  ans
}

overall_calibration <- function(
  d,
  risk,
  horizon,
  cohort,
  model_name
) {
  obs <- km_risk_at(
    d$time,
    d$event,
    horizon
  )

  mean_pred <- mean(
    risk,
    na.rm = TRUE
  )

  data.table(
    cohort = cohort,
    model = model_name,
    horizon = horizon,
    n = nrow(d),
    events = sum(d$event == 1L),
    mean_predicted_risk = mean_pred,
    observed_KM_risk = obs["risk"],
    observed_ci_low = obs["ci_low"],
    observed_ci_high = obs["ci_high"],
    observed_minus_predicted =
      obs["risk"] - mean_pred,
    observed_to_expected_risk_ratio =
      ifelse(
        mean_pred > 0,
        obs["risk"] / mean_pred,
        NA_real_
      )
  )
}

ipcw_dca <- function(
  d,
  risk,
  horizon,
  thresholds,
  cohort,
  model_name
) {
  good <- is.finite(d$time) &
    d$event %in% c(0L, 1L) &
    is.finite(risk)

  time <- d$time[good]
  event <- d$event[good]
  pred <- risk[good]

  comp <- ipcw_components(
    time,
    event,
    horizon
  )

  n <- length(time)

  rows <- lapply(
    thresholds,
    function(pt) {
      pos <- pred >= pt

      tp <- sum(
        comp$w_case * pos
      ) / n

      fp <- sum(
        comp$w_control * pos
      ) / n

      nb <- tp -
        fp * pt / (1 - pt)

      data.table(
        cohort = cohort,
        model = model_name,
        horizon = horizon,
        threshold = pt,
        net_benefit = nb
      )
    }
  )

  rbindlist(rows)
}

ipcw_dca_reference <- function(
  d,
  horizon,
  thresholds,
  cohort
) {
  comp <- ipcw_components(
    d$time,
    d$event,
    horizon
  )

  n <- nrow(d)

  p_event <- sum(
    comp$w_case
  ) / n

  p_nonevent <- sum(
    comp$w_control
  ) / n

  treat_all <- data.table(
    cohort = cohort,
    model = "Treat all",
    horizon = horizon,
    threshold = thresholds,
    net_benefit =
      p_event -
      p_nonevent *
      thresholds / (1 - thresholds)
  )

  treat_none <- data.table(
    cohort = cohort,
    model = "Treat none",
    horizon = horizon,
    threshold = thresholds,
    net_benefit = 0
  )

  rbind(
    treat_all,
    treat_none
  )
}


# ==============================================================================
# 3. BOOTSTRAP HELPERS
# ==============================================================================

fit_cox_safe <- function(
  formula,
  data
) {
  tryCatch(
    suppressWarnings(
      coxph(
        formula,
        data = data,
        ties = "efron",
        x = TRUE,
        y = TRUE,
        model = TRUE,
        control = coxph.control(
          iter.max = 50
        )
      )
    ),
    error = function(e) NULL
  )
}

bootstrap_optimism_pair <- function(
  dev,
  formula_base,
  formula_aug,
  B = BOOT_B,
  seed = BOOT_SEED
) {
  set.seed(seed)

  fit_base_orig <- fit_cox_safe(
    formula_base,
    dev
  )

  fit_aug_orig <- fit_cox_safe(
    formula_aug,
    dev
  )

  if (
    is.null(fit_base_orig) ||
      is.null(fit_aug_orig)
  ) {
    fail("Original development model failed before bootstrap.")
  }

  lp_base_orig <- as.numeric(
    predict(
      fit_base_orig,
      newdata = dev,
      type = "lp",
      reference = "zero"
    )
  )

  lp_aug_orig <- as.numeric(
    predict(
      fit_aug_orig,
      newdata = dev,
      type = "lp",
      reference = "zero"
    )
  )

  c_base_orig <- harrell_c(
    dev$time,
    dev$event,
    lp_base_orig
  )["cindex"]

  c_aug_orig <- harrell_c(
    dev$time,
    dev$event,
    lp_aug_orig
  )["cindex"]

  delta_orig <- c_aug_orig - c_base_orig

  rows <- list()
  success <- 0L
  attempts <- 0L
  max_attempts <- B * 4L

  # Original development stage levels with at least one observation.
  required_stage <- levels(
    droplevels(dev$stage_group)
  )

  while (
    success < B &&
      attempts < max_attempts
  ) {
    attempts <- attempts + 1L

    idx <- sample(
      seq_len(nrow(dev)),
      size = nrow(dev),
      replace = TRUE
    )

    boot <- copy(dev[idx])

    # Rare Stage 0 can be absent in a bootstrap sample. Such a replicate
    # cannot estimate the exact prespecified detailed-stage model and is
    # therefore skipped rather than assigning an arbitrary coefficient.
    observed_stage <- levels(
      droplevels(boot$stage_group)
    )

    if (!all(required_stage %in% observed_stage)) {
      next
    }

    if (
      length(unique(boot$sex)) < 2L ||
        sum(boot$event == 1L) < 10L
    ) {
      next
    }

    fb <- fit_cox_safe(
      formula_base,
      boot
    )

    fa <- fit_cox_safe(
      formula_aug,
      boot
    )

    if (is.null(fb) || is.null(fa)) next

    lp_b_boot <- tryCatch(
      as.numeric(
        predict(
          fb,
          newdata = boot,
          type = "lp",
          reference = "zero"
        )
      ),
      error = function(e) NULL
    )

    lp_a_boot <- tryCatch(
      as.numeric(
        predict(
          fa,
          newdata = boot,
          type = "lp",
          reference = "zero"
        )
      ),
      error = function(e) NULL
    )

    lp_b_test <- tryCatch(
      as.numeric(
        predict(
          fb,
          newdata = dev,
          type = "lp",
          reference = "zero"
        )
      ),
      error = function(e) NULL
    )

    lp_a_test <- tryCatch(
      as.numeric(
        predict(
          fa,
          newdata = dev,
          type = "lp",
          reference = "zero"
        )
      ),
      error = function(e) NULL
    )

    if (
      is.null(lp_b_boot) ||
        is.null(lp_a_boot) ||
        is.null(lp_b_test) ||
        is.null(lp_a_test) ||
        any(!is.finite(lp_b_boot)) ||
        any(!is.finite(lp_a_boot)) ||
        any(!is.finite(lp_b_test)) ||
        any(!is.finite(lp_a_test))
    ) {
      next
    }

    cb_boot <- harrell_c(
      boot$time,
      boot$event,
      lp_b_boot
    )["cindex"]

    ca_boot <- harrell_c(
      boot$time,
      boot$event,
      lp_a_boot
    )["cindex"]

    cb_test <- harrell_c(
      dev$time,
      dev$event,
      lp_b_test
    )["cindex"]

    ca_test <- harrell_c(
      dev$time,
      dev$event,
      lp_a_test
    )["cindex"]

    if (
      any(!is.finite(c(
        cb_boot,
        ca_boot,
        cb_test,
        ca_test
      )))
    ) {
      next
    }

    slope_b_test <- calibration_slope(
      dev$time,
      dev$event,
      lp_b_test
    )["slope"]

    slope_a_test <- calibration_slope(
      dev$time,
      dev$event,
      lp_a_test
    )["slope"]

    success <- success + 1L

    rows[[success]] <- data.table(
      bootstrap = success,
      c_base_boot = cb_boot,
      c_aug_boot = ca_boot,
      delta_c_boot = ca_boot - cb_boot,
      c_base_test = cb_test,
      c_aug_test = ca_test,
      delta_c_test = ca_test - cb_test,
      optimism_base = cb_boot - cb_test,
      optimism_aug = ca_boot - ca_test,
      optimism_delta =
        (ca_boot - cb_boot) -
        (ca_test - cb_test),
      test_calibration_slope_base =
        slope_b_test,
      test_calibration_slope_aug =
        slope_a_test
    )
  }

  if (success < B) {
    warn_log(
      "Bootstrap obtained ",
      success,
      " successful replicates out of requested ",
      B,
      " after ",
      attempts,
      " attempts."
    )
  }

  reps <- rbindlist(
    rows,
    fill = TRUE
  )

  summary <- data.table(
    model = c(
      "Clinical",
      "Clinical + IL17RB",
      "Delta C-index"
    ),
    apparent = c(
      c_base_orig,
      c_aug_orig,
      delta_orig
    ),
    mean_optimism = c(
      mean(
        reps$optimism_base,
        na.rm = TRUE
      ),
      mean(
        reps$optimism_aug,
        na.rm = TRUE
      ),
      mean(
        reps$optimism_delta,
        na.rm = TRUE
      )
    )
  )

  summary[
    ,
    optimism_corrected :=
      apparent - mean_optimism
  ]

  slope_summary <- data.table(
    model = c(
      "Clinical",
      "Clinical + IL17RB"
    ),
    bootstrap_optimism_corrected_calibration_slope = c(
      mean(
        reps$test_calibration_slope_base,
        na.rm = TRUE
      ),
      mean(
        reps$test_calibration_slope_aug,
        na.rm = TRUE
      )
    ),
    percentile_ci_low = c(
      quantile(
        reps$test_calibration_slope_base,
        0.025,
        na.rm = TRUE
      ),
      quantile(
        reps$test_calibration_slope_aug,
        0.025,
        na.rm = TRUE
      )
    ),
    percentile_ci_high = c(
      quantile(
        reps$test_calibration_slope_base,
        0.975,
        na.rm = TRUE
      ),
      quantile(
        reps$test_calibration_slope_aug,
        0.975,
        na.rm = TRUE
      )
    )
  )

  list(
    repetitions = reps,
    cindex_summary = summary,
    slope_summary = slope_summary,
    successful_replicates = success,
    attempted_replicates = attempts
  )
}

bootstrap_fixed_prediction_metrics <- function(
  d,
  pred_dt,
  horizons,
  B = VALIDATION_BOOT_B,
  seed = BOOT_SEED + 1L,
  cohort_name
) {
  if (nrow(d) != nrow(pred_dt)) {
    fail("Bootstrap metric input row mismatch.")
  }

  x <- cbind(
    copy(d),
    copy(pred_dt)
  )

  set.seed(seed)

  models <- c(
    "Clinical",
    "Clinical + IL17RB"
  )

  rows <- list()
  counter <- 0L

  for (b in seq_len(B)) {
    idx <- sample(
      seq_len(nrow(x)),
      nrow(x),
      replace = TRUE
    )

    z <- x[idx]

    if (sum(z$event == 1L) < 5L) next

    for (model_name in models) {
      lp_col <- if (
        model_name == "Clinical"
      ) {
        "lp_clinical"
      } else {
        "lp_augmented"
      }

      counter <- counter + 1L

      rr <- data.table(
        bootstrap = b,
        cohort = cohort_name,
        model = model_name,
        cindex = harrell_c(
          z$time,
          z$event,
          z[[lp_col]]
        )["cindex"]
      )

      for (h in horizons) {
        risk_col <- if (
          model_name == "Clinical"
        ) {
          paste0("risk_clinical_", h)
        } else {
          paste0("risk_augmented_", h)
        }

        rr[
          ,
          (paste0("auc_", h)) :=
            ipcw_auc(
              z$time,
              z$event,
              z[[lp_col]],
              h
            )
        ]

        rr[
          ,
          (paste0("brier_", h)) :=
            ipcw_brier(
              z$time,
              z$event,
              z[[risk_col]],
              h
            )
        ]
      }

      rows[[counter]] <- rr
    }
  }

  reps <- rbindlist(
    rows,
    fill = TRUE
  )

  metric_cols <- setdiff(
    names(reps),
    c(
      "bootstrap",
      "cohort",
      "model"
    )
  )

  summary <- rbindlist(
    lapply(
      metric_cols,
      function(m) {
        reps[
          ,
          .(
            estimate_bootstrap_mean =
              mean(
                get(m),
                na.rm = TRUE
              ),
            ci_low =
              quantile(
                get(m),
                0.025,
                na.rm = TRUE
              ),
            ci_high =
              quantile(
                get(m),
                0.975,
                na.rm = TRUE
              )
          ),
          by = .(
            cohort,
            model
          )
        ][
          ,
          metric := m
        ]
      }
    ),
    fill = TRUE
  )

  setcolorder(
    summary,
    c(
      "cohort",
      "model",
      "metric",
      "estimate_bootstrap_mean",
      "ci_low",
      "ci_high"
    )
  )

  list(
    repetitions = reps,
    summary = summary
  )
}


# ==============================================================================
# 4. VERIFY FROZEN INPUTS
# ==============================================================================

log_msg("============================================================")
log_msg("IL17RB CLINICAL MODEL / NOMOGRAM / VALIDATION")
log_msg("============================================================")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("Script version: ", SCRIPT_VERSION)

for (f in c(
  GSE_RDS,
  TCGA_RDS,
  FREEZE_MANIFEST
)) {
  if (!file.exists(f)) {
    fail("Required frozen input not found: ", f)
  }
}

freeze_manifest <- fread(
  FREEZE_MANIFEST
)

if ("portable_freeze" %in% names(freeze_manifest) && any(freeze_manifest$portable_freeze %in% FALSE)) {
  fail("Freeze manifest contains a non-portable frozen object. Rerun final Script 01.")
}


verify_md5 <- function(
  dataset_name,
  path
) {
  row <- freeze_manifest[
    dataset == dataset_name
  ]

  if (nrow(row) != 1L) {
    fail(
      "Expected one freeze-manifest row for ",
      dataset_name,
      "; found ",
      nrow(row),
      "."
    )
  }

  expected <- tolower(
    row$md5[1]
  )

  observed <- tolower(
    unname(
      tools::md5sum(path)
    )
  )

  data.table(
    dataset = dataset_name,
    file = basename(path),
    expected_md5 = expected,
    observed_md5 = observed,
    md5_match = identical(
      expected,
      observed
    )
  )
}

freeze_check <- rbind(
  verify_md5(
    "GSE39582",
    GSE_RDS
  ),
  verify_md5(
    "TCGA-COAD",
    TCGA_RDS
  )
)

write_dt(
  freeze_check,
  file.path(
    TABLE_DIR,
    "00_frozen_input_MD5_verification.csv"
  )
)

if (any(!freeze_check$md5_match)) {
  fail("Frozen input MD5 verification failed.")
}

gse <- readRDS(GSE_RDS)
tcga <- readRDS(TCGA_RDS)

if (
  is.null(gse$object_version) ||
    gse$object_version != "1.2-v3"
) {
  fail("Unexpected GSE object version.")
}

if (
  is.null(tcga$object_version) ||
    tcga$object_version != "1.2-v3"
) {
  fail("Unexpected TCGA object version.")
}

log_msg("Frozen GSE/TCGA MD5 verification: PASS")


# ==============================================================================
# 5. EXTRACT IL17RB AND DEFINE COHORTS
# ==============================================================================

gse_expr <- gse$gene_expression
gse_meta <- as.data.table(
  copy(gse$metadata)
)

tcga_expr <- tcga$log2_tpm1
tcga_meta <- as.data.table(
  copy(tcga$metadata)
)

tcga_il17_map <- as.data.table(
  copy(tcga$il17_mapping)
)

if (!"IL17RB" %in% rownames(gse_expr)) {
  fail("IL17RB is absent from GSE gene-expression matrix.")
}

tcga_il17rb_map <- tcga_il17_map[
  canonical_gene == "IL17RB"
]

if (nrow(tcga_il17rb_map) != 1L) {
  fail(
    "Expected one TCGA IL17RB mapping; found ",
    nrow(tcga_il17rb_map),
    "."
  )
}

tcga_il17rb_id <-
  tcga_il17rb_map$gene_id_versioned[1]

if (!tcga_il17rb_id %in% rownames(tcga_expr)) {
  fail("Mapped TCGA IL17RB row is absent.")
}

if (!identical(
  colnames(gse_expr),
  gse_meta$sample_id
)) {
  idx <- match(
    colnames(gse_expr),
    gse_meta$sample_id
  )

  if (anyNA(idx)) {
    fail("Could not align GSE metadata.")
  }

  gse_meta <- gse_meta[idx]
}

if (!identical(
  colnames(tcga_expr),
  tcga_meta$patient_id
)) {
  idx <- match(
    colnames(tcga_expr),
    tcga_meta$patient_id
  )

  if (anyNA(idx)) {
    fail("Could not align TCGA metadata.")
  }

  tcga_meta <- tcga_meta[idx]
}

gse_il17rb <- as.numeric(
  gse_expr["IL17RB", ]
)

tcga_il17rb <- as.numeric(
  tcga_expr[tcga_il17rb_id, ]
)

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

tcga_idx <- which(
  tcga_meta$os_eligible %in% TRUE
)

# Freeze development scaling BEFORE any modelling.
DISC_IL17RB_MEAN <- mean(
  gse_il17rb[gse_discovery_idx],
  na.rm = TRUE
)

DISC_IL17RB_SD <- sd(
  gse_il17rb[gse_discovery_idx],
  na.rm = TRUE
)

if (
  !is.finite(DISC_IL17RB_SD) ||
    DISC_IL17RB_SD <= 0
) {
  fail("Discovery IL17RB SD is zero/undefined.")
}


# ==============================================================================
# 6. BUILD PRIMARY DEVELOPMENT / VALIDATION DATA
# ==============================================================================

build_gse_data <- function(
  idx,
  cohort_name,
  use_discovery_scaling = TRUE,
  binary_stage = FALSE,
  discovery_age_mean = NULL
) {
  d <- data.table(
    id = as.character(
      gse_meta$sample_id[idx]
    ),
    time = safe_num(
      gse_meta$os_time_months[idx]
    ),
    event = as.integer(
      gse_meta$os_event[idx]
    ),
    age_years = safe_num(
      gse_meta$age_years[idx]
    ),
    sex = make_sex_factor(
      gse_meta$sex[idx]
    ),
    stage_group = make_stage_factor_fixed(
      gse_meta$stage_group[idx]
    ),
    stage_binary = make_binary_stage(
      gse_meta$stage_group[idx]
    ),
    il17rb = gse_il17rb[idx]
  )

  endpoint_n <- nrow(d)

  d[
    ,
    complete_primary := (
      is.finite(time) &
        time >= 0 &
        event %in% c(0L, 1L) &
        is.finite(age_years) &
        !is.na(sex) &
        if (binary_stage) {
          !is.na(stage_binary)
        } else {
          !is.na(stage_group)
        } &
        is.finite(il17rb)
    )
  ]

  d <- d[
    complete_primary == TRUE
  ]

  if (nrow(d) == 0L) {
    fail("No complete cases for ", cohort_name, ".")
  }

  if (is.null(discovery_age_mean)) {
    age_mean <- mean(
      d$age_years,
      na.rm = TRUE
    )
  } else {
    age_mean <- discovery_age_mean
  }

  d[
    ,
    age10 :=
      (age_years - age_mean) / 10
  ]

  if (use_discovery_scaling) {
    d[
      ,
      il17rb_z :=
        (
          il17rb - DISC_IL17RB_MEAN
        ) /
        DISC_IL17RB_SD
    ]
  } else {
    m <- mean(
      d$il17rb,
      na.rm = TRUE
    )

    s <- sd(
      d$il17rb,
      na.rm = TRUE
    )

    d[
      ,
      il17rb_z :=
        (il17rb - m) / s
    ]
  }

  attr(d, "endpoint_n") <- endpoint_n
  attr(d, "age_mean") <- age_mean

  d
}

disc <- build_gse_data(
  gse_discovery_idx,
  "GSE Discovery",
  use_discovery_scaling = TRUE,
  binary_stage = FALSE,
  discovery_age_mean = NULL
)

DISC_AGE_MEAN <- attr(
  disc,
  "age_mean"
)

val <- build_gse_data(
  gse_validation_idx,
  "GSE Validation",
  use_discovery_scaling = TRUE,
  binary_stage = FALSE,
  discovery_age_mean = DISC_AGE_MEAN
)

cohort_accounting <- data.table(
  cohort = c(
    "GSE Discovery",
    "GSE Validation"
  ),
  role = c(
    "Development + internal validation",
    "Predefined transported validation"
  ),
  endpoint_eligible_n = c(
    attr(disc, "endpoint_n"),
    attr(val, "endpoint_n")
  ),
  complete_case_n = c(
    nrow(disc),
    nrow(val)
  ),
  excluded_missing_baseline = c(
    attr(disc, "endpoint_n") -
      nrow(disc),
    attr(val, "endpoint_n") -
      nrow(val)
  ),
  events = c(
    sum(disc$event == 1L),
    sum(val$event == 1L)
  ),
  time_unit = "months"
)

write_dt(
  cohort_accounting,
  file.path(
    TABLE_DIR,
    "01_primary_model_cohort_accounting.csv"
  )
)

frozen_scaling <- data.table(
  parameter = c(
    "Discovery age mean, years",
    "Discovery IL17RB mean",
    "Discovery IL17RB SD",
    "GSE validation age centring",
    "GSE validation IL17RB scaling"
  ),
  value = c(
    DISC_AGE_MEAN,
    DISC_IL17RB_MEAN,
    DISC_IL17RB_SD,
    DISC_AGE_MEAN,
    DISC_IL17RB_SD
  ),
  note = c(
    "",
    "",
    "",
    "Frozen Discovery mean applied unchanged",
    "Frozen Discovery mean/SD applied unchanged"
  )
)

write_dt(
  frozen_scaling,
  file.path(
    TABLE_DIR,
    "02_frozen_development_scaling.csv"
  )
)


# ==============================================================================
# 7. FIT PRIMARY DISCOVERY MODELS
# ==============================================================================

log_msg("")
log_msg("---- Fitting primary GSE Discovery models ----")

FORMULA_CLINICAL <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_group

FORMULA_AUGMENTED <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_group +
  il17rb_z

fit_clinical <- fit_cox_safe(
  FORMULA_CLINICAL,
  disc
)

fit_augmented <- fit_cox_safe(
  FORMULA_AUGMENTED,
  disc
)

if (
  is.null(fit_clinical) ||
    is.null(fit_augmented)
) {
  fail("Primary Discovery model fitting failed.")
}

coef_table <- rbind(
  extract_coefficients(
    fit_clinical,
    "Clinical"
  ),
  extract_coefficients(
    fit_augmented,
    "Clinical + IL17RB"
  )
)

write_dt(
  coef_table,
  file.path(
    TABLE_DIR,
    "03_GSE_Discovery_model_coefficients.csv"
  )
)

lrt <- lrt_from_models(
  fit_clinical,
  fit_augmented
)

disc_pred_clin <- predict_cox_risk(
  fit_clinical,
  disc,
  GSE_HORIZONS_MONTHS
)

disc_pred_aug <- predict_cox_risk(
  fit_augmented,
  disc,
  GSE_HORIZONS_MONTHS
)

val_pred_clin <- predict_cox_risk(
  fit_clinical,
  val,
  GSE_HORIZONS_MONTHS
)

val_pred_aug <- predict_cox_risk(
  fit_augmented,
  val,
  GSE_HORIZONS_MONTHS
)

prediction_table_disc <- data.table(
  id = disc$id,
  lp_clinical =
    disc_pred_clin$lp,
  lp_augmented =
    disc_pred_aug$lp
)

prediction_table_val <- data.table(
  id = val$id,
  lp_clinical =
    val_pred_clin$lp,
  lp_augmented =
    val_pred_aug$lp
)

for (h in GSE_HORIZONS_MONTHS) {
  prediction_table_disc[
    ,
    (paste0("risk_clinical_", h)) :=
      disc_pred_clin[[paste0("risk_", h)]]
  ]

  prediction_table_disc[
    ,
    (paste0("risk_augmented_", h)) :=
      disc_pred_aug[[paste0("risk_", h)]]
  ]

  prediction_table_val[
    ,
    (paste0("risk_clinical_", h)) :=
      val_pred_clin[[paste0("risk_", h)]]
  ]

  prediction_table_val[
    ,
    (paste0("risk_augmented_", h)) :=
      val_pred_aug[[paste0("risk_", h)]]
  ]
}

write_dt(
  prediction_table_disc,
  file.path(
    TABLE_DIR,
    "04_GSE_Discovery_model_predictions.csv"
  )
)

write_dt(
  prediction_table_val,
  file.path(
    TABLE_DIR,
    "05_GSE_Validation_frozen_model_predictions.csv"
  )
)


# ==============================================================================
# 8. APPARENT DEVELOPMENT PERFORMANCE + LRT
# ==============================================================================

calc_fixed_model_metrics <- function(
  d,
  pred_table,
  horizons,
  cohort_name
) {
  out <- list()
  counter <- 0L

  for (model_name in c(
    "Clinical",
    "Clinical + IL17RB"
  )) {
    lp_col <- if (
      model_name == "Clinical"
    ) {
      "lp_clinical"
    } else {
      "lp_augmented"
    }

    cobj <- harrell_c(
      d$time,
      d$event,
      pred_table[[lp_col]]
    )

    slope <- calibration_slope(
      d$time,
      d$event,
      pred_table[[lp_col]]
    )

    base_row <- data.table(
      cohort = cohort_name,
      model = model_name,
      n = nrow(d),
      events = sum(d$event == 1L),
      cindex = cobj["cindex"],
      cindex_se = cobj["se"],
      cindex_ci_low =
        cobj["cindex"] -
        1.96 * cobj["se"],
      cindex_ci_high =
        cobj["cindex"] +
        1.96 * cobj["se"],
      calibration_slope =
        slope["slope"],
      calibration_slope_ci_low =
        slope["ci_low"],
      calibration_slope_ci_high =
        slope["ci_high"]
    )

    for (h in horizons) {
      risk_col <- if (
        model_name == "Clinical"
      ) {
        paste0("risk_clinical_", h)
      } else {
        paste0("risk_augmented_", h)
      }

      base_row[
        ,
        (paste0("auc_", h)) :=
          ipcw_auc(
            d$time,
            d$event,
            pred_table[[lp_col]],
            h
          )
      ]

      base_row[
        ,
        (paste0("brier_", h)) :=
          ipcw_brier(
            d$time,
            d$event,
            pred_table[[risk_col]],
            h
          )
      ]
    }

    counter <- counter + 1L
    out[[counter]] <- base_row
  }

  ans <- rbindlist(
    out,
    fill = TRUE
  )

  c_clin <- ans[
    model == "Clinical",
    cindex
  ]

  c_aug <- ans[
    model == "Clinical + IL17RB",
    cindex
  ]

  ans[
    ,
    delta_cindex_vs_clinical :=
      fifelse(
        model == "Clinical + IL17RB",
        c_aug - c_clin,
        0
      )
  ]

  ans
}

disc_performance <- calc_fixed_model_metrics(
  disc,
  prediction_table_disc,
  GSE_HORIZONS_MONTHS,
  "GSE Discovery apparent"
)

val_performance <- calc_fixed_model_metrics(
  val,
  prediction_table_val,
  GSE_HORIZONS_MONTHS,
  "GSE Validation transported"
)

development_lrt <- data.table(
  comparison = "Clinical + IL17RB versus Clinical",
  n = nrow(disc),
  events = sum(disc$event == 1L),
  clinical_df = model_df(
    fit_clinical
  ),
  augmented_df = model_df(
    fit_augmented
  ),
  lrt_chisq = lrt$chisq,
  lrt_df = lrt$df,
  lrt_p = lrt$p,
  AIC_clinical = AIC(
    fit_clinical
  ),
  AIC_augmented = AIC(
    fit_augmented
  )
)

write_dt(
  development_lrt,
  file.path(
    TABLE_DIR,
    "06_GSE_Discovery_nested_model_LRT.csv"
  )
)

write_dt(
  disc_performance,
  file.path(
    TABLE_DIR,
    "07_GSE_Discovery_apparent_performance.csv"
  )
)

write_dt(
  val_performance,
  file.path(
    TABLE_DIR,
    "08_GSE_Validation_transported_performance.csv"
  )
)


# ==============================================================================
# 9. PAIRED BOOTSTRAP INTERNAL VALIDATION
# ==============================================================================

log_msg("")
log_msg(
  "---- Internal bootstrap validation: B=",
  BOOT_B,
  " ----"
)

boot09 <- file.path(
  TABLE_DIR,
  "09_internal_bootstrap_Cindex_optimism_correction.csv"
)

boot10 <- file.path(
  TABLE_DIR,
  "10_internal_bootstrap_calibration_slope.csv"
)

boot11 <- file.path(
  TABLE_DIR,
  "11_internal_bootstrap_repetitions.csv"
)

if (
  REUSE_EXISTING_BOOTSTRAP &&
    file.exists(boot09) &&
    file.exists(boot10) &&
    file.exists(boot11)
) {
  log_msg(
    "Reusing completed internal-bootstrap outputs from the previous run."
  )

  boot_internal <- list(
    cindex_summary = fread(boot09),
    slope_summary = fread(boot10),
    repetitions = fread(boot11)
  )
} else {
  boot_internal <- bootstrap_optimism_pair(
    disc,
    FORMULA_CLINICAL,
    FORMULA_AUGMENTED,
    B = BOOT_B,
    seed = BOOT_SEED
  )

  write_dt(
    boot_internal$cindex_summary,
    boot09
  )

  write_dt(
    boot_internal$slope_summary,
    boot10
  )

  write_dt(
    boot_internal$repetitions,
    boot11
  )
}


# ==============================================================================
# 10. PREDEFINED GSE VALIDATION BOOTSTRAP CIs
# ==============================================================================

log_msg("")
log_msg(
  "---- GSE Validation metric bootstrap: B=",
  VALIDATION_BOOT_B,
  " ----"
)

val_boot12 <- file.path(
  TABLE_DIR,
  "12_GSE_Validation_metric_bootstrap_CIs.csv"
)

if (
  REUSE_EXISTING_BOOTSTRAP &&
    file.exists(val_boot12)
) {
  log_msg(
    "Reusing completed GSE Validation bootstrap-CI output from the previous run."
  )

  val_boot <- list(
    summary = fread(val_boot12)
  )
} else {
  val_boot_input <- copy(
    prediction_table_val
  )

  val_boot <- bootstrap_fixed_prediction_metrics(
    d = val,
    pred_dt = val_boot_input,
    horizons = GSE_HORIZONS_MONTHS,
    B = VALIDATION_BOOT_B,
    seed = BOOT_SEED + 101L,
    cohort_name = "GSE Validation transported"
  )

  write_dt(
    val_boot$summary,
    val_boot12
  )
}


# ==============================================================================
# 11. CALIBRATION: DISCOVERY + TRANSPORTED VALIDATION
# ==============================================================================

log_msg("")
log_msg("---- Calibration analyses ----")

calibration_curve_rows <- list()
overall_calibration_rows <- list()
counter_curve <- 0L
counter_overall <- 0L

for (cohort_name in c(
  "GSE Discovery",
  "GSE Validation"
)) {
  if (cohort_name == "GSE Discovery") {
    dd <- disc
    pp <- prediction_table_disc
  } else {
    dd <- val
    pp <- prediction_table_val
  }

  for (model_name in c(
    "Clinical",
    "Clinical + IL17RB"
  )) {
    for (h in GSE_HORIZONS_MONTHS) {
      risk_col <- if (
        model_name == "Clinical"
      ) {
        paste0("risk_clinical_", h)
      } else {
        paste0("risk_augmented_", h)
      }

      counter_curve <- counter_curve + 1L

      calibration_curve_rows[[
        counter_curve
      ]] <- grouped_calibration(
        dd,
        pp[[risk_col]],
        h,
        cohort_name,
        model_name,
        groups = CALIBRATION_GROUPS
      )

      counter_overall <- counter_overall + 1L

      overall_calibration_rows[[
        counter_overall
      ]] <- overall_calibration(
        dd,
        pp[[risk_col]],
        h,
        cohort_name,
        model_name
      )
    }
  }
}

calibration_curve <- rbindlist(
  calibration_curve_rows,
  fill = TRUE
)

overall_calibration_table <- rbindlist(
  overall_calibration_rows,
  fill = TRUE
)

write_dt(
  calibration_curve,
  file.path(
    TABLE_DIR,
    "13_grouped_calibration_curve_data.csv"
  )
)

write_dt(
  overall_calibration_table,
  file.path(
    TABLE_DIR,
    "14_overall_absolute_calibration.csv"
  )
)

p_cal <- ggplot(
  calibration_curve,
  aes(
    x = mean_predicted_risk,
    y = observed_risk,
    colour = model,
    shape = model,
    linetype = model
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = 2,
    colour = COL_GREY
  ) +
  geom_errorbar(
    aes(
      ymin = observed_ci_low,
      ymax = observed_ci_high
    ),
    width = 0.015
  ) +
  geom_point(size = 3.0) +
  geom_line(
    aes(group = model),
    linewidth = 0.9
  ) +
  scale_colour_manual(values = MODEL_COLOURS) +
  facet_grid(
    cohort ~ horizon,
    labeller = labeller(
      horizon = c(
        `36` = "3-year OS",
        `60` = "5-year OS"
      )
    )
  ) +
  coord_equal() +
  labs(
    x = "Mean predicted mortality risk",
    y = "Observed KM mortality risk",
    colour = "Model",
    shape = "Model",
    linetype = "Model",
    title = "Calibration of the clinical and clinical + IL17RB models"
  ) +
  theme_publication()

save_plot_png(
  p_cal,
  file.path(
    FIG_DIR,
    "GSE_calibration_3y_5y"
  ),
  width = 9.5,
  height = 7.0
)


# ==============================================================================
# 12. DECISION-CURVE ANALYSIS
# ==============================================================================

log_msg("")
log_msg("---- IPCW decision-curve analysis ----")

dca_rows <- list()
dca_counter <- 0L

for (cohort_name in c(
  "GSE Discovery",
  "GSE Validation"
)) {
  if (cohort_name == "GSE Discovery") {
    dd <- disc
    pp <- prediction_table_disc
  } else {
    dd <- val
    pp <- prediction_table_val
  }

  for (h in GSE_HORIZONS_MONTHS) {
    for (model_name in c(
      "Clinical",
      "Clinical + IL17RB"
    )) {
      risk_col <- if (
        model_name == "Clinical"
      ) {
        paste0("risk_clinical_", h)
      } else {
        paste0("risk_augmented_", h)
      }

      dca_counter <- dca_counter + 1L

      dca_rows[[dca_counter]] <- ipcw_dca(
        dd,
        pp[[risk_col]],
        h,
        DCA_THRESHOLDS,
        cohort_name,
        model_name
      )
    }

    dca_counter <- dca_counter + 1L

    dca_rows[[dca_counter]] <- ipcw_dca_reference(
      dd,
      h,
      DCA_THRESHOLDS,
      cohort_name
    )
  }
}

dca_data <- rbindlist(
  dca_rows,
  fill = TRUE
)

write_dt(
  dca_data,
  file.path(
    TABLE_DIR,
    "15_IPCW_decision_curve_data.csv"
  )
)

p_dca <- ggplot(
  dca_data,
  aes(
    x = threshold,
    y = net_benefit,
    linetype = model,
    colour = model
  )
) +
  geom_line(linewidth = 0.95) +
  scale_colour_manual(values = MODEL_COLOURS) +
  facet_grid(
    cohort ~ horizon,
    labeller = labeller(
      horizon = c(
        `36` = "3-year OS",
        `60` = "5-year OS"
      )
    )
  ) +
  labs(
    x = "Risk threshold",
    y = "Net benefit",
    linetype = "Strategy",
    colour = "Strategy",
    title = "IPCW survival decision-curve analysis"
  ) +
  theme_publication()

save_plot_png(
  p_dca,
  file.path(
    FIG_DIR,
    "GSE_IPCW_decision_curves_3y_5y"
  ),
  width = 9.5,
  height = 7.0
)


# ==============================================================================
# 13. DETAILED-STAGE NOMOGRAM OMITTED FROM FINAL WORKFLOW
# ==============================================================================

log_msg("")
log_msg("---- Detailed-stage nomogram intentionally omitted ----")
log_msg(paste(
  "Stage 0 contains only four Discovery patients and one death;",
  "the detailed-stage graphical point allocation is unstable.",
  "Primary detailed-stage inference remains unchanged.",
  "The final publication nomogram is generated in Part C using",
  "Early (0/I/II) versus Advanced (III/IV) stage."
))


# ==============================================================================
# 14. BINARY-STAGE TRANSPORT SENSITIVITY
# ==============================================================================

log_msg("")
log_msg("---- Binary-stage transported sensitivity ----")

disc_bin <- build_gse_data(
  gse_discovery_idx,
  "GSE Discovery binary stage",
  use_discovery_scaling = TRUE,
  binary_stage = TRUE,
  discovery_age_mean = DISC_AGE_MEAN
)

val_bin <- build_gse_data(
  gse_validation_idx,
  "GSE Validation binary stage",
  use_discovery_scaling = TRUE,
  binary_stage = TRUE,
  discovery_age_mean = DISC_AGE_MEAN
)

FORMULA_CLINICAL_BIN <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_binary

FORMULA_AUGMENTED_BIN <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_binary +
  il17rb_z

fit_clin_bin <- fit_cox_safe(
  FORMULA_CLINICAL_BIN,
  disc_bin
)

fit_aug_bin <- fit_cox_safe(
  FORMULA_AUGMENTED_BIN,
  disc_bin
)

if (
  is.null(fit_clin_bin) ||
    is.null(fit_aug_bin)
) {
  fail("Binary-stage Discovery model failed.")
}

bin_pred_clin <- predict_cox_risk(
  fit_clin_bin,
  val_bin,
  GSE_HORIZONS_MONTHS
)

bin_pred_aug <- predict_cox_risk(
  fit_aug_bin,
  val_bin,
  GSE_HORIZONS_MONTHS
)

bin_pred <- data.table(
  id = val_bin$id,
  lp_clinical = bin_pred_clin$lp,
  lp_augmented = bin_pred_aug$lp
)

for (h in GSE_HORIZONS_MONTHS) {
  bin_pred[
    ,
    (paste0("risk_clinical_", h)) :=
      bin_pred_clin[[paste0("risk_", h)]]
  ]

  bin_pred[
    ,
    (paste0("risk_augmented_", h)) :=
      bin_pred_aug[[paste0("risk_", h)]]
  ]
}

binary_stage_performance <- calc_fixed_model_metrics(
  val_bin,
  bin_pred,
  GSE_HORIZONS_MONTHS,
  "GSE Validation transported: binary-stage sensitivity"
)

write_dt(
  binary_stage_performance,
  file.path(
    TABLE_DIR,
    "17_binary_stage_transport_sensitivity.csv"
  )
)


# ==============================================================================
# 15. TCGA EXTERNAL MODEL-STRUCTURE ASSESSMENT
# ==============================================================================

log_msg("")
log_msg("---- TCGA independent external assessment ----")

build_tcga_data <- function(
  positive_time_only = FALSE
) {
  d <- data.table(
    id = as.character(
      tcga_meta$patient_id[tcga_idx]
    ),
    time = safe_num(
      tcga_meta$os_time_days[tcga_idx]
    ),
    event = as.integer(
      tcga_meta$os_event[tcga_idx]
    ),
    age_years = safe_num(
      tcga_meta$age_years[tcga_idx]
    ),
    sex = make_sex_factor(
      tcga_meta$sex[tcga_idx]
    ),
    stage_group = make_stage_factor_fixed(
      tcga_meta$stage_group[tcga_idx]
    ),
    il17rb = tcga_il17rb[tcga_idx]
  )

  d <- d[
    is.finite(time) &
      event %in% c(0L, 1L) &
      is.finite(age_years) &
      !is.na(sex) &
      !is.na(stage_group) &
      is.finite(il17rb)
  ]

  if (positive_time_only) {
    d <- d[
      time > 0
    ]
  } else {
    d <- d[
      time >= 0
    ]
  }

  tcga_age_mean <- mean(
    d$age_years
  )

  tcga_il_mean <- mean(
    d$il17rb
  )

  tcga_il_sd <- sd(
    d$il17rb
  )

  d[
    ,
    `:=`(
      age10 =
        (age_years - tcga_age_mean) / 10,
      il17rb_z =
        (il17rb - tcga_il_mean) /
        tcga_il_sd,
      age10_discovery_centred =
        (
          age_years - DISC_AGE_MEAN
        ) / 10
    )
  ]

  list(
    data = d,
    age_mean = tcga_age_mean,
    il17rb_mean = tcga_il_mean,
    il17rb_sd = tcga_il_sd
  )
}

tcga_all <- build_tcga_data(
  positive_time_only = FALSE
)

tcga_pos <- build_tcga_data(
  positive_time_only = TRUE
)

fit_tcga_assessment <- function(
  obj,
  label
) {
  d <- copy(
    obj$data
  )

  f_clin <- fit_cox_safe(
    Surv(time, event) ~
      age10 +
      sex +
      stage_group,
    d
  )

  f_lin <- fit_cox_safe(
    Surv(time, event) ~
      age10 +
      sex +
      stage_group +
      il17rb_z,
    d
  )

  if (
    is.null(f_clin) ||
      is.null(f_lin)
  ) {
    fail("TCGA linear model failed: ", label)
  }

  # Prespecified non-linear sensitivity established in Scripts 02a/03/04a.
  f_spline <- fit_cox_safe(
    Surv(time, event) ~
      age10 +
      sex +
      stage_group +
      splines::ns(
        il17rb_z,
        df = 3
      ),
    d
  )

  if (is.null(f_spline)) {
    fail("TCGA spline model failed: ", label)
  }

  lp_clin <- as.numeric(
    predict(
      f_clin,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  lp_lin <- as.numeric(
    predict(
      f_lin,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  lp_spline <- as.numeric(
    predict(
      f_spline,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  lr_lin <- lrt_from_models(
    f_clin,
    f_lin
  )

  lr_spline_global <- lrt_from_models(
    f_clin,
    f_spline
  )

  lr_nonlin <- lrt_from_models(
    f_lin,
    f_spline
  )

  rows <- rbindlist(
    lapply(
      list(
        "Clinical" = lp_clin,
        "Clinical + linear IL17RB" = lp_lin,
        "Clinical + spline IL17RB" = lp_spline
      ),
      function(lp) {
        data.table(
          cohort = label,
          n = nrow(d),
          events = sum(d$event == 1L),
          cindex = harrell_c(
            d$time,
            d$event,
            lp
          )["cindex"],
          auc_3y = ipcw_auc(
            d$time,
            d$event,
            lp,
            TCGA_HORIZONS_DAYS[1]
          ),
          auc_5y = ipcw_auc(
            d$time,
            d$event,
            lp,
            TCGA_HORIZONS_DAYS[2]
          )
        )
      }
    ),
    idcol = "model"
  )

  tests <- data.table(
    cohort = label,
    comparison = c(
      "Linear IL17RB vs clinical",
      "Spline IL17RB vs clinical",
      "Spline vs linear IL17RB"
    ),
    chisq = c(
      lr_lin$chisq,
      lr_spline_global$chisq,
      lr_nonlin$chisq
    ),
    df = c(
      lr_lin$df,
      lr_spline_global$df,
      lr_nonlin$df
    ),
    p = c(
      lr_lin$p,
      lr_spline_global$p,
      lr_nonlin$p
    )
  )

  list(
    performance = rows,
    tests = tests,
    fits = list(
      clinical = f_clin,
      linear = f_lin,
      spline = f_spline
    )
  )
}

tcga_assess_all <- fit_tcga_assessment(
  tcga_all,
  "TCGA-COAD external model-structure assessment"
)

tcga_assess_pos <- fit_tcga_assessment(
  tcga_pos,
  "TCGA-COAD positive-time sensitivity"
)

write_dt(
  tcga_assess_all$performance,
  file.path(
    TABLE_DIR,
    "18_TCGA_external_model_structure_performance.csv"
  )
)

write_dt(
  tcga_assess_all$tests,
  file.path(
    TABLE_DIR,
    "19_TCGA_external_model_structure_LRTs.csv"
  )
)

write_dt(
  tcga_assess_pos$performance,
  file.path(
    TABLE_DIR,
    "20_TCGA_positive_time_sensitivity_performance.csv"
  )
)

write_dt(
  tcga_assess_pos$tests,
  file.path(
    TABLE_DIR,
    "21_TCGA_positive_time_sensitivity_LRTs.csv"
  )
)


# ==============================================================================
# 16. CROSS-PLATFORM STANDARDISED-SCORE TRANSPORT SENSITIVITY
# ==============================================================================

log_msg("")
log_msg(
  "---- TCGA cross-platform standardised-score transport sensitivity ----"
)

transport_tcga <- function(
  obj,
  label
) {
  d <- copy(
    obj$data
  )

  # IMPORTANT:
  # IL17RB is converted to a TCGA-specific SD unit solely because the expression
  # platforms differ. The Discovery IL17RB coefficient is then frozen.
  # This is a discrimination sensitivity only; no absolute-risk calibration or
  # DCA is calculated from this transformed external score.
  d[
    ,
    il17rb_z :=
      (
        il17rb -
          obj$il17rb_mean
      ) /
      obj$il17rb_sd
  ]

  d[
    ,
    age10 :=
      (
        age_years -
          DISC_AGE_MEAN
      ) / 10
  ]

  lp_clin <- as.numeric(
    predict(
      fit_clinical,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  lp_aug <- as.numeric(
    predict(
      fit_augmented,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  rows <- rbind(
    data.table(
      cohort = label,
      model = "Frozen Discovery clinical score",
      n = nrow(d),
      events = sum(d$event == 1L),
      cindex = harrell_c(
        d$time,
        d$event,
        lp_clin
      )["cindex"],
      auc_3y = ipcw_auc(
        d$time,
        d$event,
        lp_clin,
        TCGA_HORIZONS_DAYS[1]
      ),
      auc_5y = ipcw_auc(
        d$time,
        d$event,
        lp_clin,
        TCGA_HORIZONS_DAYS[2]
      )
    ),
    data.table(
      cohort = label,
      model = "Frozen Discovery clinical + IL17RB score",
      n = nrow(d),
      events = sum(d$event == 1L),
      cindex = harrell_c(
        d$time,
        d$event,
        lp_aug
      )["cindex"],
      auc_3y = ipcw_auc(
        d$time,
        d$event,
        lp_aug,
        TCGA_HORIZONS_DAYS[1]
      ),
      auc_5y = ipcw_auc(
        d$time,
        d$event,
        lp_aug,
        TCGA_HORIZONS_DAYS[2]
      )
    )
  )

  rows[
    ,
    delta_cindex_vs_clinical :=
      cindex -
      rows[
        model ==
          "Frozen Discovery clinical score",
        cindex
      ][1]
  ]

  rows
}

tcga_transport <- transport_tcga(
  tcga_all,
  "TCGA-COAD cross-platform transport sensitivity"
)

tcga_transport_pos <- transport_tcga(
  tcga_pos,
  "TCGA-COAD cross-platform transport positive-time sensitivity"
)

write_dt(
  rbind(
    tcga_transport,
    tcga_transport_pos
  ),
  file.path(
    TABLE_DIR,
    "22_TCGA_cross_platform_transport_discrimination_sensitivity.csv"
  )
)


# ==============================================================================
# 17. PERFORMANCE FIGURE
# ==============================================================================

perf_plot_data <- rbind(
  disc_performance[
    ,
    .(
      cohort = "GSE Discovery\napparent",
      model,
      cindex
    )
  ],
  val_performance[
    ,
    .(
      cohort = "GSE Validation\ntransported",
      model,
      cindex
    )
  ],
  binary_stage_performance[
    ,
    .(
      cohort = "GSE Validation\nbinary-stage sensitivity",
      model,
      cindex
    )
  ]
)

p_perf <- ggplot(
  perf_plot_data,
  aes(
    x = cohort,
    y = cindex,
    shape = model,
    colour = model,
    group = model
  )
) +
  geom_point(size = 3.5) +
  geom_line(
    linewidth = 0.95,
    position = position_dodge(width = 0.15)
  ) +
  scale_colour_manual(values = MODEL_COLOURS) +
  coord_cartesian(
    ylim = c(0.5, 0.9)
  ) +
  labs(
    x = NULL,
    y = "Harrell C-index",
    shape = "Model",
    colour = "Model",
    title = "Discrimination of clinical and clinical + IL17RB models"
  ) +
  theme_publication()

save_plot_png(
  p_perf,
  file.path(
    FIG_DIR,
    "GSE_model_Cindex_comparison"
  ),
  width = 7.5,
  height = 5.2
)


# ==============================================================================
# 18. KEY RESULTS + ANALYSIS MANIFEST
# ==============================================================================

key_results <- rbind(
  data.table(
    analysis = "Discovery apparent",
    model = disc_performance$model,
    n = disc_performance$n,
    events = disc_performance$events,
    cindex = disc_performance$cindex,
    delta_cindex =
      disc_performance$delta_cindex_vs_clinical
  ),
  data.table(
    analysis = "GSE Validation transported",
    model = val_performance$model,
    n = val_performance$n,
    events = val_performance$events,
    cindex = val_performance$cindex,
    delta_cindex =
      val_performance$delta_cindex_vs_clinical
  ),
  data.table(
    analysis = "Binary-stage validation sensitivity",
    model = binary_stage_performance$model,
    n = binary_stage_performance$n,
    events = binary_stage_performance$events,
    cindex = binary_stage_performance$cindex,
    delta_cindex =
      binary_stage_performance$delta_cindex_vs_clinical
  ),
  fill = TRUE
)

write_dt(
  key_results,
  file.path(
    TABLE_DIR,
    "23_model_validation_key_results.csv"
  )
)

analysis_manifest <- data.table(
  parameter = c(
    "script_version",
    "primary_development_cohort",
    "primary_validation_cohort",
    "primary_endpoint",
    "clinical_model",
    "augmented_model",
    "stage_primary",
    "IL17RB_primary_scaling",
    "age_transport_rule",
    "coefficient_transport_rule",
    "baseline_hazard_transport_rule",
    "internal_validation",
    "bootstrap_replicates_requested",
    "validation_metric_bootstrap_replicates",
    "validation_horizons_GSE",
    "performance_metrics",
    "DCA_censoring_method",
    "stage_sensitivity",
    "TCGA_external_role",
    "TCGA_nonlinearity_sensitivity",
    "TCGA_zero_time_sensitivity",
    "NRI",
    "nomogram_role",
    "cross_cohort_batch_correction"
  ),
  value = c(
    SCRIPT_VERSION,
    "GSE39582 Discovery",
    "GSE39582 predefined Validation subset",
    "Overall survival",
    "age + sex + categorical pathological stage",
    "age + sex + categorical pathological stage + continuous IL17RB",
    "Detailed stage; Stage I reference; Stage 0 retained",
    "Frozen Discovery mean and SD; no outcome cut-point",
    "Frozen Discovery age mean used in transported validation",
    "Discovery coefficients applied unchanged to GSE Validation",
    "Discovery baseline hazard applied unchanged to GSE Validation",
    "Paired bootstrap optimism correction",
    as.character(BOOT_B),
    as.character(VALIDATION_BOOT_B),
    "36 and 60 months",
    paste(
      "Harrell C-index; Delta C-index; IPCW cumulative/dynamic AUC;",
      "IPCW Brier; calibration slope; absolute calibration; DCA"
    ),
    "Inverse probability of censoring weighting",
    "Early 0/I/II versus Advanced III/IV; Discovery model transported unchanged",
    paste(
      "Independent external model-structure assessment; direct absolute-risk",
      "transport not claimed because TCGA and GSE use different expression platforms"
    ),
    "3-df natural cubic spline, prespecified from Scripts 02a/03/04a",
    "Repeat after excluding OS time <= 0; no epsilon added",
    "Not calculated",
    "Detailed-stage nomogram omitted because Stage 0 is sparse; final binary-stage nomogram generated later; nomogram itself is not validation",
    "None"
  )
)

write_dt(
  analysis_manifest,
  file.path(
    TABLE_DIR,
    "24_analysis_manifest.csv"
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
# PART B — PAIRED INCREMENTAL PERFORMANCE BOOTSTRAP (FORMER 05a)
# ==============================================================================

# ==============================================================================
# 0. SETTINGS — INTEGRATED PAIRED INCREMENTAL BOOTSTRAP
# ==============================================================================

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
GSE_RDS <- file.path(PROJECT_ROOT, "harmonized_data", "GSE39582_clean_harmonized.rds")
TCGA_RDS <- file.path(PROJECT_ROOT, "harmonized_data", "TCGA_COAD_clean_harmonized.rds")
FREEZE_MANIFEST <- file.path(PROJECT_ROOT, "harmonized_data", "bulk_dataset_freeze_manifest.csv")

SCRIPT05_ROOT <- FINAL_OUT_ROOT
SCRIPT05_TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "core_model_validation")
OUT_ROOT <- FINAL_OUT_ROOT
TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "incremental_bootstrap")
LOG_DIR <- file.path(FINAL_OUT_ROOT, "logs", "incremental_bootstrap")

SCRIPT_VERSION <- "05a_incremental_performance_bootstrap_v1.1_integrated"
BOOT_B <- 2000L
BOOT_SEED <- 20260812L
GSE_HORIZONS <- c(36, 60)
TCGA_HORIZONS <- c(round(3 * 365.25), round(5 * 365.25))

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(LOG_DIR, "05_incremental_bootstrap_log.txt")
if (file.exists(LOG_FILE)) file.remove(LOG_FILE)


# ==============================================================================
# 1. PACKAGES / GENERIC HELPERS
# ==============================================================================

required_cran <- c(
  "data.table",
  "survival"
)

missing_cran <- required_cran[
  !required_cran %in% rownames(
    installed.packages()
  )
]

if (length(missing_cran) > 0L) {
  install.packages(
    missing_cran
  )
}

still_missing <- required_cran[
  !required_cran %in% rownames(
    installed.packages()
  )
]

if (length(still_missing) > 0L) {
  stop(
    "Required package(s) unavailable: ",
    paste(
      still_missing,
      collapse = ", "
    ),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

log_msg <- function(...) {
  txt <- paste0(...)
  cat(
    txt,
    "\n"
  )
  cat(
    txt,
    "\n",
    file = LOG_FILE,
    append = TRUE
  )
}

fail <- function(...) {
  txt <- paste0(...)
  cat(
    "ERROR: ",
    txt,
    "\n",
    file = LOG_FILE,
    append = TRUE
  )
  stop(
    txt,
    call. = FALSE
  )
}

warn_log <- function(...) {
  txt <- paste0(...)
  warning(
    txt,
    call. = FALSE
  )
  cat(
    "WARNING: ",
    txt,
    "\n",
    file = LOG_FILE,
    append = TRUE
  )
}

write_dt <- function(
  x,
  path
) {
  fwrite(
    as.data.table(x),
    path,
    na = ""
  )

  log_msg(
    "Wrote: ",
    sub(
      paste0(
        "^",
        PROJECT_ROOT,
        "/?"
      ),
      "",
      path
    )
  )
}

safe_num <- function(x) {
  suppressWarnings(
    as.numeric(x)
  )
}

make_sex_factor <- function(x) {
  z <- as.character(x)

  z[
    !z %in% c(
      "Female",
      "Male"
    )
  ] <- NA_character_

  factor(
    z,
    levels = c(
      "Female",
      "Male"
    )
  )
}

make_stage_factor_fixed <- function(x) {
  z <- as.character(x)

  valid <- c(
    "0",
    "I",
    "II",
    "III",
    "IV"
  )

  z[
    is.na(z) |
      trimws(z) == "" |
      !z %in% valid
  ] <- NA_character_

  factor(
    z,
    levels = c(
      "I",
      "II",
      "III",
      "IV",
      "0"
    )
  )
}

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

fit_cox_safe <- function(
  formula,
  data
) {
  tryCatch(
    suppressWarnings(
      coxph(
        formula,
        data = data,
        ties = "efron",
        x = TRUE,
        y = TRUE,
        model = TRUE,
        control = coxph.control(
          iter.max = 50
        )
      )
    ),
    error = function(e) NULL
  )
}


# ==============================================================================
# 2. PERFORMANCE METRICS
# ==============================================================================

harrell_c <- function(
  time,
  event,
  marker
) {
  good <- (
    is.finite(time) &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(marker)
  )

  if (
    sum(good) < 5L ||
      sum(
        event[good] == 1L
      ) < 2L
  ) {
    return(NA_real_)
  }

  d <- data.frame(
    time = time[good],
    event = event[good],
    marker = marker[good]
  )

  out <- tryCatch(
    survival::concordance(
      Surv(
        time,
        event
      ) ~ marker,
      data = d,
      reverse = TRUE,
      timewt = "n"
    ),
    error = function(e) NULL
  )

  if (is.null(out)) {
    return(NA_real_)
  }

  unname(
    out$concordance
  )
}

make_censoring_km <- function(
  time,
  event
) {
  good <- (
    is.finite(time) &
      event %in% c(
        0L,
        1L
      )
  )

  fit <- survfit(
    Surv(
      time[good],
      1L - event[good]
    ) ~ 1
  )

  list(
    time = fit$time,
    surv = fit$surv
  )
}

eval_G <- function(
  km,
  t,
  left = FALSE
) {
  if (!is.finite(t)) {
    return(NA_real_)
  }

  idx <- if (left) {
    which(
      km$time < t
    )
  } else {
    which(
      km$time <= t
    )
  }

  if (length(idx) == 0L) {
    return(1)
  }

  g <- km$surv[
    max(idx)
  ]

  if (!is.finite(g)) {
    return(NA_real_)
  }

  max(
    g,
    1e-6
  )
}

ipcw_components <- function(
  time,
  event,
  horizon
) {
  km <- make_censoring_km(
    time,
    event
  )

  n <- length(time)

  case <- (
    is.finite(time) &
      event == 1L &
      time <= horizon
  )

  control <- (
    is.finite(time) &
      time > horizon
  )

  w_case <- rep(
    0,
    n
  )

  w_control <- rep(
    0,
    n
  )

  case_idx <- which(case)

  if (length(case_idx) > 0L) {
    w_case[
      case_idx
    ] <- vapply(
      case_idx,
      function(i) {
        1 /
          eval_G(
            km,
            time[i],
            left = TRUE
          )
      },
      numeric(1)
    )
  }

  g_h <- eval_G(
    km,
    horizon,
    left = FALSE
  )

  control_idx <- which(control)

  if (length(control_idx) > 0L) {
    w_control[
      control_idx
    ] <- 1 / g_h
  }

  list(
    case = case,
    control = control,
    w_case = w_case,
    w_control = w_control
  )
}

ipcw_auc <- function(
  time,
  event,
  marker,
  horizon
) {
  good <- (
    is.finite(time) &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(marker)
  )

  time <- time[good]
  event <- event[good]
  marker <- marker[good]

  comp <- ipcw_components(
    time,
    event,
    horizon
  )

  case_idx <- which(
    comp$case
  )

  control_idx <- which(
    comp$control
  )

  if (
    length(case_idx) == 0L ||
      length(control_idx) == 0L
  ) {
    return(NA_real_)
  }

  mc <- marker[
    case_idx
  ]

  mn <- marker[
    control_idx
  ]

  wc <- comp$w_case[
    case_idx
  ]

  wn <- comp$w_control[
    control_idx
  ]

  score <- outer(
    mc,
    mn,
    FUN = function(a, b) {
      (a > b) +
        0.5 * (a == b)
    }
  )

  weights <- outer(
    wc,
    wn,
    FUN = "*"
  )

  den <- sum(
    weights
  )

  if (
    !is.finite(den) ||
      den <= 0
  ) {
    return(NA_real_)
  }

  sum(
    weights * score
  ) / den
}

ipcw_brier <- function(
  time,
  event,
  risk,
  horizon
) {
  good <- (
    is.finite(time) &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(risk)
  )

  time <- time[good]
  event <- event[good]
  risk <- risk[good]

  comp <- ipcw_components(
    time,
    event,
    horizon
  )

  pred_surv <- 1 - risk

  term_case <- comp$w_case *
    (
      0 - pred_surv
    )^2

  term_control <- comp$w_control *
    (
      1 - pred_surv
    )^2

  mean(
    term_case +
      term_control
  )
}

get_baseline_hazard_at <- function(
  fit,
  horizon
) {
  bh <- basehaz(
    fit,
    centered = FALSE
  )

  idx <- which(
    is.finite(
      bh$time
    ) &
      bh$time <= horizon
  )

  if (length(idx) == 0L) {
    return(0)
  }

  bh$hazard[
    max(idx)
  ]
}

predict_frozen <- function(
  fit,
  newdata,
  horizons
) {
  lp <- as.numeric(
    predict(
      fit,
      newdata = newdata,
      type = "lp",
      reference = "zero"
    )
  )

  out <- data.table(
    lp = lp
  )

  for (h in horizons) {
    h0 <- get_baseline_hazard_at(
      fit,
      h
    )

    risk <- 1 - exp(
      -h0 *
        exp(lp)
    )

    out[
      ,
      (
        paste0(
          "risk_",
          h
        )
      ) := risk
    ]
  }

  out
}


# ==============================================================================
# 3. PAIRED BOOTSTRAP FUNCTIONS
# ==============================================================================

metric_vector_gse <- function(
  d,
  pred_clin,
  pred_aug,
  horizons
) {
  c0 <- harrell_c(
    d$time,
    d$event,
    pred_clin$lp
  )

  c1 <- harrell_c(
    d$time,
    d$event,
    pred_aug$lp
  )

  ans <- c(
    delta_cindex =
      c1 - c0
  )

  for (h in horizons) {
    auc0 <- ipcw_auc(
      d$time,
      d$event,
      pred_clin$lp,
      h
    )

    auc1 <- ipcw_auc(
      d$time,
      d$event,
      pred_aug$lp,
      h
    )

    b0 <- ipcw_brier(
      d$time,
      d$event,
      pred_clin[[paste0(
            "risk_",
            h
          )]],
      h
    )

    b1 <- ipcw_brier(
      d$time,
      d$event,
      pred_aug[[paste0(
            "risk_",
            h
          )]],
      h
    )

    ans[
      paste0(
        "delta_auc_",
        h
      )
    ] <- auc1 - auc0

    # Positive = lower Brier score after adding IL17RB.
    ans[
      paste0(
        "brier_improvement_",
        h
      )
    ] <- b0 - b1
  }

  ans
}

metric_vector_discrimination <- function(
  d,
  marker_clin,
  marker_aug,
  horizons
) {
  c0 <- harrell_c(
    d$time,
    d$event,
    marker_clin
  )

  c1 <- harrell_c(
    d$time,
    d$event,
    marker_aug
  )

  ans <- c(
    delta_cindex =
      c1 - c0
  )

  for (h in horizons) {
    auc0 <- ipcw_auc(
      d$time,
      d$event,
      marker_clin,
      h
    )

    auc1 <- ipcw_auc(
      d$time,
      d$event,
      marker_aug,
      h
    )

    ans[
      paste0(
        "delta_auc_",
        h
      )
    ] <- auc1 - auc0
  }

  ans
}

paired_bootstrap_gse <- function(
  d,
  pred_clin,
  pred_aug,
  horizons,
  B,
  seed,
  analysis_label
) {
  if (
    nrow(d) != nrow(pred_clin) ||
      nrow(d) != nrow(pred_aug)
  ) {
    fail(
      "Row mismatch in ",
      analysis_label,
      "."
    )
  }

  point <- metric_vector_gse(
    d,
    pred_clin,
    pred_aug,
    horizons
  )

  set.seed(seed)

  rows <- vector(
    "list",
    B
  )

  for (b in seq_len(B)) {
    idx <- sample(
      seq_len(
        nrow(d)
      ),
      size = nrow(d),
      replace = TRUE
    )

    dd <- d[idx]
    p0 <- pred_clin[idx]
    p1 <- pred_aug[idx]

    vv <- tryCatch(
      metric_vector_gse(
        dd,
        p0,
        p1,
        horizons
      ),
      error = function(e) {
        rep(
          NA_real_,
          length(point)
        )
      }
    )

    names(vv) <- names(point)

    rows[[b]] <- as.list(vv)

    if (
      b %% 200L == 0L
    ) {
      log_msg(
        analysis_label,
        ": bootstrap ",
        b,
        "/",
        B
      )
    }
  }

  reps <- rbindlist(
    rows,
    fill = TRUE
  )

  reps[
    ,
    bootstrap := seq_len(.N)
  ]

  summary <- rbindlist(
    lapply(
      names(point),
      function(m) {
        v <- reps[[m]]

        finite <- is.finite(v)

        data.table(
          analysis = analysis_label,
          metric = m,
          point_estimate = unname(
            point[m]
          ),
          bootstrap_replicates_requested = B,
          bootstrap_replicates_finite = sum(
            finite
          ),
          bootstrap_mean = mean(
            v[finite]
          ),
          ci_low = quantile(
            v[finite],
            0.025,
            names = FALSE
          ),
          ci_high = quantile(
            v[finite],
            0.975,
            names = FALSE
          ),
          proportion_replicates_favouring_IL17RB =
            mean(
              v[finite] > 0
            ),
          direction =
            "Positive values favour Clinical + IL17RB"
        )
      }
    ),
    fill = TRUE
  )

  list(
    point = point,
    repetitions = reps,
    summary = summary
  )
}

paired_bootstrap_discrimination <- function(
  d,
  marker_clin,
  marker_aug,
  horizons,
  B,
  seed,
  analysis_label
) {
  if (
    nrow(d) != length(marker_clin) ||
      nrow(d) != length(marker_aug)
  ) {
    fail(
      "Row mismatch in ",
      analysis_label,
      "."
    )
  }

  point <- metric_vector_discrimination(
    d,
    marker_clin,
    marker_aug,
    horizons
  )

  set.seed(seed)

  rows <- vector(
    "list",
    B
  )

  for (b in seq_len(B)) {
    idx <- sample(
      seq_len(
        nrow(d)
      ),
      size = nrow(d),
      replace = TRUE
    )

    vv <- tryCatch(
      metric_vector_discrimination(
        d[idx],
        marker_clin[idx],
        marker_aug[idx],
        horizons
      ),
      error = function(e) {
        rep(
          NA_real_,
          length(point)
        )
      }
    )

    names(vv) <- names(point)

    rows[[b]] <- as.list(vv)

    if (
      b %% 200L == 0L
    ) {
      log_msg(
        analysis_label,
        ": bootstrap ",
        b,
        "/",
        B
      )
    }
  }

  reps <- rbindlist(
    rows,
    fill = TRUE
  )

  reps[
    ,
    bootstrap := seq_len(.N)
  ]

  summary <- rbindlist(
    lapply(
      names(point),
      function(m) {
        v <- reps[[m]]

        finite <- is.finite(v)

        data.table(
          analysis = analysis_label,
          metric = m,
          point_estimate = unname(
            point[m]
          ),
          bootstrap_replicates_requested = B,
          bootstrap_replicates_finite = sum(
            finite
          ),
          bootstrap_mean = mean(
            v[finite]
          ),
          ci_low = quantile(
            v[finite],
            0.025,
            names = FALSE
          ),
          ci_high = quantile(
            v[finite],
            0.975,
            names = FALSE
          ),
          proportion_replicates_favouring_IL17RB =
            mean(
              v[finite] > 0
            ),
          direction =
            "Positive values favour the IL17RB-containing score"
        )
      }
    ),
    fill = TRUE
  )

  list(
    point = point,
    repetitions = reps,
    summary = summary
  )
}


# ==============================================================================
# 4. VERIFY FROZEN INPUTS
# ==============================================================================

log_msg(
  "============================================================"
)

log_msg(
  "SCRIPT 05a: PAIRED INCREMENTAL PERFORMANCE BOOTSTRAP"
)

log_msg(
  "============================================================"
)

log_msg(
  "Project root: ",
  PROJECT_ROOT
)

log_msg(
  "Script version: ",
  SCRIPT_VERSION
)

for (f in c(
  GSE_RDS,
  TCGA_RDS,
  FREEZE_MANIFEST
)) {
  if (!file.exists(f)) {
    fail(
      "Required frozen input not found: ",
      f
    )
  }
}

freeze_manifest <- fread(
  FREEZE_MANIFEST
)

verify_md5 <- function(
  dataset_name,
  path
) {
  row <- freeze_manifest[
    dataset == dataset_name
  ]

  if (nrow(row) != 1L) {
    fail(
      "Expected one freeze-manifest row for ",
      dataset_name,
      "."
    )
  }

  expected <- tolower(
    row$md5[1]
  )

  observed <- tolower(
    unname(
      tools::md5sum(path)
    )
  )

  data.table(
    dataset = dataset_name,
    expected_md5 = expected,
    observed_md5 = observed,
    md5_match = identical(
      expected,
      observed
    )
  )
}

freeze_check <- rbind(
  verify_md5(
    "GSE39582",
    GSE_RDS
  ),
  verify_md5(
    "TCGA-COAD",
    TCGA_RDS
  )
)

write_dt(
  freeze_check,
  file.path(
    TABLE_DIR,
    "00_frozen_input_MD5_verification.csv"
  )
)

if (any(
  !freeze_check$md5_match
)) {
  fail(
    "Frozen input MD5 verification failed."
  )
}

gse <- readRDS(
  GSE_RDS
)

tcga <- readRDS(
  TCGA_RDS
)

if (
  is.null(
    gse$object_version
  ) ||
    gse$object_version != "1.2-v3"
) {
  fail(
    "Unexpected GSE object version."
  )
}

if (
  is.null(
    tcga$object_version
  ) ||
    tcga$object_version != "1.2-v3"
) {
  fail(
    "Unexpected TCGA object version."
  )
}

log_msg(
  "Frozen GSE/TCGA MD5 verification: PASS"
)


# ==============================================================================
# 5. GSE39582: RECREATE FROZEN DISCOVERY / VALIDATION SCORES
# ==============================================================================

gse_expr <- gse$gene_expression

gse_meta <- as.data.table(
  copy(
    gse$metadata
  )
)

if (!identical(
  colnames(
    gse_expr
  ),
  gse_meta$sample_id
)) {
  idx <- match(
    colnames(
      gse_expr
    ),
    gse_meta$sample_id
  )

  if (anyNA(idx)) {
    fail(
      "Could not align GSE metadata."
    )
  }

  gse_meta <- gse_meta[idx]
}

if (!"IL17RB" %in% rownames(
  gse_expr
)) {
  fail(
    "IL17RB absent from GSE expression matrix."
  )
}

gse_il17rb <- as.numeric(
  gse_expr[
    "IL17RB",
  ]
)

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

DISC_IL17RB_MEAN <- mean(
  gse_il17rb[
    gse_discovery_idx
  ],
  na.rm = TRUE
)

DISC_IL17RB_SD <- sd(
  gse_il17rb[
    gse_discovery_idx
  ],
  na.rm = TRUE
)

if (
  !is.finite(
    DISC_IL17RB_SD
  ) ||
    DISC_IL17RB_SD <= 0
) {
  fail(
    "Discovery IL17RB SD invalid."
  )
}

build_gse_data <- function(
  idx,
  binary_stage = FALSE,
  age_mean = NULL
) {
  d <- data.table(
    id = as.character(
      gse_meta$sample_id[idx]
    ),
    time = safe_num(
      gse_meta$os_time_months[idx]
    ),
    event = as.integer(
      gse_meta$os_event[idx]
    ),
    age_years = safe_num(
      gse_meta$age_years[idx]
    ),
    sex = make_sex_factor(
      gse_meta$sex[idx]
    ),
    stage_group =
      make_stage_factor_fixed(
        gse_meta$stage_group[idx]
      ),
    stage_binary =
      make_binary_stage(
        gse_meta$stage_group[idx]
      ),
    il17rb =
      gse_il17rb[idx]
  )

  stage_ok <- if (binary_stage) {
    !is.na(
      d$stage_binary
    )
  } else {
    !is.na(
      d$stage_group
    )
  }

  d <- d[
    is.finite(time) &
      time >= 0 &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(
        age_years
      ) &
      !is.na(
        sex
      ) &
      stage_ok &
      is.finite(
        il17rb
      )
  ]

  if (nrow(d) == 0L) {
    fail(
      "No complete GSE cases."
    )
  }

  if (is.null(
    age_mean
  )) {
    age_mean <- mean(
      d$age_years
    )
  }

  d[
    ,
    `:=`(
      age10 =
        (
          age_years -
            age_mean
        ) /
        10,
      il17rb_z =
        (
          il17rb -
            DISC_IL17RB_MEAN
        ) /
        DISC_IL17RB_SD
    )
  ]

  attr(
    d,
    "age_mean"
  ) <- age_mean

  d
}

disc <- build_gse_data(
  gse_discovery_idx,
  binary_stage = FALSE,
  age_mean = NULL
)

DISC_AGE_MEAN <- attr(
  disc,
  "age_mean"
)

val <- build_gse_data(
  gse_validation_idx,
  binary_stage = FALSE,
  age_mean = DISC_AGE_MEAN
)

FORMULA_CLINICAL <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_group

FORMULA_AUGMENTED <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_group +
  il17rb_z

fit_clin <- fit_cox_safe(
  FORMULA_CLINICAL,
  disc
)

fit_aug <- fit_cox_safe(
  FORMULA_AUGMENTED,
  disc
)

if (
  is.null(
    fit_clin
  ) ||
    is.null(
      fit_aug
    )
) {
  fail(
    "GSE Discovery detailed-stage model failed."
  )
}

pred_val_clin <- predict_frozen(
  fit_clin,
  val,
  GSE_HORIZONS
)

pred_val_aug <- predict_frozen(
  fit_aug,
  val,
  GSE_HORIZONS
)


# Optional numerical verification against Script 05 frozen predictions.
verification_rows <- list()

script05_pred_file <- file.path(
  SCRIPT05_TABLE_DIR,
  "05_GSE_Validation_frozen_model_predictions.csv"
)

if (file.exists(
  script05_pred_file
)) {
  old_pred <- fread(
    script05_pred_file
  )

  old_pred <- old_pred[
    match(
      val$id,
      id
    )
  ]

  if (
    nrow(old_pred) == nrow(val) &&
      all(
        old_pred$id == val$id
      )
  ) {
    checks <- c(
      lp_clinical =
        max(
          abs(
            old_pred$lp_clinical -
              pred_val_clin$lp
          ),
          na.rm = TRUE
        ),
      lp_augmented =
        max(
          abs(
            old_pred$lp_augmented -
              pred_val_aug$lp
          ),
          na.rm = TRUE
        )
    )

    for (h in GSE_HORIZONS) {
      checks[
        paste0(
          "risk_clinical_",
          h
        )
      ] <- max(
        abs(
          old_pred[[paste0(
                "risk_clinical_",
                h
              )]] -
            pred_val_clin[[paste0(
                  "risk_",
                  h
                )]]
        ),
        na.rm = TRUE
      )

      checks[
        paste0(
          "risk_augmented_",
          h
        )
      ] <- max(
        abs(
          old_pred[[paste0(
                "risk_augmented_",
                h
              )]] -
            pred_val_aug[[paste0(
                  "risk_",
                  h
                )]]
        ),
        na.rm = TRUE
      )
    }

    verification_rows[[
      1
    ]] <- data.table(
      item = names(
        checks
      ),
      max_absolute_difference =
        as.numeric(
          checks
        ),
      tolerance = 1e-10,
      match_within_tolerance =
        as.numeric(
          checks
        ) <= 1e-10
    )
  }
}

verification_table <- if (
  length(
    verification_rows
  ) > 0L
) {
  rbindlist(
    verification_rows,
    fill = TRUE
  )
} else {
  data.table(
    item =
      "Script 05 prediction file unavailable for verification",
    max_absolute_difference =
      NA_real_,
    tolerance =
      NA_real_,
    match_within_tolerance =
      NA
  )
}

write_dt(
  verification_table,
  file.path(
    TABLE_DIR,
    "01_Script05_primary_prediction_reproduction_check.csv"
  )
)


# ==============================================================================
# 6. PRIMARY PAIRED BOOTSTRAP: PREDEFINED GSE VALIDATION
# ==============================================================================

log_msg("")
log_msg(
  "---- Primary GSE Validation paired incremental bootstrap ----"
)

gse_primary_boot <- paired_bootstrap_gse(
  d = val,
  pred_clin = pred_val_clin,
  pred_aug = pred_val_aug,
  horizons = GSE_HORIZONS,
  B = BOOT_B,
  seed = BOOT_SEED,
  analysis_label =
    "GSE Validation transported: detailed-stage primary"
)

write_dt(
  gse_primary_boot$summary,
  file.path(
    TABLE_DIR,
    "02_GSE_Validation_primary_incremental_bootstrap_CIs.csv"
  )
)

write_dt(
  gse_primary_boot$repetitions,
  file.path(
    TABLE_DIR,
    "03_GSE_Validation_primary_incremental_bootstrap_repetitions.csv"
  )
)


# ==============================================================================
# 7. GSE BINARY-STAGE TRANSPORT SENSITIVITY
# ==============================================================================

log_msg("")
log_msg(
  "---- Binary-stage transported incremental bootstrap ----"
)

disc_bin <- build_gse_data(
  gse_discovery_idx,
  binary_stage = TRUE,
  age_mean = DISC_AGE_MEAN
)

val_bin <- build_gse_data(
  gse_validation_idx,
  binary_stage = TRUE,
  age_mean = DISC_AGE_MEAN
)

FORMULA_CLINICAL_BIN <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_binary

FORMULA_AUGMENTED_BIN <- Surv(
  time,
  event
) ~
  age10 +
  sex +
  stage_binary +
  il17rb_z

fit_clin_bin <- fit_cox_safe(
  FORMULA_CLINICAL_BIN,
  disc_bin
)

fit_aug_bin <- fit_cox_safe(
  FORMULA_AUGMENTED_BIN,
  disc_bin
)

if (
  is.null(
    fit_clin_bin
  ) ||
    is.null(
      fit_aug_bin
    )
) {
  fail(
    "Binary-stage Discovery model failed."
  )
}

pred_bin_clin <- predict_frozen(
  fit_clin_bin,
  val_bin,
  GSE_HORIZONS
)

pred_bin_aug <- predict_frozen(
  fit_aug_bin,
  val_bin,
  GSE_HORIZONS
)

gse_binary_boot <- paired_bootstrap_gse(
  d = val_bin,
  pred_clin = pred_bin_clin,
  pred_aug = pred_bin_aug,
  horizons = GSE_HORIZONS,
  B = BOOT_B,
  seed = BOOT_SEED + 100L,
  analysis_label =
    "GSE Validation transported: binary-stage sensitivity"
)

write_dt(
  gse_binary_boot$summary,
  file.path(
    TABLE_DIR,
    "04_GSE_Validation_binary_stage_incremental_bootstrap_CIs.csv"
  )
)


# ==============================================================================
# 8. TCGA DATA
# ==============================================================================

tcga_expr <- tcga$log2_tpm1

tcga_meta <- as.data.table(
  copy(
    tcga$metadata
  )
)

tcga_il17_map <- as.data.table(
  copy(
    tcga$il17_mapping
  )
)

if (!identical(
  colnames(
    tcga_expr
  ),
  tcga_meta$patient_id
)) {
  idx <- match(
    colnames(
      tcga_expr
    ),
    tcga_meta$patient_id
  )

  if (anyNA(idx)) {
    fail(
      "Could not align TCGA metadata."
    )
  }

  tcga_meta <- tcga_meta[idx]
}

tcga_il17rb_map <- tcga_il17_map[
  canonical_gene == "IL17RB"
]

if (nrow(
  tcga_il17rb_map
) != 1L) {
  fail(
    "Expected one TCGA IL17RB mapping."
  )
}

tcga_il17rb_id <-
  tcga_il17rb_map$gene_id_versioned[1]

if (!tcga_il17rb_id %in% rownames(
  tcga_expr
)) {
  fail(
    "Mapped TCGA IL17RB row absent."
  )
}

tcga_il17rb <- as.numeric(
  tcga_expr[
    tcga_il17rb_id,
  ]
)

tcga_idx <- which(
  tcga_meta$os_eligible %in% TRUE
)

build_tcga_data <- function(
  positive_time_only = FALSE
) {
  d <- data.table(
    id = as.character(
      tcga_meta$patient_id[
        tcga_idx
      ]
    ),
    time = safe_num(
      tcga_meta$os_time_days[
        tcga_idx
      ]
    ),
    event = as.integer(
      tcga_meta$os_event[
        tcga_idx
      ]
    ),
    age_years = safe_num(
      tcga_meta$age_years[
        tcga_idx
      ]
    ),
    sex = make_sex_factor(
      tcga_meta$sex[
        tcga_idx
      ]
    ),
    stage_group =
      make_stage_factor_fixed(
        tcga_meta$stage_group[
          tcga_idx
        ]
      ),
    il17rb =
      tcga_il17rb[
        tcga_idx
      ]
  )

  d <- d[
    is.finite(
      time
    ) &
      event %in% c(
        0L,
        1L
      ) &
      is.finite(
        age_years
      ) &
      !is.na(
        sex
      ) &
      !is.na(
        stage_group
      ) &
      is.finite(
        il17rb
      )
  ]

  if (positive_time_only) {
    d <- d[
      time > 0
    ]
  } else {
    d <- d[
      time >= 0
    ]
  }

  age_mean <- mean(
    d$age_years
  )

  il_mean <- mean(
    d$il17rb
  )

  il_sd <- sd(
    d$il17rb
  )

  d[
    ,
    `:=`(
      age10 =
        (
          age_years -
            age_mean
        ) /
        10,
      il17rb_z =
        (
          il17rb -
            il_mean
        ) /
        il_sd
    )
  ]

  list(
    data = d,
    age_mean = age_mean,
    il17rb_mean = il_mean,
    il17rb_sd = il_sd
  )
}

tcga_all <- build_tcga_data(
  positive_time_only = FALSE
)

tcga_pos <- build_tcga_data(
  positive_time_only = TRUE
)


# ==============================================================================
# 9. TCGA EXTERNAL MODEL-STRUCTURE INCREMENTAL BOOTSTRAP
# ==============================================================================

fit_tcga_structure_scores <- function(
  obj
) {
  d <- copy(
    obj$data
  )

  f_clin <- fit_cox_safe(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_group,
    d
  )

  f_linear <- fit_cox_safe(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_group +
      il17rb_z,
    d
  )

  f_spline <- fit_cox_safe(
    Surv(
      time,
      event
    ) ~
      age10 +
      sex +
      stage_group +
      splines::ns(
        il17rb_z,
        df = 3
      ),
    d
  )

  if (
    is.null(
      f_clin
    ) ||
      is.null(
        f_linear
      ) ||
      is.null(
        f_spline
      )
  ) {
    fail(
      "TCGA model-structure fitting failed."
    )
  }

  list(
    data = d,
    clinical = as.numeric(
      predict(
        f_clin,
        newdata = d,
        type = "lp",
        reference = "zero"
      )
    ),
    linear = as.numeric(
      predict(
        f_linear,
        newdata = d,
        type = "lp",
        reference = "zero"
      )
    ),
    spline = as.numeric(
      predict(
        f_spline,
        newdata = d,
        type = "lp",
        reference = "zero"
      )
    )
  )
}

tcga_structure_all <- fit_tcga_structure_scores(
  tcga_all
)

tcga_structure_pos <- fit_tcga_structure_scores(
  tcga_pos
)

log_msg("")
log_msg(
  "---- TCGA external model-structure paired bootstrap ----"
)

tcga_linear_boot <- paired_bootstrap_discrimination(
  d = tcga_structure_all$data,
  marker_clin =
    tcga_structure_all$clinical,
  marker_aug =
    tcga_structure_all$linear,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 200L,
  analysis_label =
    "TCGA external model-structure: linear IL17RB vs clinical"
)

tcga_spline_boot <- paired_bootstrap_discrimination(
  d = tcga_structure_all$data,
  marker_clin =
    tcga_structure_all$clinical,
  marker_aug =
    tcga_structure_all$spline,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 300L,
  analysis_label =
    "TCGA external model-structure: spline IL17RB vs clinical"
)

tcga_linear_pos_boot <- paired_bootstrap_discrimination(
  d = tcga_structure_pos$data,
  marker_clin =
    tcga_structure_pos$clinical,
  marker_aug =
    tcga_structure_pos$linear,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 400L,
  analysis_label =
    "TCGA positive-time sensitivity: linear IL17RB vs clinical"
)

tcga_spline_pos_boot <- paired_bootstrap_discrimination(
  d = tcga_structure_pos$data,
  marker_clin =
    tcga_structure_pos$clinical,
  marker_aug =
    tcga_structure_pos$spline,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 500L,
  analysis_label =
    "TCGA positive-time sensitivity: spline IL17RB vs clinical"
)

tcga_structure_summary <- rbindlist(
  list(
    tcga_linear_boot$summary,
    tcga_spline_boot$summary,
    tcga_linear_pos_boot$summary,
    tcga_spline_pos_boot$summary
  ),
  fill = TRUE
)

write_dt(
  tcga_structure_summary,
  file.path(
    TABLE_DIR,
    "05_TCGA_external_model_structure_incremental_bootstrap_CIs.csv"
  )
)


# ==============================================================================
# 10. TCGA CROSS-PLATFORM FROZEN-SCORE TRANSPORT SENSITIVITY
# ==============================================================================

make_tcga_transport_scores <- function(
  obj
) {
  d <- copy(
    obj$data
  )

  # Discovery age centring is transported unchanged.
  d[
    ,
    age10 :=
      (
        age_years -
          DISC_AGE_MEAN
      ) /
      10
  ]

  # Platform-specific 1-SD transformation only.
  d[
    ,
    il17rb_z :=
      (
        il17rb -
          obj$il17rb_mean
      ) /
      obj$il17rb_sd
  ]

  lp_clin <- as.numeric(
    predict(
      fit_clin,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  lp_aug <- as.numeric(
    predict(
      fit_aug,
      newdata = d,
      type = "lp",
      reference = "zero"
    )
  )

  list(
    data = d,
    clinical = lp_clin,
    augmented = lp_aug
  )
}

transport_all <- make_tcga_transport_scores(
  tcga_all
)

transport_pos <- make_tcga_transport_scores(
  tcga_pos
)

log_msg("")
log_msg(
  "---- TCGA cross-platform transport paired bootstrap ----"
)

tcga_transport_boot <- paired_bootstrap_discrimination(
  d = transport_all$data,
  marker_clin =
    transport_all$clinical,
  marker_aug =
    transport_all$augmented,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 600L,
  analysis_label =
    "TCGA cross-platform frozen-score transport sensitivity"
)

tcga_transport_pos_boot <- paired_bootstrap_discrimination(
  d = transport_pos$data,
  marker_clin =
    transport_pos$clinical,
  marker_aug =
    transport_pos$augmented,
  horizons =
    TCGA_HORIZONS,
  B = BOOT_B,
  seed =
    BOOT_SEED + 700L,
  analysis_label =
    "TCGA cross-platform frozen-score transport positive-time sensitivity"
)

tcga_transport_summary <- rbindlist(
  list(
    tcga_transport_boot$summary,
    tcga_transport_pos_boot$summary
  ),
  fill = TRUE
)

write_dt(
  tcga_transport_summary,
  file.path(
    TABLE_DIR,
    "06_TCGA_cross_platform_transport_incremental_bootstrap_CIs.csv"
  )
)


# ==============================================================================
# 11. COMBINED FINAL TABLE
# ==============================================================================

combined_summary <- rbindlist(
  list(
    gse_primary_boot$summary,
    gse_binary_boot$summary,
    tcga_structure_summary,
    tcga_transport_summary
  ),
  fill = TRUE
)

# Add readable metric labels and horizon where possible.
combined_summary[
  ,
  metric_label := fifelse(
    metric == "delta_cindex",
    "Delta Harrell C-index",
    fifelse(
      grepl(
        "^delta_auc_",
        metric
      ),
      paste0(
        "Delta IPCW AUC at ",
        fifelse(
          grepl(
            "_36$|_1096$",
            metric
          ),
          "3 years",
          "5 years"
        )
      ),
      fifelse(
        grepl(
          "^brier_improvement_",
          metric
        ),
        paste0(
          "Brier-score improvement at ",
          fifelse(
            grepl(
              "_36$",
              metric
            ),
            "3 years",
            "5 years"
          )
        ),
        metric
      )
    )
  )
]

setcolorder(
  combined_summary,
  c(
    "analysis",
    "metric",
    "metric_label",
    "point_estimate",
    "bootstrap_mean",
    "ci_low",
    "ci_high",
    "proportion_replicates_favouring_IL17RB",
    "bootstrap_replicates_requested",
    "bootstrap_replicates_finite",
    "direction"
  )
)

write_dt(
  combined_summary,
  file.path(
    TABLE_DIR,
    "07_ALL_incremental_performance_bootstrap_results.csv"
  )
)

analysis_manifest <- data.table(
  parameter = c(
    "script_version",
    "bootstrap_replicates",
    "bootstrap_type",
    "primary_analysis",
    "primary_model_rule",
    "primary_increment_metrics",
    "binary_stage_sensitivity",
    "TCGA_external_model_structure",
    "TCGA_positive_time_sensitivity",
    "TCGA_cross_platform_transport",
    "NRI",
    "interpretation"
  ),
  value = c(
    SCRIPT_VERSION,
    as.character(
      BOOT_B
    ),
    "Paired subject-level nonparametric bootstrap",
    "Predefined GSE39582 Validation",
    paste(
      "Discovery coefficients, age centring, IL17RB scaling and baseline hazard",
      "frozen and applied unchanged"
    ),
    paste(
      "Delta C-index; Delta IPCW AUC at 3/5 years;",
      "Clinical-minus-augmented Brier improvement at 3/5 years"
    ),
    "Early 0/I/II versus Advanced III/IV; frozen Discovery transport",
    paste(
      "Paired metric uncertainty for fixed fitted TCGA clinical, linear IL17RB",
      "and spline IL17RB scores; not direct transport validation"
    ),
    "TCGA repeated after excluding OS time <= 0; no epsilon",
    paste(
      "Discovery coefficients frozen; TCGA IL17RB transformed to TCGA-specific",
      "1-SD units; discrimination only"
    ),
    "Not calculated",
    paste(
      "A CI excluding zero supports a reproducible incremental metric difference;",
      "a CI crossing zero indicates that the direction/magnitude remains uncertain."
    )
  )
)

write_dt(
  analysis_manifest,
  file.path(
    TABLE_DIR,
    "08_analysis_manifest.csv"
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
# PART C — FINAL BINARY-STAGE NOMOGRAM (FORMER 05b)
# ==============================================================================

# ==============================================================================
# 0. SETTINGS — FINAL BINARY-STAGE NOMOGRAM
# ==============================================================================

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
GSE_RDS <- file.path(PROJECT_ROOT, "harmonized_data", "GSE39582_clean_harmonized.rds")
FREEZE_MANIFEST <- file.path(PROJECT_ROOT, "harmonized_data", "bulk_dataset_freeze_manifest.csv")
OUT_ROOT <- FINAL_OUT_ROOT
TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "nomogram")
FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "nomogram")
SCRIPT_VERSION <- "05b_final_binary_stage_nomogram_v1.0_integrated"

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_cran <- c(
  "data.table",
  "survival",
  "rms"
)

missing_cran <- required_cran[
  !required_cran %in% rownames(
    installed.packages()
  )
]

if (length(missing_cran) > 0L) {
  install.packages(
    missing_cran
  )
}

still_missing <- required_cran[
  !required_cran %in% rownames(
    installed.packages()
  )
]

if (length(still_missing) > 0L) {
  stop(
    "Required package(s) unavailable: ",
    paste(
      still_missing,
      collapse = ", "
    ),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(rms)
})


# ==============================================================================
# 2. VERIFY FROZEN GSE INPUT
# ==============================================================================

if (!file.exists(GSE_RDS)) {
  stop(
    "Frozen GSE RDS not found: ",
    GSE_RDS,
    call. = FALSE
  )
}

if (!file.exists(FREEZE_MANIFEST)) {
  stop(
    "Freeze manifest not found: ",
    FREEZE_MANIFEST,
    call. = FALSE
  )
}

freeze_manifest <- fread(
  FREEZE_MANIFEST
)

freeze_row <- freeze_manifest[
  dataset == "GSE39582"
]

if (nrow(freeze_row) != 1L) {
  stop(
    "Expected exactly one GSE39582 row in freeze manifest.",
    call. = FALSE
  )
}

expected_md5 <- tolower(
  freeze_row$md5[1]
)

observed_md5 <- tolower(
  unname(
    tools::md5sum(
      GSE_RDS
    )
  )
)

if (!identical(
  expected_md5,
  observed_md5
)) {
  stop(
    "Frozen GSE MD5 verification FAILED.",
    call. = FALSE
  )
}

cat(
  "Frozen GSE MD5 verification: PASS\n"
)


# ==============================================================================
# 3. LOAD AND PREPARE DISCOVERY COHORT
# ==============================================================================

gse <- readRDS(
  GSE_RDS
)

if (
  is.null(gse$object_version) ||
    gse$object_version != "1.2-v3"
) {
  stop(
    "Unexpected GSE object version.",
    call. = FALSE
  )
}

expr <- gse$gene_expression

meta <- as.data.table(
  copy(
    gse$metadata
  )
)

if (!identical(
  colnames(expr),
  meta$sample_id
)) {
  idx <- match(
    colnames(expr),
    meta$sample_id
  )

  if (anyNA(idx)) {
    stop(
      "Could not align GSE metadata to expression matrix.",
      call. = FALSE
    )
  }

  meta <- meta[idx]
}

if (!"IL17RB" %in% rownames(expr)) {
  stop(
    "IL17RB absent from GSE expression matrix.",
    call. = FALSE
  )
}

il17rb <- as.numeric(
  expr[
    "IL17RB",
  ]
)

disc_idx <- which(
  meta$tissue_class == "Tumour" &
    meta$cohort_label == "Discovery" &
    meta$os_eligible %in% TRUE
)

# Match Script 05 scaling rule: IL17RB mean/SD are frozen from the endpoint-
# eligible Discovery cohort before clinical complete-case restriction.
DISC_IL17RB_MEAN <- mean(
  il17rb[
    disc_idx
  ],
  na.rm = TRUE
)

DISC_IL17RB_SD <- sd(
  il17rb[
    disc_idx
  ],
  na.rm = TRUE
)

make_sex_factor <- function(x) {
  z <- as.character(x)

  z[
    !z %in% c(
      "Female",
      "Male"
    )
  ] <- NA_character_

  factor(
    z,
    levels = c(
      "Female",
      "Male"
    )
  )
}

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

d <- data.table(
  id = as.character(
    meta$sample_id[
      disc_idx
    ]
  ),
  time = suppressWarnings(
    as.numeric(
      meta$os_time_months[
        disc_idx
      ]
    )
  ),
  event = as.integer(
    meta$os_event[
      disc_idx
    ]
  ),
  age_years = suppressWarnings(
    as.numeric(
      meta$age_years[
        disc_idx
      ]
    )
  ),
  sex = make_sex_factor(
    meta$sex[
      disc_idx
    ]
  ),
  stage_original = as.character(
    meta$stage_group[
      disc_idx
    ]
  ),
  stage_binary = make_binary_stage(
    meta$stage_group[
      disc_idx
    ]
  ),
  il17rb = il17rb[
    disc_idx
  ]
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
    is.finite(il17rb)
]

d[
  ,
  il17rb_z :=
    (
      il17rb -
        DISC_IL17RB_MEAN
    ) /
    DISC_IL17RB_SD
]


# ==============================================================================
# 4. STAGE QC TABLE
# ==============================================================================

stage_qc <- d[
  ,
  .(
    n = .N,
    deaths = sum(
      event == 1L
    ),
    censored = sum(
      event == 0L
    )
  ),
  by = .(
    stage_original,
    stage_binary
  )
][
  order(
    stage_binary,
    stage_original
  )
]

fwrite(
  stage_qc,
  file.path(
    TABLE_DIR,
    "01_final_nomogram_stage_QC.csv"
  ),
  na = ""
)

cat(
  "\nStage QC:\n"
)

print(
  stage_qc
)


# ==============================================================================
# 5. FIT FINAL BINARY-STAGE NOMOGRAM MODEL
# ==============================================================================

# Raw age is used for intuitive nomogram presentation. This is an equivalent
# linear reparameterisation of the centred age term used in Script 05.
label(
  d$age_years
) <- "Age (years)"

label(
  d$sex
) <- "Sex"

label(
  d$stage_binary
) <- "Pathological stage group"

label(
  d$il17rb_z
) <- "IL17RB expression (Discovery SD units)"

dd <- datadist(
  d[
    ,
    .(
      age_years,
      sex,
      stage_binary,
      il17rb_z
    )
  ]
)

old_dd <- getOption(
  "datadist"
)

options(
  datadist = "dd"
)

fit <- cph(
  Surv(
    time,
    event
  ) ~
    age_years +
    sex +
    stage_binary +
    il17rb_z,
  data = d,
  x = TRUE,
  y = TRUE,
  surv = TRUE,
  time.inc = 60
)

surv_fun <- Survival(
  fit
)

nom <- nomogram(
  fit,
  fun = list(
    function(lp) {
      surv_fun(
        36,
        lp
      )
    },
    function(lp) {
      surv_fun(
        60,
        lp
      )
    }
  ),
  funlabel = c(
    "3-year overall survival",
    "5-year overall survival"
  ),
  lp = FALSE,
  maxscale = 100
)


# ==============================================================================
# 6. EXPORT FINAL NOMOGRAM
# ==============================================================================

png_path <- file.path(
  FIG_DIR,
  "FINAL_GSE_Discovery_binary_stage_IL17RB_nomogram_3y_5y.png"
)

png(
  png_path,
  width = 7200,
  height = 4800,
  res = 600,
  bg = "white"
)

par(col.axis = COL_BLACK, col.lab = COL_CLINICAL, fg = COL_BLACK)
plot(nom, xfrac = 0.40, cex.axis = 0.88, cex.var = 0.98)
dev.off()

options(
  datadist = old_dd
)


# ==============================================================================
# 7. EXPORT COEFFICIENTS
# ==============================================================================

beta <- as.numeric(
  coef(
    fit
  )
)

term <- names(
  coef(
    fit
  )
)

V <- as.matrix(
  vcov(
    fit
  )
)

se <- sqrt(
  diag(
    V
  )
)

z <- beta / se

p <- 2 *
  pnorm(
    abs(z),
    lower.tail = FALSE
  )

coef_table <- data.table(
  model =
    "Final nomogram: binary-stage sensitivity model",
  term = term,
  beta = beta,
  se = se,
  z = z,
  p = p,
  hr = exp(beta),
  ci_low = exp(
    beta -
      1.96 * se
  ),
  ci_high = exp(
    beta +
      1.96 * se
  )
)

fwrite(
  coef_table,
  file.path(
    TABLE_DIR,
    "02_final_binary_stage_nomogram_coefficients.csv"
  ),
  na = ""
)




# ==============================================================================
# PART D — FINAL REPORTING FIGURES / TABLES
# ==============================================================================

# Restore final paths after the integrated sub-analyses.
OUT_ROOT <- FINAL_OUT_ROOT
CORE_TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "core_model_validation")
INCREMENTAL_TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "incremental_bootstrap")
NOMOGRAM_TABLE_DIR <- file.path(FINAL_OUT_ROOT, "tables", "nomogram")
NOMOGRAM_FIG_DIR <- file.path(FINAL_OUT_ROOT, "figures", "individual", "nomogram")
TABLE_DIR <- FINAL_TABLE_DIR
FIG_DIR <- FINAL_FIG_DIR

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# Primary GSE Validation paired incremental-performance figure.
metric_labels <- c(
  delta_cindex = "Delta C-index",
  delta_auc_36 = "Delta AUC (3 years)",
  brier_improvement_36 = "Brier improvement (3 years)",
  delta_auc_60 = "Delta AUC (5 years)",
  brier_improvement_60 = "Brier improvement (5 years)"
)

inc_plot <- copy(gse_primary_boot$summary)
inc_plot[, metric_display := unname(metric_labels[metric])]
inc_plot[, metric_display := factor(metric_display, levels = rev(unname(metric_labels)))]
inc_plot[, metric_family := fifelse(
  metric == "delta_cindex",
  "C-index",
  fifelse(grepl("^delta_auc", metric), "Time-dependent AUC", "Brier improvement")
)]

p_incremental <- ggplot(
  inc_plot,
  aes(
    x = point_estimate,
    y = metric_display,
    xmin = ci_low,
    xmax = ci_high,
    colour = metric_family
  )
) +
  geom_vline(xintercept = 0, linetype = 2, colour = COL_GREY) +
  geom_errorbar(orientation = "y", width = 0.16, linewidth = 0.85) +
  geom_point(size = 3.6) +
  scale_colour_manual(values = c(
    "C-index" = COL_CLINICAL,
    "Time-dependent AUC" = COL_AUGMENTED,
    "Brier improvement" = COL_SPLINE
  )) +
  labs(
    x = "Increment after adding IL17RB (95% paired bootstrap CI)",
    y = NULL,
    colour = NULL,
    title = "Predefined GSE39582 Validation: incremental predictive performance",
    subtitle = "Frozen Discovery model; 2000 paired subject-level bootstrap replicates"
  ) +
  theme_publication()

incremental_fig <- save_plot_png(
  p_incremental,
  file.path(FIG_DIR, "GSE_Validation_incremental_performance_paired_bootstrap"),
  width = 9.3,
  height = 5.8
)

# Re-save the core individual plots with final publication styling/dimensions.
perf_final <- save_plot_png(
  p_perf,
  file.path(FIG_DIR, "GSE_model_Cindex_comparison_FINAL"),
  width = 8.6,
  height = 5.7
)

cal_final <- save_plot_png(
  p_cal,
  file.path(FIG_DIR, "GSE_calibration_3y_5y_FINAL"),
  width = 10.6,
  height = 7.6
)

dca_final <- save_plot_png(
  p_dca,
  file.path(FIG_DIR, "GSE_IPCW_decision_curves_3y_5y_FINAL"),
  width = 10.6,
  height = 7.6
)

final_nomogram <- file.path(
  NOMOGRAM_FIG_DIR,
  "FINAL_GSE_Discovery_binary_stage_IL17RB_nomogram_3y_5y.png"
)

if (!file.exists(final_nomogram)) {
  fail("Final binary-stage nomogram PNG was not generated.")
}

# Final compact reporting tables.
write_dt(
  combined_summary,
  file.path(TABLE_DIR, "01_ALL_incremental_performance_bootstrap_results.csv")
)

write_dt(
  coef_table,
  file.path(TABLE_DIR, "02_final_binary_stage_nomogram_coefficients.csv")
)

write_dt(
  overall_calibration_table,
  file.path(TABLE_DIR, "03_overall_absolute_calibration.csv")
)

write_dt(
  tcga_assess_all$performance,
  file.path(TABLE_DIR, "04_TCGA_external_model_structure_performance.csv")
)

write_dt(
  tcga_assess_all$tests,
  file.path(TABLE_DIR, "05_TCGA_external_model_structure_tests.csv")
)

write_dt(
  stage_qc,
  file.path(TABLE_DIR, "06_final_nomogram_stage_QC.csv")
)

count_check <- data.table(
  analysis = c(
    "GSE Discovery detailed-stage model",
    "GSE Validation transported model",
    "TCGA external model-structure model"
  ),
  expected_n = c(442L, 119L, 444L),
  expected_events = c(149L, 42L, 97L),
  observed_n = c(nrow(disc), nrow(val), nrow(tcga_all$data)),
  observed_events = c(
    sum(disc$event == 1L),
    sum(val$event == 1L),
    sum(tcga_all$data$event == 1L)
  )
)
count_check[, match := expected_n == observed_n & expected_events == observed_events]
write_dt(count_check, file.path(TABLE_DIR, "07_sample_count_integrity_check.csv"))
if (any(!count_check$match)) fail("Final Script 05 sample/event integrity check failed.")

analysis_manifest_final <- data.table(
  parameter = c(
    "script_version",
    "development_cohort",
    "transported_validation_cohort",
    "primary_model",
    "augmented_model",
    "transport_rule",
    "internal_bootstrap",
    "validation_bootstrap",
    "paired_incremental_bootstrap",
    "horizons",
    "metrics",
    "stage_stability_sensitivity",
    "final_nomogram_model",
    "TCGA_role",
    "TCGA_nonlinearity",
    "NRI",
    "clinical_utility_claim",
    "figure_format",
    "figure_dpi"
  ),
  value = c(
    FINAL_SCRIPT_VERSION,
    "GSE39582 Discovery",
    "GSE39582 predefined Validation",
    "age + sex + detailed pathological stage",
    "age + sex + detailed pathological stage + continuous IL17RB",
    "Discovery coefficients, age centring, IL17RB scaling and baseline hazard frozen; Validation never refitted",
    "1000 paired bootstrap replicates for optimism correction",
    "1000 bootstrap replicates for transported metric CIs",
    "2000 paired subject-level bootstrap replicates",
    "3 and 5 years",
    "Harrell C; IPCW AUC; IPCW Brier; calibration; paired incremental CIs; IPCW DCA",
    "Early=0/I/II versus Advanced=III/IV",
    "age + sex + Early/Advanced stage + continuous IL17RB",
    "Independent external model-structure assessment; not direct cross-platform absolute-risk validation",
    "Linear and 3-df spline specifications; positive-time sensitivity retained",
    "Not calculated",
    "Not established; nomogram and DCA remain exploratory",
    "PNG only",
    as.character(FIG_DPI)
  )
)
write_dt(analysis_manifest_final, file.path(TABLE_DIR, "08_analysis_manifest.csv"))

figure_manifest <- data.table(
  figure = c(
    "GSE model C-index comparison",
    "GSE Validation paired incremental performance",
    "GSE calibration 3y/5y",
    "GSE IPCW DCA 3y/5y",
    "Final binary-stage nomogram"
  ),
  path = c(perf_final, incremental_fig, cal_final, dca_final, final_nomogram),
  intended_role = c(
    "Main-paper candidate",
    "Main-paper candidate",
    "Main-paper candidate",
    "Main/supplementary candidate",
    "Main-paper candidate"
  )
)
write_dt(figure_manifest, file.path(TABLE_DIR, "09_figure_manifest.csv"))

# Copy only the two stand-alone publication candidates that do not require
# manual multi-panel collation. The other individual panels remain in outputs_05.
file.copy(
  final_nomogram,
  file.path(PUBLIC_MAIN_FIG_DIR, "Bulk_Main_Figure_05_final_binary_stage_nomogram.png"),
  overwrite = TRUE
)
file.copy(
  incremental_fig,
  file.path(PUBLIC_MAIN_FIG_DIR, "Bulk_Main_Figure_05_incremental_performance.png"),
  overwrite = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(FINAL_OUT_ROOT, "logs", "sessionInfo_final.txt")
)

# Final summary.
summary_lines <- c(
  "============================================================",
  "FINAL SCRIPT 05 COMPLETE: MODEL VALIDATION + NOMOGRAM",
  "============================================================",
  "",
  paste0("Frozen GSE MD5:  ", freeze_check[dataset == "GSE39582", observed_md5]),
  paste0("Frozen TCGA MD5: ", freeze_check[dataset == "TCGA-COAD", observed_md5]),
  "",
  paste0("GSE Discovery: N=", nrow(disc), ", events=", sum(disc$event == 1L)),
  paste0("GSE Validation: N=", nrow(val), ", events=", sum(val$event == 1L)),
  paste0("Discovery nested LRT adding IL17RB: P=", fmt_p(development_lrt$lrt_p)),
  paste0(
    "Discovery apparent C-index: Clinical=",
    format(round(disc_performance[model == "Clinical", cindex], 3), nsmall = 3),
    "; Clinical+IL17RB=",
    format(round(disc_performance[model == "Clinical + IL17RB", cindex], 3), nsmall = 3)
  ),
  paste0(
    "Validation transported C-index: Clinical=",
    format(round(val_performance[model == "Clinical", cindex], 3), nsmall = 3),
    "; Clinical+IL17RB=",
    format(round(val_performance[model == "Clinical + IL17RB", cindex], 3), nsmall = 3)
  ),
  "",
  "Primary paired incremental GSE Validation results:"
)

for (i in seq_len(nrow(gse_primary_boot$summary))) {
  rr <- gse_primary_boot$summary[i]
  summary_lines <- c(
    summary_lines,
    paste0(
      rr$metric,
      ": point=", format(round(rr$point_estimate, 3), nsmall = 3),
      ", 95% CI [", format(round(rr$ci_low, 3), nsmall = 3),
      ", ", format(round(rr$ci_high, 3), nsmall = 3), "]"
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "Final nomogram: Early=0/I/II; Advanced=III/IV; 3- and 5-year OS",
  paste0("Discovery Stage 0: N=", stage_qc[stage_original == "0", n],
         ", deaths=", stage_qc[stage_original == "0", deaths]),
  "",
  paste0("TCGA external model-structure: N=", nrow(tcga_all$data),
         ", events=", sum(tcga_all$data$event == 1L)),
  paste0("TCGA spline-vs-linear test: P=",
         fmt_p(tcga_assess_all$tests[comparison == "Spline vs linear IL17RB", p])),
  "",
  "Analysis notes:",
  "- GSE Validation is never refitted.",
  "- Incremental predictive gains are modest; paired CIs crossing zero indicate uncertainty.",
  "- Validation calibration may be reasonable in absolute terms while risk dispersion remains imperfect.",
  "- DCA differences are threshold dependent and do not establish clinical utility.",
  "- TCGA is not direct cross-platform absolute-risk validation.",
  "- Cross-platform frozen-score transport is discrimination-only sensitivity.",
  "- The binary-stage nomogram avoids sparse Stage-0 graphical instability but does not replace primary detailed-stage inference.",
  "- No NRI and no outcome-derived IL17RB cut-point were used.",
  "",
  "Canonical individual publication PNGs are in outputs_05/figures/individual/final_reporting/ and outputs_05/figures/individual/nomogram/.",
  "============================================================"
)

writeLines(summary_lines, file.path(FINAL_OUT_ROOT, "SCRIPT05_FINAL_SUMMARY.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")
cat("\nScript 05 finished successfully.\n")
