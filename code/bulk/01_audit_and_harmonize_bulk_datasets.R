#!/usr/bin/env Rscript

# ==============================================================================
# 01_audit_and_harmonize_bulk_datasets_v3.R
#
# IL17RB colon cancer manuscript reanalysis
#
# PURPOSE
# -------
# This script performs AUDIT + HARMONISATION ONLY for:
#   1) GSE39582 (Affymetrix GPL570)
#   2) TCGA-COAD (GDC STAR-Counts)
#
#
# PRINCIPAL OUTPUTS
# -----------------
#   harmonized_data/GSE39582_clean_harmonized.rds
#   harmonized_data/TCGA_COAD_clean_harmonized.rds
#
# These two frozen RDS objects are intended to be the sole data inputs for
# subsequent bulk-analysis scripts.
#
# EXPECTED PROJECT LAYOUT
# -----------------------
# Bulk_Reanalysis_Final/
#   GSE39582/
#     GSE39582_series_matrix.csv
#     GPL570-tbl-1.txt
#   TCGA/
#     ... original GDC files and subfolders ...
#   harmonized_data/
#   outputs_01/
#     tables/
#     logs/
#   scripts/
#     01_audit_and_harmonize_bulk_datasets_v3.R
#
# Run this script with Bulk_Reanalysis_Final set as the RStudio working directory.
# ==============================================================================


# ==============================================================================
# 0. CONFIGURATION
# ==============================================================================

options(stringsAsFactors = FALSE, scipen = 999)

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

GSE_DIR  <- file.path(PROJECT_ROOT, "GSE39582")
TCGA_DIR <- file.path(PROJECT_ROOT, "TCGA")

GSE_MATRIX_FILE <- file.path(GSE_DIR, "GSE39582_series_matrix.csv")
GPL570_FILE     <- file.path(GSE_DIR, "GPL570-tbl-1.txt")

OUTPUT01_DIR <- file.path(PROJECT_ROOT, "outputs_01")
AUDIT_DIR  <- file.path(OUTPUT01_DIR, "tables")
HARM_DIR   <- file.path(PROJECT_ROOT, "harmonized_data")
LOG_DIR    <- file.path(OUTPUT01_DIR, "logs")

dir.create(OUTPUT01_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(AUDIT_DIR,    recursive = TRUE, showWarnings = FALSE)
dir.create(HARM_DIR,     recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR,      recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(LOG_DIR, "audit_log.txt")
cat("", file = LOG_FILE)

# Known repository expectations from the pre-analysis audit.
EXPECTED_GSE_SAMPLES       <- 585L
EXPECTED_GSE_PROBES        <- 54675L
EXPECTED_TCGA_STAR_FILES   <- 524L
EXPECTED_TCGA_PRIMARY      <- 481L
EXPECTED_TCGA_NORMAL       <- 41L
EXPECTED_TCGA_RECURRENT    <- 1L
EXPECTED_TCGA_METASTATIC   <- 1L

# Strict audit gates.
# TRUE means the script stops rather than creating a "frozen" object if a known
# source-data integrity check fails.
STRICT_EXPECTED_GSE_COUNTS <- TRUE
STRICT_EXPECTED_TCGA_FILESET <- TRUE
VERIFY_STAR_MD5 <- TRUE
STRICT_MD5 <- TRUE

# Primary GSE probe-collapsing rule:
#   - probes mapping to >1 distinct gene are excluded from gene-level collapse
#   - multiple unambiguous probes for the same gene are collapsed by the
#     within-sample median
GSE_MULTI_PROBE_RULE <- "median"

# Primary TCGA expression representation for future expression/prognostic work.
# Raw counts and untransformed TPM are also retained.
TCGA_PRIMARY_EXPRESSION <- "log2(TPM+1)"

# Prespecified IL-17 family aliases. IL25 is the current symbol for IL17E.
IL17_ALIASES <- list(
  IL17A  = c("IL17A"),
  IL17B  = c("IL17B"),
  IL17C  = c("IL17C"),
  IL17D  = c("IL17D"),
  IL25   = c("IL25", "IL17E"),
  IL17F  = c("IL17F"),
  IL17RA = c("IL17RA"),
  IL17RB = c("IL17RB"),
  IL17RC = c("IL17RC"),
  IL17RD = c("IL17RD"),
  IL17RE = c("IL17RE")
)


# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_packages <- c("data.table", "matrixStats")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  message("Installing missing CRAN packages: ",
          paste(missing_packages, collapse = ", "))
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
})


# ==============================================================================
# 2. GENERAL HELPERS
# ==============================================================================

log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  cat(msg, "\n", file = LOG_FILE, append = TRUE)
}

fail <- function(...) {
  msg <- paste0(...)
  log_msg("ERROR: ", msg)
  stop(msg, call. = FALSE)
}

warn_log <- function(...) {
  msg <- paste0(...)
  log_msg("WARNING: ", msg)
  warning(msg, call. = FALSE, immediate. = TRUE)
}

check_exists <- function(path, label) {
  if (!file.exists(path) && !dir.exists(path)) {
    fail(label, " not found: ", path)
  }
}

clean_names <- function(x) {
  y <- tolower(trimws(x))
  y <- gsub("[^a-z0-9]+", "_", y)
  y <- gsub("^_+|_+$", "", y)
  make.unique(y, sep = "_dup")
}

# Normalise metadata keys/labels without forcing uniqueness across observations.
clean_key <- function(x) {
  y <- tolower(trimws(as.character(x)))
  y <- gsub("[^a-z0-9]+", "_", y)
  y <- gsub("^_+|_+$", "", y)
  y
}

clean_missing <- function(x) {
  x <- as.character(x)
  x <- trimws(x)

  # Some GDC exports contain missing tokens with a literal leading/trailing
  # apostrophe or quotation mark (for example "'--").  Strip ONLY such outer
  # quote characters for the missing-token check; ordinary internal
  # apostrophes in genuine text are unaffected.
  x_check <- gsub("^[\"']+|[\"']+$", "", x)
  x_check <- trimws(x_check)

  bad <- is.na(x) |
    x_check == "" |
    tolower(x_check) %in% c(
      "na", "n/a", "nan", "null", "none", "--", "---",
      "not reported", "not available", "unknown",
      "[not available]", "[not applicable]",
      "[not evaluated]", "[unknown]"
    )

  # For non-missing values, also remove accidental outer quote characters so
  # harmonised fields do not retain export artefacts.
  x[!bad] <- x_check[!bad]
  x[bad] <- NA_character_
  x
}

normalise_binary_event <- function(x) {
  z <- tolower(clean_missing(x))
  out <- rep(NA_integer_, length(z))

  out[z %in% c(
    "1", "yes", "y", "true", "event", "dead", "deceased",
    "relapse", "recurred", "progressed"
  )] <- 1L

  out[z %in% c(
    "0", "no", "n", "false", "censored", "alive", "living",
    "no event", "no relapse", "disease free"
  )] <- 0L

  out
}

normalise_yes_no <- function(x) {
  z <- tolower(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("1", "yes", "y", "true", "treated")] <- "Yes"
  out[z %in% c("0", "no", "n", "false", "untreated")] <- "No"
  out
}

normalise_sex <- function(x) {
  z <- tolower(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("female", "f")] <- "Female"
  out[z %in% c("male", "m")] <- "Male"
  out
}

normalise_stage_group <- function(x) {
  z <- toupper(clean_missing(x))
  z <- gsub("^STAGE\\s*", "", z)
  z <- gsub("\\.0$", "", z)

  out <- rep(NA_character_, length(z))
  out[z %in% c("0", "IS")] <- "0"
  out[grepl("^IV($|[ABC])", z)] <- "IV"
  out[grepl("^III($|[ABC])", z)] <- "III"
  out[grepl("^II($|[ABC])", z)] <- "II"
  out[grepl("^I($|[ABC])", z)] <- "I"
  out[z == "4"] <- "IV"
  out[z == "3"] <- "III"
  out[z == "2"] <- "II"
  out[z == "1"] <- "I"
  out
}

normalise_t_group <- function(x) {
  z <- toupper(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[grepl("^TIS$", z)] <- "Tis"
  out[grepl("^T0($|[^0-9])", z)] <- "T0"
  out[grepl("^T1", z)] <- "T1"
  out[grepl("^T2", z)] <- "T2"
  out[grepl("^T3", z)] <- "T3"
  out[grepl("^T4", z)] <- "T4"
  out
}

normalise_n_group <- function(x) {
  z <- toupper(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[grepl("^N0", z)] <- "N0"
  out[grepl("^N1", z)] <- "N1"
  out[grepl("^N2", z)] <- "N2"
  out[grepl("^N3", z)] <- "N3"
  # NX/N+ and other non-specific categories remain NA for grouped modelling.
  out
}

normalise_m_group <- function(x) {
  z <- toupper(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[grepl("^M0", z)] <- "M0"
  out[grepl("^M1", z)] <- "M1"
  # MX/unknown remains NA for grouped modelling.
  out
}

normalise_mmr <- function(x) {
  z <- toupper(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("PMMR", "P-MMR", "MMRP", "PROFICIENT", "MSS")] <- "pMMR"
  out[z %in% c("DMMR", "D-MMR", "MMRD", "DEFICIENT", "MSI-H", "MSIH")] <- "dMMR"
  out
}

normalise_mutation_status <- function(x) {
  z <- toupper(clean_missing(x))
  out <- rep(NA_character_, length(z))
  out[z %in% c("M", "MUT", "MUTANT", "MUTATED", "1")] <- "Mutant"
  out[z %in% c("WT", "WILD-TYPE", "WILDTYPE", "WILD TYPE", "0")] <- "Wild-type"
  out
}

safe_numeric <- function(x) {
  x <- clean_missing(x)
  suppressWarnings(as.numeric(gsub(",", "", x, fixed = TRUE)))
}

first_nonmissing <- function(x) {
  x <- clean_missing(x)
  x <- x[!is.na(x)]
  if (length(x) == 0L) NA_character_ else x[1L]
}

max_nonmissing_numeric <- function(x) {
  x <- safe_numeric(x)
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

pick_col <- function(dt, candidates = character(), regex = NULL,
                     required = FALSE, label = "column") {
  nms <- names(dt)

  exact <- candidates[candidates %in% nms]
  if (length(exact) > 0L) return(exact[1L])

  if (!is.null(regex)) {
    hit <- grep(regex, nms, value = TRUE, ignore.case = TRUE)
    if (length(hit) > 0L) return(hit[1L])
  }

  if (required) {
    fail("Could not identify required ", label,
         ". Available columns include: ",
         paste(head(nms, 30L), collapse = ", "))
  }

  NA_character_
}

coalesce_columns <- function(dt, candidates) {
  candidates <- candidates[candidates %in% names(dt)]
  if (length(candidates) == 0L) {
    return(rep(NA_character_, nrow(dt)))
  }

  out <- rep(NA_character_, nrow(dt))
  for (nm in candidates) {
    v <- clean_missing(dt[[nm]])
    take <- is.na(out) & !is.na(v)
    out[take] <- v[take]
  }
  out
}

normalise_tcga_patient_id <- function(x) {
  x <- clean_missing(x)
  out <- x

  tcga <- grepl("^TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}", x)
  out[tcga] <- substr(x[tcga], 1L, 12L)
  out
}

relative_path <- function(path, root) {
  p <- normalizePath(path, winslash = "/", mustWork = FALSE)
  r <- normalizePath(root, winslash = "/", mustWork = FALSE)
  prefix <- paste0(r, "/")
  ifelse(startsWith(p, prefix), substring(p, nchar(prefix) + 1L), basename(p))
}

write_dt <- function(x, path) {
  data.table::fwrite(as.data.table(x), path, na = "")
  log_msg("Wrote: ", relative_path(path, PROJECT_ROOT))
}

md5_table <- function(paths, dataset = NA_character_) {
  paths <- unique(paths[file.exists(paths)])
  if (length(paths) == 0L) {
    return(data.table())
  }
  sums <- tools::md5sum(paths)
  data.table(
    dataset = dataset,
    file_name = basename(paths),
    file_path = normalizePath(paths, winslash = "/", mustWork = TRUE),
    md5 = unname(sums),
    size_bytes = file.info(paths)$size
  )
}

detect_delimiter <- function(line) {
  n_tab <- lengths(regmatches(line, gregexpr("\t", line, fixed = TRUE)))
  n_com <- lengths(regmatches(line, gregexpr(",", line, fixed = TRUE)))
  if (n_tab > n_com) "\t" else ","
}

find_recursive <- function(root, pattern) {
  x <- list.files(root, recursive = TRUE, full.names = TRUE,
                  all.files = FALSE)
  x[grepl(pattern, basename(x), ignore.case = TRUE, perl = TRUE)]
}

choose_one_file <- function(paths, label, preferred_basename = NULL,
                            required = TRUE) {
  paths <- unique(paths[file.exists(paths)])

  if (!is.null(preferred_basename)) {
    preferred <- paths[
      tolower(basename(paths)) == tolower(preferred_basename)
    ]
    if (length(preferred) == 1L) return(preferred)
    if (length(preferred) > 1L) {
      fail("Multiple files named ", preferred_basename,
           " were found while locating ", label, ":\n",
           paste(preferred, collapse = "\n"))
    }
  }

  if (length(paths) == 1L) return(paths)

  if (length(paths) == 0L) {
    if (required) fail("Could not locate ", label, ".")
    return(NA_character_)
  }

  fail("Multiple candidate files found for ", label,
       ". Please retain/rename the intended original file unambiguously:\n",
       paste(paths, collapse = "\n"))
}

file_inventory <- function(root, dataset) {
  paths <- list.files(root, recursive = TRUE, full.names = TRUE,
                      all.files = FALSE, include.dirs = FALSE)
  if (length(paths) == 0L) return(data.table())

  info <- file.info(paths)

  out <- data.table(
    dataset = dataset,
    file_name = basename(paths),
    relative_path = vapply(paths, relative_path, character(1), root = root),
    full_path = normalizePath(paths, winslash = "/", mustWork = FALSE),
    size_bytes = info$size,
    modified_time = as.character(info$mtime),
    extension = tolower(tools::file_ext(paths))
  )

  if (dataset == "TCGA-COAD") {
    rel <- tolower(out$relative_path)
    bn  <- tolower(out$file_name)

    out[, category := fcase(
      grepl("\\.rna_seq\\.augmented_star_gene_counts\\.tsv$", bn),
        "GDC_STAR_counts",
      grepl("^gdc_manifest.*\\.txt$", bn),
        "GDC_manifest",
      grepl("^gdc_sample_sheet.*\\.tsv$", bn),
        "GDC_sample_sheet",
      grepl("^metadata.*\\.json$", bn),
        "GDC_repository_metadata",
      grepl("^files-table.*\\.tsv$", bn),
        "GDC_files_table",
      grepl("clinical\\.cohort|(^|/)clinical\\.tsv$|follow_up\\.tsv$|exposure\\.tsv$|family_history\\.tsv$|pathology_detail\\.tsv$", rel),
        "GDC_clinical_export",
      grepl("biospecimen\\.cohort|(^|/)sample\\.tsv$|aliquot\\.tsv$|analyte\\.tsv$|portion\\.tsv$|slide\\.tsv$", rel),
        "GDC_biospecimen_export",
      grepl("\\.(maf|maf\\.gz)$|somatic|mutation", bn),
        "molecular_mutation_candidate",
      grepl("microsatellite|(^|[_\\.-])msi([_\\.-]|$)|mmr", bn),
        "molecular_MSI_MMR_candidate",
      grepl("copy.?number|(^|[_\\.-])cnv([_\\.-]|$)", bn),
        "molecular_CNV_candidate",
      grepl("cms", bn),
        "molecular_CMS_candidate",
      grepl("\\.r$", bn),
        "previous_R_script",
      grepl("\\.(png|jpg|jpeg|tif|tiff|pdf)$", bn),
        "previous_figure_or_document",
      grepl("cleaned|sorting|geneexpression", bn),
        "previous_derived_dataset",
      default = "other"
    )]

    out[, use_in_new_pipeline := category %in% c(
      "GDC_STAR_counts",
      "GDC_manifest",
      "GDC_sample_sheet",
      "GDC_repository_metadata",
      "GDC_files_table",
      "GDC_clinical_export",
      "GDC_biospecimen_export"
    )]
  } else {
    out[, category := fifelse(
      file_name == "GSE39582_series_matrix.csv",
      "GEO_series_matrix",
      fifelse(file_name == "GPL570-tbl-1.txt",
              "GEO_platform_annotation", "other")
    )]
    out[, use_in_new_pipeline := category %in%
          c("GEO_series_matrix", "GEO_platform_annotation")]
  }

  out[]
}


# ==============================================================================
# 3. VERIFY PROJECT LAYOUT
# ==============================================================================

log_msg("============================================================")
log_msg("IL17RB BULK REANALYSIS: AUDIT + HARMONISATION")
log_msg("============================================================")
log_msg("Project root: ", PROJECT_ROOT)
log_msg("Script 01 tables directory: ", AUDIT_DIR)
log_msg("Script 01 logs directory: ", LOG_DIR)
log_msg("Harmonized-data directory: ", HARM_DIR)

check_exists(GSE_DIR, "GSE39582 folder")
check_exists(TCGA_DIR, "TCGA folder")
check_exists(GSE_MATRIX_FILE, "GSE39582 Series Matrix CSV")
check_exists(GPL570_FILE, "GPL570 annotation file")

gse_inventory  <- file_inventory(GSE_DIR, "GSE39582")
tcga_inventory <- file_inventory(TCGA_DIR, "TCGA-COAD")

write_dt(gse_inventory,  file.path(AUDIT_DIR, "GSE39582_input_file_inventory.csv"))
write_dt(tcga_inventory, file.path(AUDIT_DIR, "TCGA_input_file_inventory.csv"))


# ==============================================================================
# 4. GSE39582: READ AND AUDIT SERIES MATRIX
# ==============================================================================

log_msg("")
log_msg("---- GSE39582: locating expression-table header ----")

gse_head <- readLines(GSE_MATRIX_FILE, n = 500L, warn = FALSE)

header_hits <- grep(
  '^\\s*"?ID_REF"?[,\t]',
  gse_head,
  ignore.case = TRUE,
  perl = TRUE
)

if (length(header_hits) == 0L) {
  begin_hit <- grep("series_matrix_table_begin", gse_head,
                    ignore.case = TRUE)
  if (length(begin_hit) > 0L && begin_hit[1L] < length(gse_head)) {
    header_hits <- begin_hit[1L] + 1L
  }
}

if (length(header_hits) == 0L) {
  fail("Could not locate the ID_REF expression-table header in ",
       GSE_MATRIX_FILE)
}

gse_header_line <- header_hits[1L]
gse_sep <- detect_delimiter(gse_head[gse_header_line])

log_msg("GSE expression-table header line: ", gse_header_line)
log_msg("Detected GSE delimiter: ",
        ifelse(gse_sep == "\t", "TAB", "COMMA"))

gse_expr_dt <- fread(
  GSE_MATRIX_FILE,
  skip = gse_header_line - 1L,
  sep = gse_sep,
  header = TRUE,
  data.table = TRUE,
  check.names = FALSE,
  na.strings = c("", "NA", "NaN", "null")
)

if (ncol(gse_expr_dt) < 2L) {
  fail("GSE expression table has fewer than two columns.")
}

setnames(gse_expr_dt, 1L, "ID_REF")
gse_expr_dt[, ID_REF := clean_missing(ID_REF)]

# Remove GEO table-end markers or malformed trailing rows.
gse_expr_dt <- gse_expr_dt[
  !is.na(ID_REF) &
    nzchar(ID_REF) &
    !grepl("^!", ID_REF)
]

gse_sample_ids <- names(gse_expr_dt)[-1L]

# Convert expression columns to numeric.
for (j in seq_along(gse_sample_ids)) {
  set(
    gse_expr_dt,
    j = gse_sample_ids[j],
    value = suppressWarnings(as.numeric(gse_expr_dt[[gse_sample_ids[j]]]))
  )
}

gse_probe_ids <- gse_expr_dt$ID_REF

if (anyDuplicated(gse_sample_ids)) {
  fail("Duplicated GSE sample IDs detected in the expression header.")
}

if (anyDuplicated(gse_probe_ids)) {
  fail("Duplicated GSE probe IDs detected in the expression table.")
}

n_gse_samples <- length(gse_sample_ids)
n_gse_probes  <- length(gse_probe_ids)

log_msg("GSE39582 expression samples detected: ", n_gse_samples)
log_msg("GSE39582 probes detected: ", n_gse_probes)

if (n_gse_samples != EXPECTED_GSE_SAMPLES) {
  msg <- paste0(
    "GSE sample count is ", n_gse_samples,
    "; expected repository count is ", EXPECTED_GSE_SAMPLES, "."
  )
  if (STRICT_EXPECTED_GSE_COUNTS) fail(msg) else warn_log(msg)
}

if (n_gse_probes != EXPECTED_GSE_PROBES) {
  msg <- paste0(
    "GSE probe count is ", n_gse_probes,
    "; expected repository count is ", EXPECTED_GSE_PROBES, "."
  )
  if (STRICT_EXPECTED_GSE_COUNTS) fail(msg) else warn_log(msg)
}

gse_probe_expression <- as.matrix(gse_expr_dt[, -1L])
storage.mode(gse_probe_expression) <- "double"
rownames(gse_probe_expression) <- gse_probe_ids
colnames(gse_probe_expression) <- gse_sample_ids

rm(gse_expr_dt)
gc()


# ==============================================================================
# 5. GSE39582: PARSE RAW + CHARACTERISTIC METADATA
# ==============================================================================

log_msg("")
log_msg("---- GSE39582: parsing GEO phenotype metadata ----")

gse_meta_lines <- readLines(
  GSE_MATRIX_FILE,
  n = gse_header_line - 1L,
  warn = FALSE
)

meta_tmp <- tempfile(fileext = ifelse(gse_sep == "\t", ".tsv", ".csv"))
writeLines(gse_meta_lines, meta_tmp, useBytes = TRUE)

gse_meta_raw <- fread(
  meta_tmp,
  sep = gse_sep,
  header = FALSE,
  fill = TRUE,
  quote = "\"",
  data.table = TRUE,
  na.strings = c("", "NA")
)
unlink(meta_tmp)

if (nrow(gse_meta_raw) == 0L) {
  fail("No GSE metadata rows were parsed before the expression table.")
}

# Ensure enough columns for all samples plus the metadata-key column.
needed_meta_cols <- 1L + n_gse_samples

if (ncol(gse_meta_raw) < needed_meta_cols) {
  for (k in seq_len(needed_meta_cols - ncol(gse_meta_raw))) {
    gse_meta_raw[[paste0("PAD_", k)]] <- NA_character_
  }
}

if (ncol(gse_meta_raw) > needed_meta_cols) {
  extra_nonempty <- gse_meta_raw[, lapply(.SD, function(x)
    any(!is.na(clean_missing(x)))), .SDcols = (needed_meta_cols + 1L):ncol(gse_meta_raw)]
  if (any(unlist(extra_nonempty))) {
    warn_log(
      "GSE metadata parsing produced extra non-empty columns beyond the ",
      "expected sample count. The first ", needed_meta_cols,
      " columns will be used; inspect the raw file if metadata look misaligned."
    )
  }
  gse_meta_raw <- gse_meta_raw[, seq_len(needed_meta_cols), with = FALSE]
}

setnames(gse_meta_raw, c("metadata_key", gse_sample_ids))
gse_meta_raw[, metadata_key := clean_missing(metadata_key)]
gse_meta_raw <- gse_meta_raw[!is.na(metadata_key)]

# Keep a unique row identifier because GEO repeats !Sample_characteristics_ch1.
gse_meta_raw[, metadata_occurrence := seq_len(.N), by = metadata_key]
gse_meta_raw[, metadata_row_id :=
               paste0(gsub("^!", "", metadata_key), "__", metadata_occurrence)]

# Direct sample-level GEO metadata.
direct_meta_rows <- gse_meta_raw[
  grepl("^!Sample_", metadata_key) &
    !grepl("^!Sample_characteristics", metadata_key)
]

direct_long <- data.table()

if (nrow(direct_meta_rows) > 0L) {
  direct_long <- melt(
    direct_meta_rows,
    id.vars = c("metadata_key", "metadata_occurrence", "metadata_row_id"),
    measure.vars = gse_sample_ids,
    variable.name = "sample_id",
    value.name = "value"
  )
  direct_long[, value := clean_missing(value)]
  direct_long <- direct_long[!is.na(value)]
  direct_long[, key_clean := clean_key(gsub("^!Sample_", "", metadata_key))]

  direct_wide <- dcast(
    direct_long,
    sample_id ~ key_clean,
    value.var = "value",
    fun.aggregate = function(z) {
      z <- unique(clean_missing(z))
      z <- z[!is.na(z)]
      if (length(z) == 0L) NA_character_ else paste(z, collapse = " | ")
    }
  )
} else {
  direct_wide <- data.table(sample_id = gse_sample_ids)
}

# Parse key:value fields from repeated !Sample_characteristics_ch1 rows.
char_rows <- gse_meta_raw[grepl("^!Sample_characteristics", metadata_key)]

char_long_list <- vector("list", nrow(char_rows))

if (nrow(char_rows) > 0L) {
  for (i in seq_len(nrow(char_rows))) {
    vals <- unlist(char_rows[i, ..gse_sample_ids], use.names = FALSE)
    vals <- clean_missing(vals)

    pos <- regexpr(":", vals, fixed = TRUE)

    key <- rep(paste0("characteristic_", i), length(vals))
    value <- vals

    has_colon <- !is.na(vals) & pos > 0L
    key[has_colon] <- trimws(substr(vals[has_colon], 1L,
                                    pos[has_colon] - 1L))
    value[has_colon] <- trimws(substr(
      vals[has_colon],
      pos[has_colon] + 1L,
      nchar(vals[has_colon])
    ))

    char_long_list[[i]] <- data.table(
      sample_id = gse_sample_ids,
      source_row = char_rows$metadata_row_id[i],
      key_raw = key,
      key_clean = clean_key(key),
      value = clean_missing(value)
    )
  }

  char_long <- rbindlist(char_long_list, fill = TRUE)
  char_long <- char_long[!is.na(value)]

  char_wide <- dcast(
    char_long,
    sample_id ~ key_clean,
    value.var = "value",
    fun.aggregate = function(z) {
      z <- unique(clean_missing(z))
      z <- z[!is.na(z)]
      if (length(z) == 0L) NA_character_ else paste(z, collapse = " | ")
    }
  )
} else {
  char_long <- data.table(
    sample_id = character(),
    source_row = character(),
    key_raw = character(),
    key_clean = character(),
    value = character()
  )
  char_wide <- data.table(sample_id = gse_sample_ids)
}

gse_metadata <- data.table(sample_id = gse_sample_ids)
gse_metadata <- merge(gse_metadata, direct_wide, by = "sample_id", all.x = TRUE)
gse_metadata <- merge(gse_metadata, char_wide, by = "sample_id", all.x = TRUE)

# Restore expression-column order.
gse_metadata <- gse_metadata[match(gse_sample_ids, sample_id)]

# Create an auditable metadata dictionary.
gse_metadata_dictionary <- unique(char_long[, .(
  key_raw,
  key_clean
)])
if (nrow(gse_metadata_dictionary) > 0L) {
  gse_metadata_dictionary[, n_nonmissing := vapply(
    key_clean,
    function(k) {
      if (!k %in% names(gse_metadata)) return(0L)
      sum(!is.na(clean_missing(gse_metadata[[k]])))
    },
    integer(1)
  )]
}

# Standardised clinical fields for downstream work.  The original parsed GEO
# columns remain in the metadata; these fields provide one explicit, reproducible
# analysis convention.
gse_metadata[, age_raw := coalesce_columns(.SD, c(
  "age_at_diagnosis_year", "age", "age_years",
  "age_at_diagnosis", "age_at_index"
))]

gse_metadata[, sex_raw := coalesce_columns(.SD, c(
  "sex", "gender"
))]

gse_metadata[, stage_raw := coalesce_columns(.SD, c(
  "tnm_stage", "stage", "ajcc_stage", "ajcc_pathologic_stage",
  "tumor_stage", "tumour_stage"
))]

gse_metadata[, t_raw := coalesce_columns(.SD, c(
  "tnm_t", "pathologic_t", "pathological_t", "ajcc_t"
))]

gse_metadata[, n_raw := coalesce_columns(.SD, c(
  "tnm_n", "pathologic_n", "pathological_n", "ajcc_n"
))]

gse_metadata[, m_raw := coalesce_columns(.SD, c(
  "tnm_m", "pathologic_m", "pathological_m", "ajcc_m"
))]

gse_metadata[, treatment_raw := coalesce_columns(.SD, c(
  "chemotherapy_adjuvant", "adjuvant_chemotherapy",
  "chemotherapy", "chemo", "treatment"
))]

gse_metadata[, treatment_type_raw := coalesce_columns(.SD, c(
  "chemotherapy_adjuvant_type", "adjuvant_chemotherapy_type",
  "chemotherapy_type", "treatment_type"
))]

gse_metadata[, os_time_raw := coalesce_columns(.SD, c(
  "os_delay_months", "os_time", "overall_survival_time",
  "overall_survival", "survival_time", "survival"
))]

gse_metadata[, os_event_raw := coalesce_columns(.SD, c(
  "os_event", "overall_survival_event", "death_event",
  "vital_status"
))]

gse_metadata[, rfs_time_raw := coalesce_columns(.SD, c(
  "rfs_delay", "rfs_time", "relapse_free_survival_time",
  "dfs_time", "disease_free_survival_time"
))]

gse_metadata[, rfs_event_raw := coalesce_columns(.SD, c(
  "rfs_event", "relapse_event", "dfs_event",
  "disease_free_survival_event", "recurrence"
))]

# Preserve key deposited fields before standardising convenience variables.
if ("sex" %in% names(gse_metadata)) {
  gse_metadata[, sex_deposited := clean_missing(sex)]
}
if ("os_event" %in% names(gse_metadata)) {
  gse_metadata[, os_event_deposited := clean_missing(os_event)]
}
if ("rfs_event" %in% names(gse_metadata)) {
  gse_metadata[, rfs_event_deposited := clean_missing(rfs_event)]
}
if ("mmr_status" %in% names(gse_metadata)) {
  gse_metadata[, mmr_status_deposited := clean_missing(mmr_status)]
}
if ("kras_mutation" %in% names(gse_metadata)) {
  gse_metadata[, kras_mutation_deposited := clean_missing(kras_mutation)]
}
if ("braf_mutation" %in% names(gse_metadata)) {
  gse_metadata[, braf_mutation_deposited := clean_missing(braf_mutation)]
}
if ("chemotherapy_adjuvant" %in% names(gse_metadata)) {
  gse_metadata[, chemotherapy_adjuvant_deposited :=
                 clean_missing(chemotherapy_adjuvant)]
}

gse_metadata[, age_years := safe_numeric(age_raw)]
gse_metadata[, sex := normalise_sex(sex_raw)]
gse_metadata[, stage := clean_missing(stage_raw)]
gse_metadata[, stage_group := normalise_stage_group(stage_raw)]
gse_metadata[, pathologic_T := normalise_t_group(t_raw)]
gse_metadata[, pathologic_N := normalise_n_group(n_raw)]
gse_metadata[, pathologic_M := normalise_m_group(m_raw)]

gse_metadata[, adjuvant_chemotherapy := normalise_yes_no(treatment_raw)]
gse_metadata[, adjuvant_chemotherapy_type := clean_missing(treatment_type_raw)]

gse_metadata[, os_time_months := safe_numeric(os_time_raw)]
gse_metadata[, os_event := normalise_binary_event(os_event_raw)]
gse_metadata[, os_eligible :=
               !is.na(os_event) &
               !is.na(os_time_months) &
               os_time_months >= 0]

gse_metadata[, rfs_time_months := safe_numeric(rfs_time_raw)]
gse_metadata[, rfs_event := normalise_binary_event(rfs_event_raw)]
gse_metadata[, rfs_eligible :=
               !is.na(rfs_event) &
               !is.na(rfs_time_months) &
               rfs_time_months >= 0]

# Molecular covariates already deposited with GSE39582.
if ("mmr_status_deposited" %in% names(gse_metadata)) {
  gse_metadata[, mmr_status := normalise_mmr(mmr_status_deposited)]
}
if ("kras_mutation_deposited" %in% names(gse_metadata)) {
  gse_metadata[, kras_status :=
                 normalise_mutation_status(kras_mutation_deposited)]
} else {
  gse_metadata[, kras_status := NA_character_]
}
if ("braf_mutation_deposited" %in% names(gse_metadata)) {
  gse_metadata[, braf_status :=
                 normalise_mutation_status(braf_mutation_deposited)]
} else {
  gse_metadata[, braf_status := NA_character_]
}

# Backward-compatible aliases retained in the object, but RFS is the preferred
# deposited endpoint name for GSE39582.
gse_metadata[, dfs_time_raw := rfs_time_raw]
gse_metadata[, dfs_event_raw := rfs_event_raw]

# Conservative tissue/cohort classification using all deposited metadata text.
meta_text_cols <- setdiff(names(gse_metadata), "sample_id")
gse_text <- apply(
  as.data.frame(gse_metadata[, ..meta_text_cols]),
  1L,
  function(z) paste(clean_missing(z), collapse = " | ")
)
gse_text <- tolower(gse_text)

gse_metadata[, tissue_class := fifelse(
  grepl("non[- _]?tumou?r|normal mucosa|normal tissue|healthy|adjacent normal",
        gse_text, perl = TRUE),
  "Non-tumour",
  fifelse(
    grepl("tumou?r|carcinoma|cancer", gse_text, perl = TRUE),
    "Tumour",
    "Unclassified"
  )
)]

gse_metadata[, cohort_label := fifelse(
  grepl("discovery", gse_text),
  "Discovery",
  fifelse(grepl("validation", gse_text),
          "Validation", "Unclassified")
)]

# --------------------------------------------------------------------------
# GSE39582 paired tumour-normal linkage.
#
# In the deposited metadata, non-tumour samples can contain a
# 'dependancy_sample' value pointing to the corresponding tumour's CIT title.
# We create a pair ID ONLY when that explicit deposited link exists.
# --------------------------------------------------------------------------
gse_metadata[, pair_target_tumour_id :=
               if ("dependancy_sample" %in% names(gse_metadata)) {
                 clean_missing(dependancy_sample)
               } else {
                 NA_character_
               }]

gse_title <- if ("title" %in% names(gse_metadata)) {
  clean_missing(gse_metadata$title)
} else {
  rep(NA_character_, nrow(gse_metadata))
}

linked_tumour_ids <- unique(
  gse_metadata[
    tissue_class == "Non-tumour" &
      !is.na(pair_target_tumour_id),
    pair_target_tumour_id
  ]
)

gse_metadata[, patient_pair_id := fifelse(
  tissue_class == "Non-tumour" & !is.na(pair_target_tumour_id),
  pair_target_tumour_id,
  fifelse(
    tissue_class == "Tumour" &
      !is.na(gse_title) &
      gse_title %in% linked_tumour_ids,
    gse_title,
    NA_character_
  )
)]

gse_metadata[, paired_role := fifelse(
  !is.na(patient_pair_id) & tissue_class == "Tumour",
  "Tumour",
  fifelse(
    !is.na(patient_pair_id) & tissue_class == "Non-tumour",
    "Non-tumour",
    NA_character_
  )
)]

# Verify that every deposited dependency target used for pairing is present as
# a tumour title in this Series Matrix.
missing_pair_targets <- setdiff(
  linked_tumour_ids,
  unique(gse_title[gse_metadata$tissue_class == "Tumour"])
)

if (length(missing_pair_targets) > 0L) {
  warn_log(
    "Some GSE non-tumour dependancy_sample targets were not found among tumour ",
    "titles: ", paste(missing_pair_targets, collapse = ", ")
  )
}

gse_pair_accounting <- data.table(
  metric = c(
    "Non-tumour samples",
    "Non-tumour samples with explicit dependancy_sample",
    "Unique linked tumour IDs",
    "Complete pair IDs represented by both tumour and non-tumour",
    "Non-tumour samples without explicit pair link",
    "Dependency targets absent from tumour titles"
  ),
  n = c(
    sum(gse_metadata$tissue_class == "Non-tumour"),
    sum(
      gse_metadata$tissue_class == "Non-tumour" &
        !is.na(gse_metadata$pair_target_tumour_id)
    ),
    length(linked_tumour_ids),
    gse_metadata[
      !is.na(patient_pair_id),
      .(n_roles = uniqueN(paired_role)),
      by = patient_pair_id
    ][n_roles == 2L, .N],
    sum(
      gse_metadata$tissue_class == "Non-tumour" &
        is.na(gse_metadata$pair_target_tumour_id)
    ),
    length(missing_pair_targets)
  )
)

write_dt(
  gse_pair_accounting,
  file.path(AUDIT_DIR, "GSE39582_tumour_normal_pair_accounting.csv")
)

# Clinical completeness by the biologically relevant GSE cohort strata.
gse_clinical_fields <- c(
  "age_years", "sex", "stage_group",
  "pathologic_T", "pathologic_N", "pathologic_M",
  "adjuvant_chemotherapy",
  "os_event", "os_time_months",
  "rfs_event", "rfs_time_months",
  "mmr_status", "kras_status", "braf_status"
)
gse_clinical_fields <- gse_clinical_fields[
  gse_clinical_fields %in% names(gse_metadata)
]

gse_scopes <- list(
  All = rep(TRUE, nrow(gse_metadata)),
  Tumour = gse_metadata$tissue_class == "Tumour",
  Discovery = gse_metadata$cohort_label == "Discovery",
  Validation = gse_metadata$cohort_label == "Validation"
)

gse_clinical_completeness <- rbindlist(lapply(
  names(gse_scopes),
  function(scope_name) {
    idx <- which(gse_scopes[[scope_name]])
    rbindlist(lapply(
      gse_clinical_fields,
      function(v) {
        x <- gse_metadata[[v]][idx]
        data.table(
          scope = scope_name,
          variable = v,
          total = length(x),
          available = sum(!is.na(x)),
          missing = sum(is.na(x))
        )
      }
    ))
  }
))

write_dt(
  gse_clinical_completeness,
  file.path(AUDIT_DIR, "GSE39582_clinical_completeness.csv")
)

gse_survival_accounting <- rbindlist(lapply(
  c("All", "Tumour", "Discovery", "Validation"),
  function(scope_name) {
    idx <- which(gse_scopes[[scope_name]])
    rbind(
      data.table(
        scope = scope_name,
        endpoint = "OS",
        total = length(idx),
        event_known = sum(!is.na(gse_metadata$os_event[idx])),
        time_known = sum(!is.na(gse_metadata$os_time_months[idx])),
        eligible = sum(gse_metadata$os_eligible[idx] %in% TRUE),
        events_among_eligible = sum(
          gse_metadata$os_eligible[idx] %in% TRUE &
            gse_metadata$os_event[idx] == 1L,
          na.rm = TRUE
        )
      ),
      data.table(
        scope = scope_name,
        endpoint = "RFS",
        total = length(idx),
        event_known = sum(!is.na(gse_metadata$rfs_event[idx])),
        time_known = sum(!is.na(gse_metadata$rfs_time_months[idx])),
        eligible = sum(gse_metadata$rfs_eligible[idx] %in% TRUE),
        events_among_eligible = sum(
          gse_metadata$rfs_eligible[idx] %in% TRUE &
            gse_metadata$rfs_event[idx] == 1L,
          na.rm = TRUE
        )
      )
    )
  }
))

write_dt(
  gse_survival_accounting,
  file.path(AUDIT_DIR, "GSE39582_survival_endpoint_accounting.csv")
)

gse_clinical_dictionary <- data.table(
  harmonized_variable = c(
    "age_years", "sex", "stage_group",
    "pathologic_T", "pathologic_N", "pathologic_M",
    "adjuvant_chemotherapy", "adjuvant_chemotherapy_type",
    "os_time_months", "os_event", "os_eligible",
    "rfs_time_months", "rfs_event", "rfs_eligible",
    "mmr_status", "kras_status", "braf_status",
    "patient_pair_id", "paired_role"
  ),
  principal_source = c(
    "age_at_diagnosis_year", "sex", "tnm_stage",
    "tnm_t", "tnm_n", "tnm_m",
    "chemotherapy_adjuvant", "chemotherapy_adjuvant_type",
    "os_delay_months", "os_event", "OS time + event",
    "rfs_delay", "rfs_event", "RFS time + event",
    "mmr_status", "kras_mutation", "braf_mutation",
    "dependancy_sample + tumour title", "tissue_class + patient_pair_id"
  ),
  rule = c(
    "numeric years",
    "Female/Male",
    "0/I/II/III/IV",
    "Tis/T0/T1/T2/T3/T4",
    "N0/N1/N2/N3; non-specific N+ or unknown -> NA",
    "M0/M1; MX or unknown -> NA",
    "Y/Yes -> Yes; N/No -> No",
    "deposited treatment type retained",
    "numeric months",
    "0=censored/alive; 1=death",
    "non-missing non-negative OS time and known event",
    "numeric months",
    "0=censored; 1=relapse/event",
    "non-missing non-negative RFS time and known event",
    "pMMR/dMMR",
    "WT -> Wild-type; M -> Mutant",
    "WT -> Wild-type; M -> Mutant",
    "explicit deposited non-tumour dependency link only",
    "Tumour or Non-tumour for explicitly linked pairs"
  )
)

write_dt(
  gse_clinical_dictionary,
  file.path(AUDIT_DIR, "GSE39582_harmonized_clinical_dictionary.csv")
)

write_dt(gse_metadata,
         file.path(AUDIT_DIR, "GSE39582_clean_metadata.csv"))
write_dt(gse_metadata_dictionary,
         file.path(AUDIT_DIR, "GSE39582_metadata_dictionary.csv"))
write_dt(char_long,
         file.path(AUDIT_DIR, "GSE39582_characteristics_long.csv"))


# ==============================================================================
# 6. GPL570: READ, VERIFY, AND BUILD PROBE-TO-GENE MAP
# ==============================================================================

log_msg("")
log_msg("---- GPL570: parsing platform annotation ----")

gpl_head <- readLines(GPL570_FILE, n = 1000L, warn = FALSE)

# GPL570-tbl-1.txt can occur in two legitimate forms:
#   (1) a table with an explicit header row, or
#   (2) the GEO "table" download containing the 54,675 annotation rows only,
#       with NO header row.
# The supplied file is allowed to be either form.

candidate_headers <- grep(
  '^\\s*#?\\s*"?ID"?[,\t]',
  gpl_head,
  ignore.case = TRUE,
  perl = TRUE
)

GPL570_STANDARD_COLUMNS <- c(
  "ID",
  "GB_ACC",
  "SPOT_ID",
  "Species Scientific Name",
  "Annotation Date",
  "Sequence Type",
  "Sequence Source",
  "Target Description",
  "Representative Public ID",
  "Gene Title",
  "Gene Symbol",
  "ENTREZ_GENE_ID",
  "RefSeq Transcript ID",
  "Gene Ontology Biological Process",
  "Gene Ontology Cellular Component",
  "Gene Ontology Molecular Function"
)

if (length(candidate_headers) > 0L) {
  # Headered GPL table. Prefer a candidate containing the gene-symbol field.
  gene_header_candidates <- candidate_headers[
    grepl("gene.?symbol|gene.?assignment",
          gpl_head[candidate_headers], ignore.case = TRUE, perl = TRUE)
  ]

  gpl_header_line <- if (length(gene_header_candidates) > 0L) {
    gene_header_candidates[1L]
  } else {
    candidate_headers[1L]
  }

  gpl_sep <- detect_delimiter(gpl_head[gpl_header_line])
  log_msg("GPL570 format detected: headered table; header line = ",
          gpl_header_line)

  gpl_raw <- fread(
    GPL570_FILE,
    skip = gpl_header_line - 1L,
    sep = gpl_sep,
    header = TRUE,
    data.table = TRUE,
    check.names = FALSE,
    fill = TRUE,
    quote = "\"",
    na.strings = c("", "NA")
  )

} else {
  # Headerless GEO GPL570 table. Validate the structure before assigning the
  # canonical 16-column GPL570 annotation schema.
  first_nonempty <- gpl_head[which(nzchar(trimws(gpl_head)))[1L]]
  if (is.na(first_nonempty) || !nzchar(first_nonempty)) {
    fail("GPL570 annotation file appears to be empty.")
  }

  first_fields <- strsplit(first_nonempty, "\t", fixed = FALSE)[[1L]]
  n_first_fields <- length(first_fields)

  if (n_first_fields != length(GPL570_STANDARD_COLUMNS)) {
    fail(
      "GPL570 file has no detectable header and the first data row contains ",
      n_first_fields, " tab-delimited fields rather than the expected ",
      length(GPL570_STANDARD_COLUMNS),
      ". The file format therefore cannot be assigned safely."
    )
  }

  if (!grepl("^[0-9]+(_[A-Za-z]+)?_at$|^[0-9]+_at$", first_fields[1L])) {
    fail(
      "GPL570 file has no detectable header and its first field does not ",
      "look like an Affymetrix probe-set ID: ", first_fields[1L]
    )
  }

  log_msg(
    "GPL570 format detected: headerless GEO annotation table; ",
    "assigning the canonical 16 GPL570 columns."
  )

  gpl_raw <- fread(
    GPL570_FILE,
    sep = "\t",
    header = FALSE,
    data.table = TRUE,
    fill = TRUE,
    quote = "",
    na.strings = c("", "NA")
  )

  if (ncol(gpl_raw) != length(GPL570_STANDARD_COLUMNS)) {
    fail(
      "Headerless GPL570 table parsed into ", ncol(gpl_raw),
      " columns; expected ", length(GPL570_STANDARD_COLUMNS), "."
    )
  }

  setnames(gpl_raw, GPL570_STANDARD_COLUMNS)
}

gpl_original_names <- names(gpl_raw)
setnames(gpl_raw, clean_names(names(gpl_raw)))

probe_col <- pick_col(
  gpl_raw,
  candidates = c("id", "id_ref", "probe_set_id", "probeset_id"),
  regex = "^(id|id_ref|probe.*id)$",
  required = TRUE,
  label = "GPL570 probe-ID column"
)

symbol_col <- pick_col(
  gpl_raw,
  candidates = c("gene_symbol", "gene_symbols"),
  regex = "gene.*symbol",
  required = TRUE,
  label = "GPL570 gene-symbol column"
)

gpl_raw[, probe_id := clean_missing(get(probe_col))]
gpl_raw <- gpl_raw[
  !is.na(probe_id) &
    nzchar(probe_id) &
    !grepl("^!", probe_id)
]

if (anyDuplicated(gpl_raw$probe_id)) {
  fail("GPL570 annotation contains duplicated probe IDs.")
}

n_gpl_probes <- nrow(gpl_raw)
log_msg("GPL570 unique probe IDs detected: ", n_gpl_probes)

if (n_gpl_probes != EXPECTED_GSE_PROBES) {
  msg <- paste0(
    "GPL570 probe count is ", n_gpl_probes,
    "; expected ", EXPECTED_GSE_PROBES, "."
  )
  if (STRICT_EXPECTED_GSE_COUNTS) fail(msg) else warn_log(msg)
}

gse_not_in_gpl <- setdiff(gse_probe_ids, gpl_raw$probe_id)
gpl_not_in_gse <- setdiff(gpl_raw$probe_id, gse_probe_ids)

probe_match_summary <- data.table(
  metric = c(
    "GSE expression probes",
    "GPL570 annotation probes",
    "Intersection",
    "GSE probes absent from GPL570",
    "GPL570 probes absent from GSE"
  ),
  n = c(
    length(gse_probe_ids),
    length(gpl_raw$probe_id),
    length(intersect(gse_probe_ids, gpl_raw$probe_id)),
    length(gse_not_in_gpl),
    length(gpl_not_in_gse)
  )
)

write_dt(probe_match_summary,
         file.path(AUDIT_DIR, "GSE39582_GPL570_probe_match_summary.csv"))

if (length(gse_not_in_gpl) > 0L || length(gpl_not_in_gse) > 0L) {
  fail(
    "The GSE39582 expression probe IDs and GPL570 annotation IDs do not ",
    "match one-for-one. Review GSE39582_GPL570_probe_match_summary.csv."
  )
}

split_symbols <- function(x) {
  x <- clean_missing(x)
  if (is.na(x)) return(character())

  z <- unlist(
    strsplit(x, "\\s*///\\s*|\\s*//\\s*|\\s*;\\s*", perl = TRUE),
    use.names = FALSE
  )
  z <- toupper(trimws(z))
  z <- z[
    nzchar(z) &
      !z %in% c("---", "NA", "N/A", "NULL", "NONE")
  ]
  unique(z)
}

raw_symbols <- gpl_raw[[symbol_col]]
symbol_lists <- lapply(raw_symbols, split_symbols)

probe_to_gene <- data.table(
  probe_id = gpl_raw$probe_id,
  gene_symbol_annotation = clean_missing(raw_symbols),
  n_distinct_gene_symbols = lengths(symbol_lists),
  gene_symbol_unique = vapply(
    symbol_lists,
    function(z) if (length(z) == 1L) z else NA_character_,
    character(1)
  )
)

probe_to_gene[, ambiguous_gene_mapping := n_distinct_gene_symbols > 1L]
probe_to_gene[, usable_for_gene_collapse :=
                n_distinct_gene_symbols == 1L &
                !is.na(gene_symbol_unique)]

write_dt(probe_to_gene,
         file.path(AUDIT_DIR, "GSE39582_probe_to_gene_mapping.csv"))

# IL-17 family probe inventory BEFORE any outcome analysis.
gse_il17_list <- list()
counter <- 0L

for (canonical in names(IL17_ALIASES)) {
  aliases <- toupper(IL17_ALIASES[[canonical]])

  hit <- vapply(
    symbol_lists,
    function(z) any(z %in% aliases),
    logical(1)
  )

  if (any(hit)) {
    tmp <- probe_to_gene[hit]
    tmp[, canonical_gene := canonical]
    tmp[, alias_set := paste(aliases, collapse = "|")]
    counter <- counter + 1L
    gse_il17_list[[counter]] <- tmp
  }
}

gse_il17_mapping <- if (length(gse_il17_list) > 0L) {
  rbindlist(gse_il17_list, fill = TRUE)
} else {
  data.table()
}

if (nrow(gse_il17_mapping) > 0L) {
  setcolorder(
    gse_il17_mapping,
    c(
      "canonical_gene", "probe_id", "gene_symbol_annotation",
      "gene_symbol_unique", "n_distinct_gene_symbols",
      "ambiguous_gene_mapping", "usable_for_gene_collapse", "alias_set"
    )
  )
}

write_dt(gse_il17_mapping,
         file.path(AUDIT_DIR, "GSE39582_IL17_family_mapping.csv"))

il17rb_gse_probes <- gse_il17_mapping[
  canonical_gene == "IL17RB",
  probe_id
]

log_msg(
  "GSE IL17RB probes detected: ",
  ifelse(length(il17rb_gse_probes) == 0L,
         "NONE",
         paste(il17rb_gse_probes, collapse = ", "))
)

expected_il17rb_probes <- c("219255_x_at", "224156_x_at", "224361_s_at")
if (!setequal(il17rb_gse_probes, expected_il17rb_probes)) {
  warn_log(
    "IL17RB probe inventory differs from the previously confirmed GPL570 mapping. ",
    "Expected: ", paste(expected_il17rb_probes, collapse = ", "),
    "; detected: ", paste(il17rb_gse_probes, collapse = ", "),
    ". Inspect GSE39582_IL17_family_mapping.csv before downstream analysis."
  )
}


# ==============================================================================
# 7. GSE39582: COLLAPSE UNAMBIGUOUS PROBES TO GENE LEVEL
# ==============================================================================

log_msg("")
log_msg("---- GSE39582: collapsing probes to gene level by median ----")

expr_probe_order <- rownames(gse_probe_expression)
map_idx <- match(expr_probe_order, probe_to_gene$probe_id)

gene_symbol_for_probe <- probe_to_gene$gene_symbol_unique[map_idx]
usable_probe <- probe_to_gene$usable_for_gene_collapse[map_idx]
usable_probe[is.na(usable_probe)] <- FALSE

usable_idx <- which(usable_probe & !is.na(gene_symbol_for_probe))
usable_symbols <- gene_symbol_for_probe[usable_idx]

gene_groups <- split(usable_idx, usable_symbols)
gene_names <- sort(names(gene_groups))
gene_groups <- gene_groups[gene_names]

gse_gene_expression <- matrix(
  NA_real_,
  nrow = length(gene_groups),
  ncol = ncol(gse_probe_expression),
  dimnames = list(gene_names, colnames(gse_probe_expression))
)

for (i in seq_along(gene_groups)) {
  idx <- gene_groups[[i]]

  if (length(idx) == 1L) {
    gse_gene_expression[i, ] <- gse_probe_expression[idx, ]
  } else {
    gse_gene_expression[i, ] <- matrixStats::colMedians(
      gse_probe_expression[idx, , drop = FALSE],
      na.rm = TRUE
    )
  }

  if (i %% 2000L == 0L || i == length(gene_groups)) {
    log_msg(
      "  Collapsed ", i, " / ", length(gene_groups), " genes"
    )
  }
}

gse_gene_collapse_summary <- data.table(
  metric = c(
    "Total expression probes",
    "Probes with no usable unique gene symbol",
    "Probes excluded for ambiguous multi-gene mapping",
    "Probes retained for gene-level collapse",
    "Resulting gene-level features",
    "Genes represented by >1 retained probe"
  ),
  n = c(
    nrow(gse_probe_expression),
    sum(probe_to_gene$n_distinct_gene_symbols == 0L),
    sum(probe_to_gene$ambiguous_gene_mapping),
    length(usable_idx),
    nrow(gse_gene_expression),
    sum(lengths(gene_groups) > 1L)
  )
)

write_dt(gse_gene_collapse_summary,
         file.path(AUDIT_DIR, "GSE39582_gene_collapse_summary.csv"))


# ==============================================================================
# 8. GSE39582: SAMPLE ACCOUNTING
# ==============================================================================

gse_sample_accounting <- gse_metadata[, .N,
  by = .(cohort_label, tissue_class)
][order(cohort_label, tissue_class)]

write_dt(gse_sample_accounting,
         file.path(AUDIT_DIR, "GSE39582_sample_accounting.csv"))

log_msg("")
log_msg("GSE39582 sample accounting:")
for (i in seq_len(nrow(gse_sample_accounting))) {
  log_msg(
    "  ",
    gse_sample_accounting$cohort_label[i], " / ",
    gse_sample_accounting$tissue_class[i], ": ",
    gse_sample_accounting$N[i]
  )
}


# ==============================================================================
# 9. TCGA: LOCATE ORIGINAL GDC FILES
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: locating original GDC inputs ----")

manifest_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^gdc_manifest.*\\.txt$"),
  "GDC manifest",
  preferred_basename = "gdc_manifest.2024-10-07.txt"
)

sample_sheet_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^gdc_sample_sheet.*\\.tsv$"),
  "GDC sample sheet",
  preferred_basename = "gdc_sample_sheet.2024-10-07.tsv"
)

metadata_json_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^metadata.*\\.json$"),
  "GDC repository metadata JSON",
  preferred_basename = "metadata.repository.2024-10-07.json",
  required = FALSE
)

files_table_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^files-table.*\\.tsv$"),
  "GDC files table",
  preferred_basename = "files-table.2024-10-07.tsv",
  required = FALSE
)

clinical_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^clinical\\.tsv$"),
  "GDC clinical.tsv"
)

followup_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^follow_up\\.tsv$"),
  "GDC follow_up.tsv",
  required = FALSE
)

biospecimen_sample_file <- choose_one_file(
  find_recursive(TCGA_DIR, "^sample\\.tsv$"),
  "GDC biospecimen sample.tsv",
  required = FALSE
)

# Locate all physical copies of GDC STAR-count files.  The TCGA folder may
# legitimately contain duplicate copies of the same GDC file in different
# subdirectories (for example, an original download folder plus a copied
# expression folder).  Therefore the audit distinguishes PHYSICAL FILES from
# UNIQUE LOGICAL GDC FILES, where the GDC filename is the logical identifier.
star_files_all <- find_recursive(
  TCGA_DIR,
  "\\.rna_seq\\.augmented_star_gene_counts\\.tsv$"
)
star_files_all <- sort(unique(star_files_all))

n_star_physical <- length(star_files_all)

local_star_all <- data.table(
  file_name = basename(star_files_all),
  file_path = normalizePath(star_files_all, winslash = "/", mustWork = TRUE)
)

# Deterministic path ordering is used only to choose among duplicate local
# copies of the SAME GDC filename.  Biological/sample selection never depends
# on expression values or outcomes.
local_star_all[, path_depth := lengths(strsplit(file_path, "/", fixed = TRUE))]
setorder(local_star_all, file_name, path_depth, file_path)
local_star_all[, local_copy_number := seq_len(.N), by = file_name]
local_star_all[, n_local_copies := .N, by = file_name]
local_star_all[, selected_local_copy := local_copy_number == 1L]

n_star_unique <- uniqueN(local_star_all$file_name)
n_duplicate_physical <- n_star_physical - n_star_unique

log_msg("TCGA STAR-count physical files found locally: ", n_star_physical)
log_msg("TCGA unique STAR-count filenames: ", n_star_unique)

if (n_duplicate_physical > 0L) {
  duplicate_local_star <- local_star_all[n_local_copies > 1L, .(
    file_name,
    file_path,
    n_local_copies,
    selected_local_copy
  )]
  write_dt(
    duplicate_local_star,
    file.path(AUDIT_DIR, "TCGA_duplicate_local_STAR_copies.csv")
  )
  log_msg(
    "Duplicate local STAR copies detected: ", n_duplicate_physical,
    " extra physical file(s). One deterministic local copy per GDC filename ",
    "will be retained and later verified against the GDC manifest by MD5."
  )
}

# From this point onward, 'star_files' means one selected physical path per
# unique GDC STAR filename.  The selected copy is subsequently MD5-verified
# against the original GDC manifest before any harmonised TCGA object is saved.
star_files <- local_star_all[selected_local_copy == TRUE, file_path]
star_files <- sort(star_files)

if (length(star_files) != EXPECTED_TCGA_STAR_FILES) {
  msg <- paste0(
    "Found ", length(star_files),
    " unique STAR-count filenames after local-copy de-duplication; expected ",
    EXPECTED_TCGA_STAR_FILES, "."
  )
  if (STRICT_EXPECTED_TCGA_FILESET) fail(msg) else warn_log(msg)
}


# ==============================================================================
# 10. TCGA: READ SAMPLE SHEET + RECONCILE LOCAL STAR FILES
# ==============================================================================

tcga_sample_sheet_raw <- fread(
  sample_sheet_file,
  sep = "\t",
  header = TRUE,
  data.table = TRUE,
  check.names = FALSE,
  fill = TRUE,
  na.strings = c("", "NA")
)
setnames(tcga_sample_sheet_raw, clean_names(names(tcga_sample_sheet_raw)))

ss_file_id <- pick_col(
  tcga_sample_sheet_raw,
  c("file_id"),
  regex = "^file.*id$",
  required = TRUE,
  label = "sample-sheet file ID"
)
ss_file_name <- pick_col(
  tcga_sample_sheet_raw,
  c("file_name"),
  regex = "^file.*name$",
  required = TRUE,
  label = "sample-sheet file name"
)
ss_case_id <- pick_col(
  tcga_sample_sheet_raw,
  c("case_id"),
  regex = "^case.*id$",
  required = TRUE,
  label = "sample-sheet case ID"
)
ss_sample_id <- pick_col(
  tcga_sample_sheet_raw,
  c("sample_id"),
  regex = "^sample.*id$",
  required = TRUE,
  label = "sample-sheet sample ID"
)
ss_sample_type <- pick_col(
  tcga_sample_sheet_raw,
  c("sample_type"),
  regex = "sample.*type",
  required = TRUE,
  label = "sample-sheet sample type"
)

tcga_ss <- data.table(
  file_id = clean_missing(tcga_sample_sheet_raw[[ss_file_id]]),
  file_name = clean_missing(tcga_sample_sheet_raw[[ss_file_name]]),
  case_id_sheet = clean_missing(tcga_sample_sheet_raw[[ss_case_id]]),
  sample_id_sheet = clean_missing(tcga_sample_sheet_raw[[ss_sample_id]]),
  sample_type = clean_missing(tcga_sample_sheet_raw[[ss_sample_type]])
)

tcga_ss <- unique(tcga_ss)

local_star <- data.table(
  file_name = basename(star_files),
  file_path = normalizePath(star_files, winslash = "/", mustWork = TRUE),
  parent_folder = basename(dirname(star_files))
)

if (anyDuplicated(local_star$file_name)) {
  fail(
    "Duplicate STAR filenames occur in different local folders. ",
    "Filename-only reconciliation with the GDC sample sheet is unsafe."
  )
}

star_map <- merge(
  local_star,
  tcga_ss,
  by = "file_name",
  all.x = TRUE,
  sort = FALSE
)

star_map <- star_map[match(local_star$file_name, file_name)]

unmatched_star <- star_map[is.na(file_id) | is.na(sample_type)]
if (nrow(unmatched_star) > 0L) {
  write_dt(unmatched_star,
           file.path(AUDIT_DIR, "TCGA_unmatched_STAR_files.csv"))
  fail(
    nrow(unmatched_star),
    " local STAR file(s) could not be fully reconciled to the GDC sample sheet."
  )
}


# ==============================================================================
# 11. TCGA: ENRICH SAMPLE/PATIENT IDENTIFIERS FROM BIOSPECIMEN sample.tsv
# ==============================================================================

biospecimen_sample_raw <- data.table()

if (!is.na(biospecimen_sample_file)) {
  biospecimen_sample_raw <- fread(
    biospecimen_sample_file,
    sep = "\t",
    header = TRUE,
    data.table = TRUE,
    check.names = FALSE,
    fill = TRUE,
    na.strings = c("", "NA")
  )
  setnames(biospecimen_sample_raw,
           clean_names(names(biospecimen_sample_raw)))

  bio_sample_uuid_col <- pick_col(
    biospecimen_sample_raw,
    c("sample_id"),
    regex = "(^|_)sample_id$",
    required = FALSE
  )

  bio_sample_barcode_col <- pick_col(
    biospecimen_sample_raw,
    c("sample_submitter_id"),
    regex = "sample.*submitter.*id",
    required = FALSE
  )

  bio_case_uuid_col <- pick_col(
    biospecimen_sample_raw,
    c("case_id"),
    regex = "(^|_)case_id$",
    required = FALSE
  )

  bio_case_barcode_col <- pick_col(
    biospecimen_sample_raw,
    c("case_submitter_id"),
    regex = "case.*submitter.*id",
    required = FALSE
  )

  if (!is.na(bio_sample_uuid_col) || !is.na(bio_sample_barcode_col)) {
    bio_lookup <- data.table(
      sample_uuid = if (!is.na(bio_sample_uuid_col))
        clean_missing(biospecimen_sample_raw[[bio_sample_uuid_col]])
      else rep(NA_character_, nrow(biospecimen_sample_raw)),

      sample_barcode = if (!is.na(bio_sample_barcode_col))
        clean_missing(biospecimen_sample_raw[[bio_sample_barcode_col]])
      else rep(NA_character_, nrow(biospecimen_sample_raw)),

      case_uuid = if (!is.na(bio_case_uuid_col))
        clean_missing(biospecimen_sample_raw[[bio_case_uuid_col]])
      else rep(NA_character_, nrow(biospecimen_sample_raw)),

      case_barcode = if (!is.na(bio_case_barcode_col))
        clean_missing(biospecimen_sample_raw[[bio_case_barcode_col]])
      else rep(NA_character_, nrow(biospecimen_sample_raw))
    )
    bio_lookup <- unique(bio_lookup)

    idx_uuid <- match(star_map$sample_id_sheet, bio_lookup$sample_uuid)
    idx_bar  <- match(star_map$sample_id_sheet, bio_lookup$sample_barcode)

    idx_use <- idx_uuid
    idx_use[is.na(idx_use)] <- idx_bar[is.na(idx_use)]

    star_map[, sample_uuid_bio :=
               ifelse(!is.na(idx_use), bio_lookup$sample_uuid[idx_use], NA)]
    star_map[, sample_barcode_bio :=
               ifelse(!is.na(idx_use), bio_lookup$sample_barcode[idx_use], NA)]
    star_map[, case_uuid_bio :=
               ifelse(!is.na(idx_use), bio_lookup$case_uuid[idx_use], NA)]
    star_map[, case_barcode_bio :=
               ifelse(!is.na(idx_use), bio_lookup$case_barcode[idx_use], NA)]
  }
}

for (nm in c(
  "sample_uuid_bio", "sample_barcode_bio",
  "case_uuid_bio", "case_barcode_bio"
)) {
  if (!nm %in% names(star_map)) {
    star_map[, (nm) := NA_character_]
  }
}

# Prefer human-readable TCGA case/sample barcodes when available.
star_map[, sample_barcode := fcoalesce(
  clean_missing(sample_barcode_bio),
  fifelse(grepl("^TCGA-", sample_id_sheet, ignore.case = TRUE),
          sample_id_sheet, NA_character_)
)]

star_map[, patient_id := fcoalesce(
  normalise_tcga_patient_id(case_barcode_bio),
  normalise_tcga_patient_id(
    fifelse(grepl("^TCGA-", case_id_sheet, ignore.case = TRUE),
            case_id_sheet, NA_character_)
  ),
  normalise_tcga_patient_id(sample_barcode),
  normalise_tcga_patient_id(case_id_sheet)
)]

if (any(is.na(star_map$patient_id))) {
  fail(
    "At least one STAR file lacks a resolvable TCGA patient/case identifier."
  )
}


# ==============================================================================
# 12. TCGA: MD5 VERIFICATION AGAINST ORIGINAL GDC MANIFEST
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: verifying STAR files against GDC manifest ----")

manifest_raw <- fread(
  manifest_file,
  sep = "\t",
  header = TRUE,
  data.table = TRUE,
  check.names = FALSE,
  fill = TRUE,
  na.strings = c("", "NA")
)
setnames(manifest_raw, clean_names(names(manifest_raw)))

manifest_name_col <- pick_col(
  manifest_raw,
  c("filename", "file_name"),
  regex = "file.*name|^filename$",
  required = TRUE,
  label = "manifest filename"
)

manifest_md5_col <- pick_col(
  manifest_raw,
  c("md5"),
  regex = "md5",
  required = TRUE,
  label = "manifest MD5"
)

manifest_std <- unique(data.table(
  file_name = clean_missing(manifest_raw[[manifest_name_col]]),
  manifest_md5 = tolower(clean_missing(manifest_raw[[manifest_md5_col]]))
))

star_map <- merge(
  star_map,
  manifest_std,
  by = "file_name",
  all.x = TRUE,
  sort = FALSE
)
star_map <- star_map[match(local_star$file_name, file_name)]

if (VERIFY_STAR_MD5) {
  log_msg("Calculating MD5 for ", nrow(star_map),
          " STAR-count files. This may take several minutes...")

  calculated <- unname(tools::md5sum(star_map$file_path))
  star_map[, calculated_md5 := tolower(calculated)]
  star_map[, md5_match :=
             !is.na(manifest_md5) &
             !is.na(calculated_md5) &
             manifest_md5 == calculated_md5]
} else {
  star_map[, calculated_md5 := NA_character_]
  star_map[, md5_match := NA]
}

tcga_md5_table <- star_map[, .(
  file_id,
  file_name,
  patient_id,
  sample_id_sheet,
  sample_type,
  manifest_md5,
  calculated_md5,
  md5_match,
  file_path
)]

write_dt(tcga_md5_table,
         file.path(AUDIT_DIR, "TCGA_STAR_MD5_verification.csv"))

if (VERIFY_STAR_MD5) {
  n_manifest_missing <- sum(is.na(star_map$manifest_md5))
  n_md5_fail <- sum(star_map$md5_match %in% FALSE, na.rm = TRUE)

  log_msg("STAR files missing manifest MD5: ", n_manifest_missing)
  log_msg("STAR MD5 mismatches: ", n_md5_fail)

  if (STRICT_MD5 && (n_manifest_missing > 0L || n_md5_fail > 0L)) {
    fail(
      "TCGA MD5 audit failed. No frozen TCGA harmonised object will be created. ",
      "Inspect TCGA_STAR_MD5_verification.csv."
    )
  }
}


# ==============================================================================
# 13. TCGA: SAMPLE-TYPE ACCOUNTING
# ==============================================================================

star_map[, sample_type_normalised := tolower(trimws(sample_type))]

sample_type_accounting <- star_map[, .N, by = sample_type][order(-N)]
write_dt(sample_type_accounting,
         file.path(AUDIT_DIR, "TCGA_STAR_sample_type_accounting.csv"))

n_primary <- sum(grepl("^primary tumou?r$",
                       star_map$sample_type_normalised))
n_normal <- sum(grepl("^solid tissue normal$",
                      star_map$sample_type_normalised))
n_recurrent <- sum(grepl("^recurrent tumou?r$",
                         star_map$sample_type_normalised))
n_metastatic <- sum(grepl("^metastatic$",
                          star_map$sample_type_normalised))

log_msg("TCGA STAR sample types:")
log_msg("  Primary tumour: ", n_primary)
log_msg("  Solid tissue normal: ", n_normal)
log_msg("  Recurrent tumour: ", n_recurrent)
log_msg("  Metastatic: ", n_metastatic)

if (STRICT_EXPECTED_TCGA_FILESET) {
  expected_checks <- c(
    primary = n_primary == EXPECTED_TCGA_PRIMARY,
    normal = n_normal == EXPECTED_TCGA_NORMAL,
    recurrent = n_recurrent == EXPECTED_TCGA_RECURRENT,
    metastatic = n_metastatic == EXPECTED_TCGA_METASTATIC
  )

  if (!all(expected_checks)) {
    fail(
      "TCGA STAR sample-type counts differ from the known GDC export. ",
      "Observed: primary=", n_primary,
      ", normal=", n_normal,
      ", recurrent=", n_recurrent,
      ", metastatic=", n_metastatic, "."
    )
  }
}


# ==============================================================================
# 14. TCGA: IDENTIFY AND RESOLVE DUPLICATE PRIMARY-TUMOUR RNA FILES
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: resolving duplicate primary-tumour samples ----")

primary_map <- star_map[
  grepl("^primary tumou?r$", sample_type_normalised)
]

primary_map[, n_primary_files_for_patient := .N, by = patient_id]
primary_map[, primary_sample_identifier := fcoalesce(
  clean_missing(sample_barcode),
  clean_missing(sample_id_sheet),
  file_id
)]
primary_map[, n_distinct_primary_sample_ids :=
              uniqueN(primary_sample_identifier),
            by = patient_id]
primary_map[, duplicate_relationship := fifelse(
  n_distinct_primary_sample_ids == 1L,
  "multiple RNA files for the same primary-sample identifier (possible aliquot/technical replication)",
  "multiple distinct primary-sample identifiers"
)]

# Deterministic, outcome-independent selection:
#   1. human-readable sample barcode, if available
#   2. sample-sheet sample ID
#   3. GDC file ID
#
# No IL17RB expression, survival outcome, mutation status, or significance
# enters this choice.
primary_map[, selection_sample_key := fcoalesce(
  clean_missing(sample_barcode),
  clean_missing(sample_id_sheet),
  ""
)]

setorder(
  primary_map,
  patient_id,
  selection_sample_key,
  sample_id_sheet,
  file_id
)

primary_map[, deterministic_rank := seq_len(.N), by = patient_id]
primary_map[, selected_primary := deterministic_rank == 1L]

duplicate_primary <- primary_map[
  n_primary_files_for_patient > 1L
][
  ,
  .(
    patient_id,
    file_id,
    file_name,
    sample_id_sheet,
    sample_barcode,
    sample_type,
    n_primary_files_for_patient,
    n_distinct_primary_sample_ids,
    duplicate_relationship,
    deterministic_rank,
    selected_primary,
    selection_rule = paste(
      "Primary Tumor only;",
      "lexicographic sample barcode/sample ID;",
      "then GDC file ID; outcome-independent"
    )
  )
]

write_dt(duplicate_primary,
         file.path(AUDIT_DIR, "TCGA_duplicate_primary_tumours.csv"))

selected_primary <- primary_map[selected_primary == TRUE]
setorder(selected_primary, patient_id)

if (anyDuplicated(selected_primary$patient_id)) {
  fail("Duplicate patient IDs remain after deterministic TCGA selection.")
}

n_primary_patients <- uniqueN(primary_map$patient_id)
n_duplicate_patients <- uniqueN(
  primary_map[n_primary_files_for_patient > 1L, patient_id]
)
n_selected_primary <- nrow(selected_primary)

log_msg("Primary-tumour RNA files: ", nrow(primary_map))
log_msg("Unique primary-tumour patients: ", n_primary_patients)
log_msg("Patients with >1 primary-tumour RNA file: ", n_duplicate_patients)
log_msg("Final one-primary-sample-per-patient set: ", n_selected_primary)

write_dt(
  selected_primary[, .(
    patient_id,
    file_id,
    file_name,
    sample_id_sheet,
    sample_barcode,
    sample_type,
    file_path
  )],
  file.path(AUDIT_DIR, "TCGA_selected_primary_tumours.csv")
)


# ==============================================================================
# 15. TCGA: READ STAR COUNTS AND BUILD PATIENT-LEVEL MATRICES
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: building STAR expression matrices ----")

read_star <- function(path) {
  head_lines <- readLines(path, n = 30L, warn = FALSE)
  header <- grep("^gene_id\\t", head_lines, ignore.case = TRUE)

  if (length(header) == 0L) {
    fail("Could not locate gene_id header in STAR file: ", path)
  }

  dt <- fread(
    path,
    skip = header[1L] - 1L,
    sep = "\t",
    header = TRUE,
    data.table = TRUE,
    check.names = FALSE,
    fill = TRUE,
    na.strings = c("", "NA")
  )

  setnames(dt, clean_names(names(dt)))

  gene_id_col <- pick_col(
    dt, c("gene_id"), regex = "^gene_id$",
    required = TRUE, label = "STAR gene_id"
  )
  gene_name_col <- pick_col(
    dt, c("gene_name"), regex = "^gene_name$",
    required = TRUE, label = "STAR gene_name"
  )
  gene_type_col <- pick_col(
    dt, c("gene_type"), regex = "^gene_type$",
    required = TRUE, label = "STAR gene_type"
  )
  count_col <- pick_col(
    dt, c("unstranded"), regex = "^unstranded$",
    required = TRUE, label = "STAR unstranded count"
  )
  tpm_col <- pick_col(
    dt, c("tpm_unstranded"), regex = "^tpm.*unstranded$",
    required = TRUE, label = "STAR TPM"
  )

  out <- data.table(
    gene_id_versioned = clean_missing(dt[[gene_id_col]]),
    gene_name = clean_missing(dt[[gene_name_col]]),
    gene_type = clean_missing(dt[[gene_type_col]]),
    unstranded = suppressWarnings(as.numeric(dt[[count_col]])),
    tpm = suppressWarnings(as.numeric(dt[[tpm_col]]))
  )

  # Remove STAR summary pseudo-rows such as N_unmapped.
  out <- out[grepl("^ENSG", gene_id_versioned)]

  out[, ensembl_id := sub("\\..*$", "", gene_id_versioned)]

  if (anyDuplicated(out$gene_id_versioned)) {
    fail("Duplicated Ensembl gene IDs in STAR file: ", path)
  }

  out[]
}

reference_star <- read_star(selected_primary$file_path[1L])

tcga_gene_annotation <- reference_star[, .(
  gene_id_versioned,
  ensembl_id,
  gene_name,
  gene_type
)]

n_tcga_genes <- nrow(reference_star)
n_tcga_patients <- nrow(selected_primary)

tcga_counts <- matrix(
  NA_real_,
  nrow = n_tcga_genes,
  ncol = n_tcga_patients,
  dimnames = list(
    reference_star$gene_id_versioned,
    selected_primary$patient_id
  )
)

tcga_tpm <- matrix(
  NA_real_,
  nrow = n_tcga_genes,
  ncol = n_tcga_patients,
  dimnames = list(
    reference_star$gene_id_versioned,
    selected_primary$patient_id
  )
)

for (i in seq_len(n_tcga_patients)) {
  dt <- if (i == 1L) reference_star else read_star(selected_primary$file_path[i])

  if (!identical(dt$gene_id_versioned, reference_star$gene_id_versioned)) {
    idx <- match(reference_star$gene_id_versioned, dt$gene_id_versioned)

    if (anyNA(idx)) {
      fail(
        "Gene set mismatch in STAR file: ",
        selected_primary$file_path[i]
      )
    }

    dt <- dt[idx]
  }

  tcga_counts[, i] <- dt$unstranded
  tcga_tpm[, i] <- dt$tpm

  if (i %% 25L == 0L || i == n_tcga_patients) {
    log_msg(
      "  Read ", i, " / ", n_tcga_patients,
      " selected primary-tumour STAR files"
    )
  }
}

tcga_log2_tpm1 <- log2(tcga_tpm + 1)

rm(reference_star)
gc()


# ==============================================================================
# 16. TCGA: IL-17 FAMILY GENE MAPPING
# ==============================================================================

tcga_il17_list <- list()
counter <- 0L

gene_name_upper <- toupper(clean_missing(tcga_gene_annotation$gene_name))

for (canonical in names(IL17_ALIASES)) {
  aliases <- toupper(IL17_ALIASES[[canonical]])
  hit <- which(gene_name_upper %in% aliases)

  if (length(hit) > 0L) {
    tmp <- tcga_gene_annotation[hit]
    tmp[, canonical_gene := canonical]
    tmp[, alias_set := paste(aliases, collapse = "|")]
    counter <- counter + 1L
    tcga_il17_list[[counter]] <- tmp
  }
}

tcga_il17_mapping <- if (length(tcga_il17_list) > 0L) {
  rbindlist(tcga_il17_list, fill = TRUE)
} else {
  data.table()
}

if (nrow(tcga_il17_mapping) > 0L) {
  setcolorder(
    tcga_il17_mapping,
    c(
      "canonical_gene", "gene_id_versioned",
      "ensembl_id", "gene_name", "gene_type", "alias_set"
    )
  )
}

write_dt(tcga_il17_mapping,
         file.path(AUDIT_DIR, "TCGA_IL17_family_mapping.csv"))

log_msg(
  "TCGA IL17RB mapping: ",
  paste(
    tcga_il17_mapping[
      canonical_gene == "IL17RB",
      paste0(gene_name, " (", gene_id_versioned, ")")
    ],
    collapse = ", "
  )
)

tcga_il17rb_ids <- tcga_il17_mapping[
  canonical_gene == "IL17RB",
  gene_id_versioned
]
if (!"ENSG00000056736.10" %in% tcga_il17rb_ids) {
  warn_log(
    "Expected GENCODE v36 IL17RB identifier ENSG00000056736.10 was not detected. ",
    "Inspect TCGA_IL17_family_mapping.csv before downstream analysis."
  )
}


# ==============================================================================
# 17. TCGA: RECONSTRUCT CLEAN PATIENT-LEVEL CLINICAL METADATA
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: harmonising clinical metadata ----")

clinical_raw <- fread(
  clinical_file,
  sep = "\t",
  header = TRUE,
  data.table = TRUE,
  check.names = FALSE,
  fill = TRUE,
  na.strings = c("", "NA")
)
clinical_original_names <- names(clinical_raw)
setnames(clinical_raw, clean_names(names(clinical_raw)))

# Create a case crosswalk from the STAR/biospecimen map.
case_xwalk <- unique(star_map[, .(
  patient_id,
  case_id_sheet,
  case_uuid_bio,
  case_barcode_bio
)])

# Identify likely clinical case columns.
clinical_case_submitter_col <- pick_col(
  clinical_raw,
  c("case_submitter_id"),
  regex = "case.*submitter.*id",
  required = FALSE
)
clinical_case_id_col <- pick_col(
  clinical_raw,
  c("case_id"),
  regex = "(^|_)case_id$",
  required = FALSE
)
clinical_submitter_col <- pick_col(
  clinical_raw,
  c("submitter_id"),
  regex = "(^|_)submitter_id$",
  required = FALSE
)

clinical_raw[, clinical_case_raw := coalesce_columns(.SD, c(
  clinical_case_submitter_col,
  clinical_case_id_col,
  clinical_submitter_col
))]

clinical_raw[, patient_id := normalise_tcga_patient_id(clinical_case_raw)]

# For non-barcode IDs, resolve through UUID/barcode crosswalk when possible.
unresolved <- is.na(clinical_raw$patient_id) |
  !grepl("^TCGA-", clinical_raw$patient_id, ignore.case = TRUE)

if (any(unresolved)) {
  x <- clinical_raw$clinical_case_raw[unresolved]

  idx <- match(x, case_xwalk$case_uuid_bio)
  idx2 <- match(x, case_xwalk$case_id_sheet)
  idx3 <- match(x, case_xwalk$case_barcode_bio)

  use <- idx
  use[is.na(use)] <- idx2[is.na(use)]
  use[is.na(use)] <- idx3[is.na(use)]

  resolved <- case_xwalk$patient_id[use]
  ok <- !is.na(resolved)

  tmp_idx <- which(unresolved)
  clinical_raw$patient_id[tmp_idx[ok]] <- resolved[ok]
}

# Clinical source-column aliases.
age_index_col <- pick_col(
  clinical_raw,
  c("demographic_age_at_index", "age_at_index"),
  regex = "age_at_index$",
  required = FALSE
)
age_diag_col <- pick_col(
  clinical_raw,
  c("diagnoses_age_at_diagnosis", "age_at_diagnosis"),
  regex = "age_at_diagnosis$",
  required = FALSE
)
gender_col <- pick_col(
  clinical_raw,
  c("demographic_gender", "gender", "sex"),
  regex = "(^|_)gender$|(^|_)sex$",
  required = FALSE
)
stage_col <- pick_col(
  clinical_raw,
  c(
    "diagnoses_ajcc_pathologic_stage",
    "ajcc_pathologic_stage",
    "tumor_stage",
    "tumour_stage"
  ),
  regex = "ajcc.*pathologic.*stage$|tumou?r_stage$",
  required = FALSE
)
t_col <- pick_col(
  clinical_raw,
  c("diagnoses_ajcc_pathologic_t", "ajcc_pathologic_t"),
  regex = "ajcc.*pathologic_t$",
  required = FALSE
)
n_col <- pick_col(
  clinical_raw,
  c("diagnoses_ajcc_pathologic_n", "ajcc_pathologic_n"),
  regex = "ajcc.*pathologic_n$",
  required = FALSE
)
m_col <- pick_col(
  clinical_raw,
  c("diagnoses_ajcc_pathologic_m", "ajcc_pathologic_m"),
  regex = "ajcc.*pathologic_m$",
  required = FALSE
)
vital_col <- pick_col(
  clinical_raw,
  c("demographic_vital_status", "vital_status"),
  regex = "vital_status$",
  required = FALSE
)
death_col <- pick_col(
  clinical_raw,
  c("demographic_days_to_death", "days_to_death"),
  regex = "days_to_death$",
  required = FALSE
)
follow_col <- pick_col(
  clinical_raw,
  c("diagnoses_days_to_last_follow_up", "days_to_last_follow_up"),
  regex = "days_to_last_follow_up$",
  required = FALSE
)

get_or_na <- function(dt, col) {
  if (is.na(col) || !col %in% names(dt)) {
    rep(NA_character_, nrow(dt))
  } else {
    clean_missing(dt[[col]])
  }
}

clinical_work <- data.table(
  patient_id = clinical_raw$patient_id,
  age_at_index_raw = get_or_na(clinical_raw, age_index_col),
  age_at_diagnosis_raw = get_or_na(clinical_raw, age_diag_col),
  sex_raw = get_or_na(clinical_raw, gender_col),
  stage_raw = get_or_na(clinical_raw, stage_col),
  t_raw = get_or_na(clinical_raw, t_col),
  n_raw = get_or_na(clinical_raw, n_col),
  m_raw = get_or_na(clinical_raw, m_col),
  vital_status_raw = get_or_na(clinical_raw, vital_col),
  days_to_death_raw = get_or_na(clinical_raw, death_col),
  days_to_last_follow_up_raw = get_or_na(clinical_raw, follow_col)
)

clinical_work <- clinical_work[!is.na(patient_id)]

clinical_patient <- clinical_work[, .(
  age_at_index_raw = first_nonmissing(age_at_index_raw),
  age_at_diagnosis_raw = first_nonmissing(age_at_diagnosis_raw),
  sex = first_nonmissing(sex_raw),
  stage = first_nonmissing(stage_raw),
  pathologic_T = first_nonmissing(t_raw),
  pathologic_N = first_nonmissing(n_raw),
  pathologic_M = first_nonmissing(m_raw),
  vital_status = {
    z <- tolower(clean_missing(vital_status_raw))
    if (any(z %in% c("dead", "deceased"), na.rm = TRUE)) {
      "Dead"
    } else if (any(z %in% c("alive", "living"), na.rm = TRUE)) {
      "Alive"
    } else {
      first_nonmissing(vital_status_raw)
    }
  },
  days_to_death = max_nonmissing_numeric(days_to_death_raw),
  days_to_last_follow_up = max_nonmissing_numeric(days_to_last_follow_up_raw)
), by = patient_id]

clinical_patient[, age_years := {
  a_idx <- safe_numeric(age_at_index_raw)
  a_diag <- safe_numeric(age_at_diagnosis_raw)

  # GDC age_at_index is typically years; age_at_diagnosis may be days.
  out <- a_idx
  use_diag <- is.na(out) & !is.na(a_diag)
  out[use_diag] <- a_diag[use_diag] / 365.25
  out
}]

# Preserve detailed source categories and create harmonised variables for
# downstream cross-cohort modelling.  MX/NX/unknown categories are retained in
# the detailed fields but become NA in the grouped modelling variables.
clinical_patient[, sex := normalise_sex(sex)]
clinical_patient[, stage_detailed := clean_missing(stage)]
clinical_patient[, stage_group := normalise_stage_group(stage_detailed)]
clinical_patient[, pathologic_T_detailed := clean_missing(pathologic_T)]
clinical_patient[, pathologic_N_detailed := clean_missing(pathologic_N)]
clinical_patient[, pathologic_M_detailed := clean_missing(pathologic_M)]
clinical_patient[, pathologic_T_group :=
                   normalise_t_group(pathologic_T_detailed)]
clinical_patient[, pathologic_N_group :=
                   normalise_n_group(pathologic_N_detailed)]
clinical_patient[, pathologic_M_group :=
                   normalise_m_group(pathologic_M_detailed)]

clinical_patient[, os_event := fifelse(
  tolower(vital_status) %in% c("dead", "deceased"),
  1L,
  fifelse(
    tolower(vital_status) %in% c("alive", "living"),
    0L,
    fifelse(!is.na(days_to_death), 1L, NA_integer_)
  )
)]

clinical_patient[, os_time_days := fifelse(
  os_event == 1L,
  days_to_death,
  fifelse(os_event == 0L, days_to_last_follow_up, NA_real_)
)]

clinical_patient[, os_eligible :=
                   !is.na(os_event) &
                   !is.na(os_time_days) &
                   os_time_days >= 0]

# Follow-up export is retained and inventoried, but does not silently override
# clinical.tsv endpoint construction.
followup_raw <- data.table()
followup_endpoint_candidates <- data.table()

if (!is.na(followup_file)) {
  followup_raw <- fread(
    followup_file,
    sep = "\t",
    header = TRUE,
    data.table = TRUE,
    check.names = FALSE,
    fill = TRUE,
    na.strings = c("", "NA")
  )
  setnames(followup_raw, clean_names(names(followup_raw)))

  endpoint_hits <- grep(
    "dss|disease_specific|pfi|progression_free|dfi|disease_free|follow_up|survival",
    names(followup_raw),
    value = TRUE,
    ignore.case = TRUE
  )

  if (length(endpoint_hits) > 0L) {
    followup_endpoint_candidates <- data.table(
      source = "follow_up.tsv",
      candidate_column = endpoint_hits
    )
  }
}

clinical_endpoint_hits <- grep(
  "dss|disease_specific|pfi|progression_free|dfi|disease_free|survival",
  names(clinical_raw),
  value = TRUE,
  ignore.case = TRUE
)

endpoint_inventory <- rbindlist(
  list(
    data.table(
      source = "clinical.tsv",
      candidate_column = clinical_endpoint_hits
    ),
    followup_endpoint_candidates
  ),
  fill = TRUE
)

write_dt(endpoint_inventory,
         file.path(AUDIT_DIR, "TCGA_additional_endpoint_inventory.csv"))

# Merge selected expression specimens with patient-level clinical data.
tcga_metadata <- merge(
  selected_primary[, .(
    patient_id,
    file_id,
    file_name,
    sample_id = sample_id_sheet,
    sample_barcode,
    sample_type
  )],
  clinical_patient,
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

tcga_metadata <- tcga_metadata[match(colnames(tcga_counts), patient_id)]

if (!identical(tcga_metadata$patient_id, colnames(tcga_counts))) {
  fail("TCGA clinical metadata order does not match expression-matrix columns.")
}

clinical_fields <- c(
  "age_years", "sex", "stage_detailed", "stage_group",
  "pathologic_T_detailed", "pathologic_N_detailed", "pathologic_M_detailed",
  "pathologic_T_group", "pathologic_N_group", "pathologic_M_group",
  "vital_status", "days_to_death", "days_to_last_follow_up",
  "os_event", "os_time_days"
)

tcga_clinical_completeness <- rbindlist(lapply(
  clinical_fields,
  function(v) {
    x <- tcga_metadata[[v]]
    data.table(
      variable = v,
      total = length(x),
      available = sum(!is.na(x)),
      missing = sum(is.na(x))
    )
  }
))

# Endpoint eligibility is reported separately so a FALSE eligibility flag is
# not mistakenly counted as "available clinical data".
tcga_os_accounting <- data.table(
  endpoint = "OS",
  total_expression_patients = nrow(tcga_metadata),
  event_known = sum(!is.na(tcga_metadata$os_event)),
  time_known = sum(!is.na(tcga_metadata$os_time_days)),
  eligible = sum(tcga_metadata$os_eligible %in% TRUE),
  ineligible = sum(tcga_metadata$os_eligible %in% FALSE),
  events_among_eligible = sum(
    tcga_metadata$os_eligible %in% TRUE &
      tcga_metadata$os_event == 1L,
    na.rm = TRUE
  ),
  censored_among_eligible = sum(
    tcga_metadata$os_eligible %in% TRUE &
      tcga_metadata$os_event == 0L,
    na.rm = TRUE
  )
)

# Patient-level missingness detail for the variables most likely to enter later
# clinical models.  pathologic_M_group deliberately treats MX as non-evaluable.
tcga_missingness_detail <- tcga_metadata[, .(
  patient_id,
  sample_id,
  missing_age = is.na(age_years),
  missing_sex = is.na(sex),
  missing_stage_group = is.na(stage_group),
  missing_pathologic_T_group = is.na(pathologic_T_group),
  missing_pathologic_N_group = is.na(pathologic_N_group),
  missing_pathologic_M_group = is.na(pathologic_M_group),
  missing_vital_status = is.na(vital_status),
  missing_os_event = is.na(os_event),
  missing_os_time = is.na(os_time_days),
  os_eligible
)]

tcga_missingness_detail[, n_missing_model_fields :=
  rowSums(.SD),
  .SDcols = c(
    "missing_age", "missing_sex", "missing_stage_group",
    "missing_pathologic_T_group", "missing_pathologic_N_group",
    "missing_pathologic_M_group"
  )
]

write_dt(tcga_metadata,
         file.path(AUDIT_DIR, "TCGA_COAD_clean_metadata.csv"))
write_dt(tcga_clinical_completeness,
         file.path(AUDIT_DIR, "TCGA_clinical_completeness.csv"))
write_dt(tcga_os_accounting,
         file.path(AUDIT_DIR, "TCGA_OS_endpoint_accounting.csv"))
write_dt(tcga_missingness_detail,
         file.path(AUDIT_DIR, "TCGA_clinical_missingness_detail.csv"))


# ==============================================================================
# 18. TCGA: MOLECULAR-DATA INVENTORY ONLY
# ==============================================================================

log_msg("")
log_msg("---- TCGA-COAD: inventorying molecular-confounder source files ----")

mol_candidates <- tcga_inventory[
  category %in% c(
    "molecular_mutation_candidate",
    "molecular_MSI_MMR_candidate",
    "molecular_CNV_candidate",
    "molecular_CMS_candidate"
  )
]

if (nrow(mol_candidates) > 0L) {
  write_dt(
    mol_candidates[, .(
      file_name, relative_path, size_bytes, category
    )],
    file.path(AUDIT_DIR, "TCGA_molecular_candidate_files.csv")
  )
}

mutation_present <- any(
  tcga_inventory$category == "molecular_mutation_candidate"
)
msi_present <- any(
  tcga_inventory$category == "molecular_MSI_MMR_candidate"
)
cms_present <- any(
  tcga_inventory$category == "molecular_CMS_candidate"
)

tcga_molecular_inventory <- data.table(
  target = c(
    "KRAS mutation",
    "BRAF mutation",
    "TMB",
    "MSI/MMR",
    "CMS"
  ),
  source_data_candidate_present = c(
    mutation_present,
    mutation_present,
    mutation_present,
    msi_present,
    cms_present
  ),
  note = c(
    "Requires later mutation-file parsing; not analysed in Script 01.",
    "Requires later mutation-file parsing; not analysed in Script 01.",
    "Potentially derivable from appropriate somatic mutation data; not calculated here.",
    "Direct/derived MSI or MMR source must be verified before analysis.",
    "Use only if a reproducible CMS source/classifier is established."
  )
)

write_dt(tcga_molecular_inventory,
         file.path(AUDIT_DIR, "TCGA_molecular_data_inventory.csv"))


# ==============================================================================
# 19. SAMPLE-LEVEL EXCLUSION / RETENTION LOG
# ==============================================================================

log_msg("")
log_msg("---- Building sample-accounting/exclusion log ----")

exclusion_log <- data.table(
  dataset = character(),
  patient_id = character(),
  sample_id = character(),
  file_id = character(),
  action = character(),
  pipeline_stage = character(),
  reason = character()
)

# GSE non-tumour samples are retained in the master object but are not part of
# tumour survival modelling unless a later analysis explicitly requires them.
if (any(gse_metadata$tissue_class == "Non-tumour")) {
  exclusion_log <- rbind(
    exclusion_log,
    gse_metadata[
      tissue_class == "Non-tumour",
      .(
        dataset = "GSE39582",
        patient_id = NA_character_,
        sample_id,
        file_id = NA_character_,
        action = "retained_reference_sample",
        pipeline_stage = "harmonisation",
        reason = "Non-tumour tissue; retained for expression comparison, not automatically eligible for tumour survival analysis"
      )
    ],
    fill = TRUE
  )
}

# TCGA non-primary RNA samples are retained in the raw audit but not in the
# frozen primary-tumour patient-level expression object.
non_primary <- star_map[
  !grepl("^primary tumou?r$", sample_type_normalised)
]

if (nrow(non_primary) > 0L) {
  exclusion_log <- rbind(
    exclusion_log,
    non_primary[, .(
      dataset = "TCGA-COAD",
      patient_id,
      sample_id = sample_id_sheet,
      file_id,
      action = "not_in_primary_tumour_expression_object",
      pipeline_stage = "sample_type_filter",
      reason = paste0("Sample type: ", sample_type)
    )],
    fill = TRUE
  )
}

# Duplicate primary files not selected.
dup_not_selected <- primary_map[
  n_primary_files_for_patient > 1L &
    selected_primary == FALSE
]

if (nrow(dup_not_selected) > 0L) {
  exclusion_log <- rbind(
    exclusion_log,
    dup_not_selected[, .(
      dataset = "TCGA-COAD",
      patient_id,
      sample_id = sample_id_sheet,
      file_id,
      action = "duplicate_primary_not_selected",
      pipeline_stage = "duplicate_resolution",
      reason = paste0(
        "Another primary-tumour RNA file for this patient was retained by the prespecified deterministic identifier-based rule; deterministic rank=",
        deterministic_rank
      )
    )],
    fill = TRUE
  )
}

write_dt(exclusion_log,
         file.path(AUDIT_DIR, "bulk_sample_accounting_exclusion_log.csv"))


# ==============================================================================
# 20. TCGA SAMPLE ACCOUNTING SUMMARY
# ==============================================================================

tcga_sample_accounting <- data.table(
  metric = c(
    "All local STAR files",
    "Primary tumour STAR files",
    "Solid tissue normal STAR files",
    "Recurrent tumour STAR files",
    "Metastatic STAR files",
    "Unique patients represented by primary tumour files",
    "Patients with >1 primary tumour RNA file",
    "Selected primary tumour patients in frozen object"
  ),
  n = c(
    length(star_files),
    n_primary,
    n_normal,
    n_recurrent,
    n_metastatic,
    n_primary_patients,
    n_duplicate_patients,
    n_selected_primary
  )
)

write_dt(tcga_sample_accounting,
         file.path(AUDIT_DIR, "TCGA_sample_accounting.csv"))


# ==============================================================================
# 21. SOURCE-FILE CHECKSUMS / PROVENANCE
# ==============================================================================

log_msg("")
log_msg("---- Recording source-file provenance ----")

key_source_files <- c(
  GSE_MATRIX_FILE,
  GPL570_FILE,
  manifest_file,
  sample_sheet_file,
  clinical_file
)

if (!is.na(followup_file)) {
  key_source_files <- c(key_source_files, followup_file)
}
if (!is.na(biospecimen_sample_file)) {
  key_source_files <- c(key_source_files, biospecimen_sample_file)
}
if (!is.na(metadata_json_file)) {
  key_source_files <- c(key_source_files, metadata_json_file)
}
if (!is.na(files_table_file)) {
  key_source_files <- c(key_source_files, files_table_file)
}

source_checksums <- md5_table(key_source_files)

source_checksums[, dataset := fifelse(
  grepl("/GSE39582/", file_path),
  "GSE39582",
  "TCGA-COAD"
)]

write_dt(source_checksums,
         file.path(AUDIT_DIR, "key_input_file_checksums.csv"))


# ==============================================================================
# 22. CREATE THE TWO FROZEN MASTER COHORT OBJECTS
# ==============================================================================

log_msg("")
log_msg("---- Creating frozen harmonised cohort objects ----")
log_msg("Frozen-object portability rule: no run timestamps or absolute local paths are embedded in the RDS objects.")

gse_provenance <- list(
  dataset = "GSE39582",
  # Store project-relative source paths inside the frozen object so that moving
  # the complete reproducibility folder does not change the object bytes.
  source_expression_file = relative_path(GSE_MATRIX_FILE, PROJECT_ROOT),
  source_platform_file = relative_path(GPL570_FILE, PROJECT_ROOT),
  source_expression_md5 = unname(tools::md5sum(GSE_MATRIX_FILE)),
  source_platform_md5 = unname(tools::md5sum(GPL570_FILE)),
  source_normalisation = paste(
    "Processed matrix deposited in GEO.",
    "According to GEO metadata, original submitters performed RMA",
    "normalisation and ComBat batch adjustment."
  ),
  cross_cohort_batch_correction = "None",
  harmonisation_script_version = "01_audit_and_harmonize_bulk_datasets_v3_FINAL.R / v1.3",
  clinical_harmonisation = paste(
    "GSE source fields retained; standardised age, sex, stage/T/N/M,",
    "adjuvant chemotherapy, OS, RFS, MMR, KRAS, BRAF and explicit",
    "dependancy_sample-based tumour-normal pair identifiers created."
  ),
  probe_collapse_rule = paste(
    "Probes mapping to multiple distinct genes excluded;",
    "multiple unambiguous probes per gene collapsed using within-sample median."
  ),
  expected_repository_samples = EXPECTED_GSE_SAMPLES,
  detected_samples = n_gse_samples,
  expected_repository_probes = EXPECTED_GSE_PROBES,
  detected_probes = n_gse_probes
)

GSE39582_clean_harmonized <- list(
  object_version = "1.2-v3",
  dataset = "GSE39582",
  probe_expression = gse_probe_expression,
  gene_expression = gse_gene_expression,
  metadata = gse_metadata,
  metadata_raw = gse_meta_raw,
  metadata_characteristics_long = char_long,
  probe_annotation_raw = gpl_raw,
  probe_to_gene = probe_to_gene,
  il17_mapping = gse_il17_mapping,
  sample_accounting = gse_sample_accounting,
  gene_collapse_summary = gse_gene_collapse_summary,
  clinical_completeness = gse_clinical_completeness,
  survival_endpoint_accounting = gse_survival_accounting,
  tumour_normal_pair_accounting = gse_pair_accounting,
  harmonized_clinical_dictionary = gse_clinical_dictionary,
  provenance = gse_provenance
)

tcga_provenance <- list(
  dataset = "TCGA-COAD",
  # Store project-relative source paths inside the frozen object.
  GDC_manifest = relative_path(manifest_file, PROJECT_ROOT),
  GDC_sample_sheet = relative_path(sample_sheet_file, PROJECT_ROOT),
  clinical_file = relative_path(clinical_file, PROJECT_ROOT),
  STAR_physical_file_count = n_star_physical,
  STAR_unique_file_count = length(star_files),
  STAR_MD5_verified = VERIFY_STAR_MD5,
  STAR_MD5_failures = if (VERIFY_STAR_MD5)
    sum(star_map$md5_match %in% FALSE, na.rm = TRUE)
  else NA_integer_,
  patient_unit = "one deterministically selected Primary Tumor RNA-seq file per patient",
  duplicate_selection_rule = paste(
    "Primary Tumor only; lexicographic sample barcode/sample ID;",
    "then GDC file ID. Outcome-independent."
  ),
  harmonisation_script_version = "01_audit_and_harmonize_bulk_datasets_v3_FINAL.R / v1.3",
  missing_token_rule = paste(
    "Standard missing tokens plus GDC export tokens with accidental outer",
    "apostrophes/quotes are converted to NA before clinical harmonisation."
  ),
  clinical_harmonisation = paste(
    "Preserves detailed GDC stage/T/N/M; additionally creates stage_group",
    "and grouped T/N/M variables. MX/NX/non-specific categories are not",
    "treated as evaluable grouped covariates."
  ),
  primary_expression_representation = TCGA_PRIMARY_EXPRESSION,
  retained_expression_units = c(
    "unstranded raw counts",
    "TPM",
    "log2(TPM+1)"
  ),
  cross_cohort_batch_correction = "None"
)

# --------------------------------------------------------------------------
# Portable frozen-object copies of audit tables. The live audit tables retain
# absolute local paths for troubleshooting, but frozen master objects must not
# encode machine-specific absolute paths or file modification timestamps.
# --------------------------------------------------------------------------

relativise_path_column <- function(dt, column_name, root = PROJECT_ROOT) {
  out <- data.table::copy(dt)
  if (column_name %in% names(out)) {
    vals <- out[[column_name]]
    vals2 <- vapply(
      vals,
      function(z) {
        if (is.na(z) || !nzchar(z)) return(NA_character_)
        relative_path(z, root)
      },
      character(1)
    )
    out[, (column_name) := vals2]
  }
  out
}

star_map_frozen <- relativise_path_column(star_map, "file_path")
selected_primary_frozen <- relativise_path_column(selected_primary, "file_path")
duplicate_primary_frozen <- relativise_path_column(duplicate_primary, "file_path")

tcga_molecular_inventory_frozen <- data.table::copy(tcga_molecular_inventory)
if ("full_path" %in% names(tcga_molecular_inventory_frozen)) {
  tcga_molecular_inventory_frozen <- relativise_path_column(
    tcga_molecular_inventory_frozen, "full_path"
  )
}
if ("modified_time" %in% names(tcga_molecular_inventory_frozen)) {
  tcga_molecular_inventory_frozen[, modified_time := NULL]
}

TCGA_COAD_clean_harmonized <- list(
  object_version = "1.2-v3",
  dataset = "TCGA-COAD",
  counts = tcga_counts,
  tpm = tcga_tpm,
  log2_tpm1 = tcga_log2_tpm1,
  metadata = tcga_metadata,
  clinical_patient = clinical_patient,
  clinical_raw = clinical_raw,
  followup_raw = followup_raw,
  gene_annotation = tcga_gene_annotation,
  sample_map_all_STAR = star_map_frozen,
  selected_primary_samples = selected_primary_frozen,
  duplicate_resolution = duplicate_primary_frozen,
  il17_mapping = tcga_il17_mapping,
  sample_accounting = tcga_sample_accounting,
  clinical_completeness = tcga_clinical_completeness,
  os_endpoint_accounting = tcga_os_accounting,
  clinical_missingness_detail = tcga_missingness_detail,
  molecular_data_inventory = tcga_molecular_inventory_frozen,
  provenance = tcga_provenance
)

gse_rds <- file.path(HARM_DIR, "GSE39582_clean_harmonized.rds")
tcga_rds <- file.path(HARM_DIR, "TCGA_COAD_clean_harmonized.rds")

saveRDS(
  GSE39582_clean_harmonized,
  gse_rds,
  compress = TRUE
)
log_msg("Saved frozen GSE object: ", relative_path(gse_rds, PROJECT_ROOT))

saveRDS(
  TCGA_COAD_clean_harmonized,
  tcga_rds,
  compress = TRUE
)
log_msg("Saved frozen TCGA object: ", relative_path(tcga_rds, PROJECT_ROOT))


# ==============================================================================
# 23. FREEZE MANIFEST FOR DOWNSTREAM SCRIPTS
# ==============================================================================

freeze_manifest <- data.table(
  dataset = c("GSE39582", "TCGA-COAD"),
  file = c(basename(gse_rds), basename(tcga_rds)),
  relative_path = c(
    relative_path(gse_rds, PROJECT_ROOT),
    relative_path(tcga_rds, PROJECT_ROOT)
  ),
  size_bytes = c(file.info(gse_rds)$size, file.info(tcga_rds)$size),
  md5 = unname(tools::md5sum(c(gse_rds, tcga_rds))),
  portable_freeze = TRUE,
  created = as.character(Sys.time())
)

write_dt(freeze_manifest,
         file.path(HARM_DIR, "bulk_dataset_freeze_manifest.csv"))


# ==============================================================================
# 24. SESSION INFORMATION
# ==============================================================================

session_path <- file.path(LOG_DIR, "sessionInfo.txt")
writeLines(capture.output(sessionInfo()), session_path)


# ==============================================================================
# 25. HUMAN-READABLE AUDIT SUMMARY
# ==============================================================================

audit_summary_path <- file.path(AUDIT_DIR, "bulk_audit_summary.txt")

summary_lines <- c(
  "============================================================",
  "IL17RB BULK REANALYSIS - AUDIT AND HARMONISATION COMPLETE",
  "============================================================",
  "",
  "GSE39582",
  paste0("Deposited samples detected:              ", n_gse_samples),
  paste0("Expression probes detected:              ", n_gse_probes),
  paste0("GPL570 probes detected:                  ", n_gpl_probes),
  paste0("Gene-level features after collapse:      ", nrow(gse_gene_expression)),
  paste0("IL17RB probes detected:                  ",
         paste(il17rb_gse_probes, collapse = ", ")),
  paste0("Explicit tumour-normal links:            ",
         gse_pair_accounting[
           metric == "Complete pair IDs represented by both tumour and non-tumour", n
         ]),
  paste0("Tumour samples OS-eligible:              ",
         gse_survival_accounting[scope == "Tumour" & endpoint == "OS", eligible]),
  paste0("Tumour samples RFS-eligible:             ",
         gse_survival_accounting[scope == "Tumour" & endpoint == "RFS", eligible]),
  "",
  "TCGA-COAD",
  paste0("STAR physical files located:             ", n_star_physical),
  paste0("STAR unique logical files retained:       ", length(star_files)),
  paste0("Primary tumour files:                    ", n_primary),
  paste0("Solid tissue normal files:               ", n_normal),
  paste0("Recurrent tumour files:                  ", n_recurrent),
  paste0("Metastatic files:                        ", n_metastatic),
  paste0("Unique primary-tumour patients:          ", n_primary_patients),
  paste0("Patients with duplicate primary files:   ", n_duplicate_patients),
  paste0("Final patient-level primary cohort:      ", n_selected_primary),
  paste0("OS-eligible primary patients:            ", tcga_os_accounting$eligible),
  paste0("Patients with missing stage group:       ",
         tcga_clinical_completeness[
           variable == "stage_group", missing
         ]),
  paste0(
    "MD5 checks passed:                      ",
    if (VERIFY_STAR_MD5) sum(star_map$md5_match %in% TRUE, na.rm = TRUE)
    else "NOT RUN"
  ),
  paste0(
    "MD5 failures:                           ",
    if (VERIFY_STAR_MD5) sum(star_map$md5_match %in% FALSE, na.rm = TRUE)
    else "NOT RUN"
  ),
  "",
  "Frozen master datasets",
  paste0("  ", relative_path(gse_rds, PROJECT_ROOT)),
  paste0("  ", relative_path(tcga_rds, PROJECT_ROOT)),
  "",
  "Analysis scope",
  "Survival association analyses are not performed in this script.",
  "Cox models are not fitted in this script.",
  "Expression cutpoints are not selected in this script.",
  "Predictive modelling and decision-curve analyses are not performed in this script.",
  "Molecular-confounder association testing is not performed in this script.",
  "Publication figures are not generated in this script.",
  "",
  "Clinical QC outputs are written for use by downstream analyses.",
  "============================================================"
)

writeLines(summary_lines, audit_summary_path)

log_msg("")
for (ln in summary_lines) log_msg(ln)

log_msg("")
log_msg("Script 01 finished successfully.")
