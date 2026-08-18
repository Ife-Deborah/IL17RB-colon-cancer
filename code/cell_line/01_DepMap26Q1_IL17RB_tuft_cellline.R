# ============================================================
# DepMap Public 26Q1
# IL17RB expression and IL17RB-independent tuft-cell programme
# in colon adenocarcinoma cell lines
#
# Primary objective:
#   1) Characterise IL17RB expression across strict colon
#      adenocarcinoma cell-line models.
#   2) Test whether continuous IL17RB expression is associated
#      with a predefined IL17RB-independent tuft-cell module.
#
# Secondary objectives:
#   - Descriptive median high/low comparison of tuft-module score.
#   - Gene-level associations for all predefined tuft genes,
#     with BH-FDR correction across the complete nine-gene family.
#   - Nominate IL17RB-high and IL17RB-low models for future
#     experimental perturbation studies.
#
# Publication figure (six panels):
#   A) ranked IL17RB expression
#   B) IL17RB vs predefined tuft-module score (primary)
#   C) tuft-module score by secondary median IL17RB group
#   D) IL17RB vs prespecified representative tuft marker POU2F3
#   E) complete nine-gene Spearman association summary with BH-FDR
#   F) candidate IL17RB-high/low model heatmap
#
# DepMap 26Q1 expression values are already log-transformed TPM;
# no additional log transformation is applied.
#
# Expected input files in the Cell_Line folder:
#   Model.csv (or Model (2).csv etc.)
#   OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv
#   README.txt (optional for the analysis, retained for provenance)
#
# Run this script with the working directory set to Cell_Line.
# ============================================================

options(stringsAsFactors = FALSE)

# ----------------------------
# 0. Packages
# ----------------------------
required_pkgs <- c(
  "data.table",
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggrepel",
  "patchwork",
  "readr",
  "stringr"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(readr)
  library(stringr)
})

# ----------------------------
# 1. Locate input files
# ----------------------------
project_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

find_one_file <- function(pattern, label) {
  hits <- list.files(
    project_dir,
    pattern = pattern,
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (length(hits) == 0) {
    stop(
      "Could not find ", label, " in:\n", project_dir,
      "\nExpected filename matching: ", pattern
    )
  }
  if (length(hits) > 1) {
    message(
      "Multiple files matched ", label, ". Using:\n",
      basename(hits[1]),
      "\nOther matches:\n",
      paste(basename(hits[-1]), collapse = "\n")
    )
  }
  hits[1]
}

model_file <- find_one_file(
  "^Model.*\\.csv$",
  "DepMap Model.csv"
)

expr_file <- find_one_file(
  "^OmicsExpressionTPMLogp1HumanProteinCodingGenes.*\\.csv$",
  "DepMap protein-coding log-TPM expression file"
)

readme_hits <- list.files(
  project_dir,
  pattern = "^README.*\\.txt$",
  full.names = TRUE,
  ignore.case = TRUE
)
readme_file <- if (length(readme_hits) > 0) readme_hits[1] else NA_character_

out_dir <- file.path(project_dir, "IL17RB_tuft_26Q1_outputs")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

message("Project directory: ", project_dir)
message("Model file: ", basename(model_file))
message("Expression file: ", basename(expr_file))
if (!is.na(readme_file)) message("README file: ", basename(readme_file))

# ----------------------------
# 2. Predefined biological design
# ----------------------------

# Strict paper-aligned colon definition.
target_primary_disease <- "Colorectal Adenocarcinoma"
target_subtype <- "Colon Adenocarcinoma"
target_model_type <- "Cell Line"

# IL17RB-independent tuft programme transported from the
# donor-aware single-cell analysis.
tuft_genes_manuscript <- c(
  "POU2F3",
  "TRPM5",
  "AVIL",
  "IL25",
  "CHAT",
  "PTGS1",
  "SH2D6",
  "LRMP",
  "RGS13"
)

# DepMap 26Q1 uses the current symbol IRAG2 for the gene
# historically/previously labelled LRMP. We read IRAG2 and
# rename it to LRMP in the analysis tables so the module
# definition remains aligned with the single-cell manuscript.
depmap_symbol_for <- c(
  POU2F3 = "POU2F3",
  TRPM5  = "TRPM5",
  AVIL   = "AVIL",
  IL25   = "IL25",
  CHAT   = "CHAT",
  PTGS1  = "PTGS1",
  SH2D6  = "SH2D6",
  LRMP   = "IRAG2",
  RGS13  = "RGS13"
)

analysis_genes <- c("IL17RB", tuft_genes_manuscript)

# ----------------------------
# 3. Read Model metadata
# ----------------------------
model <- fread(model_file, data.table = FALSE, check.names = FALSE)

required_model_cols <- c(
  "ModelID",
  "CellLineName",
  "OncotreeLineage",
  "OncotreePrimaryDisease",
  "OncotreeSubtype",
  "OncotreeCode",
  "ModelType",
  "PrimaryOrMetastasis"
)

missing_model_cols <- setdiff(required_model_cols, names(model))
if (length(missing_model_cols) > 0) {
  stop(
    "Model.csv is missing required column(s): ",
    paste(missing_model_cols, collapse = ", ")
  )
}

# ----------------------------
# 4. Read only needed expression columns
#    from the large DepMap matrix
# ----------------------------

expr_header <- names(
  fread(expr_file, nrows = 0, data.table = FALSE, check.names = FALSE)
)

find_gene_column <- function(symbol) {
  # DepMap format is SYMBOL (EntrezID)
  hits <- grep(
    paste0("^", symbol, " \\("),
    expr_header,
    value = TRUE
  )
  if (length(hits) != 1) {
    stop(
      "Expected exactly one expression column for ", symbol,
      "; found ", length(hits), ". Matches: ",
      paste(hits, collapse = ", ")
    )
  }
  hits
}

il17rb_col <- find_gene_column("IL17RB")

tuft_depmap_cols <- vapply(
  depmap_symbol_for,
  find_gene_column,
  character(1)
)

meta_expr_cols <- c(
  "ModelID",
  "IsDefaultEntryForModel"
)

missing_meta_expr <- setdiff(meta_expr_cols, expr_header)
if (length(missing_meta_expr) > 0) {
  stop(
    "Expression file is missing required metadata column(s): ",
    paste(missing_meta_expr, collapse = ", ")
  )
}

cols_to_read <- unique(c(
  meta_expr_cols,
  il17rb_col,
  unname(tuft_depmap_cols)
))

message("Reading selected columns from expression matrix...")
expr <- fread(
  expr_file,
  select = cols_to_read,
  data.table = FALSE,
  check.names = FALSE
)

# Keep one default RNA profile per DepMap model.
expr <- expr %>%
  filter(
    tolower(trimws(as.character(IsDefaultEntryForModel))) == "yes"
  )

if (anyDuplicated(expr$ModelID) > 0) {
  dup_ids <- unique(expr$ModelID[duplicated(expr$ModelID)])
  stop(
    "More than one default expression profile remains for ModelID(s): ",
    paste(dup_ids, collapse = ", ")
  )
}

# Rename expression columns to manuscript-friendly gene symbols.
rename_map <- c(
  IL17RB = il17rb_col,
  POU2F3 = tuft_depmap_cols[["POU2F3"]],
  TRPM5  = tuft_depmap_cols[["TRPM5"]],
  AVIL   = tuft_depmap_cols[["AVIL"]],
  IL25   = tuft_depmap_cols[["IL25"]],
  CHAT   = tuft_depmap_cols[["CHAT"]],
  PTGS1  = tuft_depmap_cols[["PTGS1"]],
  SH2D6  = tuft_depmap_cols[["SH2D6"]],
  LRMP   = tuft_depmap_cols[["LRMP"]],
  RGS13  = tuft_depmap_cols[["RGS13"]]
)

for (new_name in names(rename_map)) {
  old_name <- unname(rename_map[[new_name]])
  names(expr)[names(expr) == old_name] <- new_name
}

# ----------------------------
# 5. Strict colon adenocarcinoma selection
# ----------------------------

dat <- model %>%
  select(all_of(required_model_cols)) %>%
  inner_join(expr, by = "ModelID") %>%
  filter(
    OncotreePrimaryDisease == target_primary_disease,
    OncotreeSubtype == target_subtype,
    ModelType == target_model_type
  ) %>%
  distinct(ModelID, .keep_all = TRUE)

# Coerce analysis genes explicitly to numeric.
dat <- dat %>%
  mutate(
    across(all_of(analysis_genes), as.numeric)
  )

if (nrow(dat) < 20) {
  stop(
    "Unexpectedly small strict-colon sample after filtering: N = ",
    nrow(dat),
    ". Check the DepMap release and metadata fields."
  )
}

if (anyDuplicated(dat$ModelID) > 0) {
  stop("Duplicate ModelIDs remain after strict-colon filtering.")
}

missing_by_gene <- vapply(
  dat[analysis_genes],
  function(x) sum(is.na(x)),
  integer(1)
)

if (any(missing_by_gene > 0)) {
  warning(
    "Missing expression values detected:\n",
    paste(
      names(missing_by_gene),
      missing_by_gene,
      sep = ": ",
      collapse = "\n"
    )
  )
}

message("Strict colon adenocarcinoma models retained: N = ", nrow(dat))

# ----------------------------
# 6. Sample accounting
# ----------------------------

accounting <- tibble(
  Step = c(
    "Models in Model.csv",
    "Models with default 26Q1 expression profile",
    "Strict colon adenocarcinoma cell lines"
  ),
  N = c(
    nrow(model),
    nrow(expr),
    nrow(dat)
  ),
  Definition = c(
    "All models in DepMap Model.csv",
    "IsDefaultEntryForModel == Yes",
    paste0(
      "OncotreePrimaryDisease == '", target_primary_disease,
      "'; OncotreeSubtype == '", target_subtype,
      "'; ModelType == '", target_model_type, "'"
    )
  )
)

write_csv(
  accounting,
  file.path(tab_dir, "00_sample_accounting.csv")
)

# ----------------------------
# 7. Construct IL17RB-independent tuft-module score
# ----------------------------

# Match the single-cell strategy:
# standardise each tuft gene across the selected biological units
# and average the gene-level z scores.
z_matrix <- sapply(
  tuft_genes_manuscript,
  function(g) {
    x <- dat[[g]]
    sx <- sd(x, na.rm = TRUE)
    if (!is.finite(sx) || sx == 0) {
      stop("Cannot standardise ", g, ": zero or non-finite SD.")
    }
    (x - mean(x, na.rm = TRUE)) / sx
  }
)

colnames(z_matrix) <- paste0(tuft_genes_manuscript, "_z")

dat$TuftModuleScore <- rowMeans(z_matrix, na.rm = FALSE)

# Median split is SECONDARY/DESCRIPTIVE only.
median_il17rb <- median(dat$IL17RB, na.rm = TRUE)

dat <- dat %>%
  mutate(
    IL17RB_Group = ifelse(
      IL17RB >= median_il17rb,
      "High",
      "Low"
    ),
    IL17RB_Group = factor(
      IL17RB_Group,
      levels = c("Low", "High")
    )
  )

# ----------------------------
# 8. PRIMARY analysis:
#    continuous IL17RB vs tuft-module score
# ----------------------------

primary_complete <- dat %>%
  filter(
    !is.na(IL17RB),
    !is.na(TuftModuleScore)
  )

primary_cor <- suppressWarnings(
  cor.test(
    primary_complete$IL17RB,
    primary_complete$TuftModuleScore,
    method = "spearman",
    exact = FALSE
  )
)

primary_result <- tibble(
  Analysis = "Continuous IL17RB vs IL17RB-independent tuft-module score",
  Method = "Spearman rank correlation",
  N = nrow(primary_complete),
  Estimate = unname(primary_cor$estimate),
  Statistic = unname(primary_cor$statistic),
  P_value = primary_cor$p.value,
  Median_IL17RB = median_il17rb
)

write_csv(
  primary_result,
  file.path(tab_dir, "01_primary_tuft_module_association.csv")
)

# ----------------------------
# 9. SECONDARY:
#    tuft-module score by median IL17RB group
# ----------------------------

group_complete <- dat %>%
  filter(
    !is.na(IL17RB_Group),
    !is.na(TuftModuleScore)
  )

secondary_wilcox <- wilcox.test(
  TuftModuleScore ~ IL17RB_Group,
  data = group_complete,
  exact = FALSE,
  conf.int = FALSE
)

secondary_result <- group_complete %>%
  group_by(IL17RB_Group) %>%
  summarise(
    N = n(),
    Median_TuftModuleScore = median(TuftModuleScore),
    IQR_TuftModuleScore = IQR(TuftModuleScore),
    .groups = "drop"
  ) %>%
  mutate(
    Wilcoxon_W = unname(secondary_wilcox$statistic),
    P_value = secondary_wilcox$p.value
  )

write_csv(
  secondary_result,
  file.path(tab_dir, "02_secondary_high_low_module_comparison.csv")
)

# ----------------------------
# 10. Gene-level Spearman associations
#     COMPLETE nine-gene family + BH-FDR
# ----------------------------

gene_spearman <- lapply(
  tuft_genes_manuscript,
  function(g) {
    tmp <- dat %>%
      select(IL17RB, all_of(g)) %>%
      filter(
        !is.na(IL17RB),
        !is.na(.data[[g]])
      )

    ct <- suppressWarnings(
      cor.test(
        tmp$IL17RB,
        tmp[[g]],
        method = "spearman",
        exact = FALSE
      )
    )

    tibble(
      Gene = g,
      N = nrow(tmp),
      Spearman_rho = unname(ct$estimate),
      P_value = ct$p.value
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    BH_q = p.adjust(P_value, method = "BH")
  ) %>%
  arrange(BH_q, P_value)

write_csv(
  gene_spearman,
  file.path(tab_dir, "03_gene_level_spearman_complete.csv")
)

# ----------------------------
# 11. Gene-level median-group comparisons
#     COMPLETE nine-gene family + BH-FDR
# ----------------------------

gene_wilcox <- lapply(
  tuft_genes_manuscript,
  function(g) {
    tmp <- dat %>%
      select(IL17RB_Group, all_of(g)) %>%
      filter(
        !is.na(IL17RB_Group),
        !is.na(.data[[g]])
      )

    wt <- wilcox.test(
      tmp[[g]] ~ tmp$IL17RB_Group,
      exact = FALSE
    )

    low_vals <- tmp[[g]][tmp$IL17RB_Group == "Low"]
    high_vals <- tmp[[g]][tmp$IL17RB_Group == "High"]

    tibble(
      Gene = g,
      N_Low = length(low_vals),
      N_High = length(high_vals),
      Median_Low = median(low_vals),
      Median_High = median(high_vals),
      Median_Difference_High_minus_Low =
        median(high_vals) - median(low_vals),
      Wilcoxon_W = unname(wt$statistic),
      P_value = wt$p.value
    )
  }
) %>%
  bind_rows() %>%
  mutate(
    BH_q = p.adjust(P_value, method = "BH")
  ) %>%
  arrange(BH_q, P_value)

write_csv(
  gene_wilcox,
  file.path(tab_dir, "04_gene_level_high_low_wilcoxon_complete.csv")
)

# ----------------------------
# 12. Expression/detection summary
# ----------------------------

gene_detection <- lapply(
  analysis_genes,
  function(g) {
    x <- dat[[g]]

    tibble(
      Gene = g,
      N = sum(!is.na(x)),
      N_nonzero = sum(x > 0, na.rm = TRUE),
      Percent_nonzero = 100 * mean(x > 0, na.rm = TRUE),
      Median = median(x, na.rm = TRUE),
      Q1 = quantile(x, 0.25, na.rm = TRUE),
      Q3 = quantile(x, 0.75, na.rm = TRUE),
      Min = min(x, na.rm = TRUE),
      Max = max(x, na.rm = TRUE)
    )
  }
) %>%
  bind_rows()

write_csv(
  gene_detection,
  file.path(tab_dir, "05_gene_expression_detection_summary.csv")
)

# ----------------------------
# 13. Complete per-model supplementary table
# ----------------------------

cell_line_table <- dat %>%
  select(
    ModelID,
    CellLineName,
    OncotreePrimaryDisease,
    OncotreeSubtype,
    OncotreeCode,
    PrimaryOrMetastasis,
    IL17RB,
    all_of(tuft_genes_manuscript),
    TuftModuleScore,
    IL17RB_Group
  ) %>%
  arrange(desc(IL17RB))

write_csv(
  cell_line_table,
  file.path(tab_dir, "06_all_cell_lines_expression_and_tuft_score.csv")
)

# ----------------------------
# 14. Candidate experimental models
# ----------------------------

n_candidates_each_end <- min(8, floor(nrow(dat) / 4))

candidate_models <- bind_rows(
  dat %>%
    arrange(desc(IL17RB)) %>%
    slice_head(n = n_candidates_each_end) %>%
    mutate(CandidateClass = "IL17RB-high candidate"),
  dat %>%
    arrange(IL17RB) %>%
    slice_head(n = n_candidates_each_end) %>%
    mutate(CandidateClass = "IL17RB-low candidate")
) %>%
  select(
    CandidateClass,
    ModelID,
    CellLineName,
    IL17RB,
    TuftModuleScore,
    all_of(tuft_genes_manuscript)
  )

write_csv(
  candidate_models,
  file.path(tab_dir, "07_candidate_high_low_models.csv")
)

# ----------------------------
# ----------------------------
# 15. Figure A:
#     ranked IL17RB expression
# ----------------------------

rank_df <- dat %>%
  arrange(desc(IL17RB)) %>%
  mutate(
    Rank = row_number(),
    Label = ifelse(
      Rank <= 5 | Rank > n() - 5,
      CellLineName,
      NA_character_
    )
  )

pA <- ggplot(
  rank_df,
  aes(
    x = Rank,
    y = IL17RB,
    fill = IL17RB_Group
  )
) +
  geom_col(width = 0.88) +
  geom_hline(
    yintercept = median_il17rb,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  ggrepel::geom_text_repel(
    aes(label = Label),
    na.rm = TRUE,
    size = 3,
    box.padding = 0.35,
    point.padding = 0.2,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +
  labs(
    title = "A  IL17RB expression across colon adenocarcinoma cell lines",
    subtitle = paste0(
      "DepMap Public 26Q1; N = ", nrow(rank_df),
      "; dashed line = median"
    ),
    x = "Ranked cell line",
    y = "IL17RB expression [log-transformed TPM]",
    fill = "Median group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 16. Figure B:
#     PRIMARY continuous association
# ----------------------------

rho_val <- unname(primary_cor$estimate)
p_primary <- primary_cor$p.value

pB <- ggplot(
  primary_complete,
  aes(
    x = IL17RB,
    y = TuftModuleScore
  )
) +
  geom_point(size = 2, alpha = 0.85) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.25,
    label = sprintf(
      "Spearman rho = %.2f; P = %.3g",
      rho_val,
      p_primary
    ),
    size = 3.5
  ) +
  labs(
    title = "B  IL17RB and the predefined tuft-cell programme",
    x = "IL17RB expression [log-transformed TPM]",
    y = "IL17RB-independent tuft-module score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 17. Figure C:
#     secondary descriptive median-group comparison
# ----------------------------

p_group <- secondary_wilcox$p.value

pC <- ggplot(
  group_complete,
  aes(
    x = IL17RB_Group,
    y = TuftModuleScore,
    fill = IL17RB_Group
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.7,
    alpha = 0.8
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(group_complete$TuftModuleScore, na.rm = TRUE),
    label = sprintf(
      "Wilcoxon P = %.3g",
      p_group
    ),
    vjust = -0.5,
    size = 3.5
  ) +
  labs(
    title = "C  Tuft-module score by median IL17RB group",
    x = "IL17RB expression group",
    y = "IL17RB-independent tuft-module score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 18. Figure D:
#     prespecified representative tuft marker POU2F3
# ----------------------------

pou2f3_complete <- dat %>%
  filter(
    !is.na(IL17RB),
    !is.na(POU2F3)
  )

pou2f3_cor <- suppressWarnings(
  cor.test(
    pou2f3_complete$IL17RB,
    pou2f3_complete$POU2F3,
    method = "spearman",
    exact = FALSE
  )
)

pou2f3_q <- gene_spearman %>%
  filter(Gene == "POU2F3") %>%
  pull(BH_q)

pou2f3_result <- tibble(
  Analysis = "Continuous IL17RB vs POU2F3",
  Role = "Prespecified representative tuft-lineage marker",
  Method = "Spearman rank correlation",
  N = nrow(pou2f3_complete),
  Spearman_rho = unname(pou2f3_cor$estimate),
  P_value = pou2f3_cor$p.value,
  BH_q_within_9_gene_family = pou2f3_q
)

write_csv(
  pou2f3_result,
  file.path(tab_dir, "03a_prespecified_POU2F3_association.csv")
)

pD <- ggplot(
  pou2f3_complete,
  aes(
    x = IL17RB,
    y = POU2F3
  )
) +
  geom_point(size = 2, alpha = 0.85) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.8
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    hjust = -0.05,
    vjust = 1.25,
    label = sprintf(
      "Spearman rho = %.2f; P = %.3g; BH q = %.3g",
      unname(pou2f3_cor$estimate),
      pou2f3_cor$p.value,
      pou2f3_q
    ),
    size = 3.3
  ) +
  labs(
    title = "D  IL17RB and the representative tuft marker POU2F3",
    x = "IL17RB expression [log-transformed TPM]",
    y = "POU2F3 expression [log-transformed TPM]"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 19. Figure E:
#     complete nine-gene association summary
# ----------------------------

gene_plot_df <- gene_spearman %>%
  mutate(
    FDR_status = ifelse(BH_q < 0.05, "BH q < 0.05", "BH q >= 0.05"),
    Gene = factor(
      Gene,
      levels = gene_spearman %>%
        arrange(Spearman_rho) %>%
        pull(Gene)
    )
  )

pE <- ggplot(
  gene_plot_df,
  aes(
    x = Spearman_rho,
    y = Gene
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = Spearman_rho,
      y = Gene,
      yend = Gene
    ),
    linewidth = 0.8
  ) +
  geom_point(
    aes(
      fill = FDR_status
    ),
    shape = 21,
    size = 3.6
  ) +
  scale_x_continuous(
    limits = c(-1, 1),
    breaks = seq(-1, 1, by = 0.5)
  ) +
  labs(
    title = "E  Gene-level associations within the predefined tuft programme",
    subtitle = "All nine genes shown; multiple-testing correction by Benjamini-Hochberg",
    x = "Spearman correlation with IL17RB (rho)",
    y = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

# ----------------------------
# 20. Figure F:
#     candidate-model heatmap
# ----------------------------

heat_candidates <- candidate_models %>%
  distinct(ModelID, .keep_all = TRUE) %>%
  select(
    CandidateClass,
    ModelID,
    CellLineName,
    IL17RB,
    all_of(tuft_genes_manuscript)
  )

heat_long <- heat_candidates %>%
  select(
    CandidateClass,
    CellLineName,
    IL17RB,
    all_of(tuft_genes_manuscript)
  ) %>%
  pivot_longer(
    cols = c("IL17RB", all_of(tuft_genes_manuscript)),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  group_by(Gene) %>%
  mutate(
    Z = as.numeric(scale(Expression))
  ) %>%
  ungroup()

# Put high candidates first, ordered from highest IL17RB downward,
# then low candidates ordered from lower to higher IL17RB.
cell_order <- bind_rows(
  candidate_models %>%
    filter(CandidateClass == "IL17RB-high candidate") %>%
    arrange(desc(IL17RB)),
  candidate_models %>%
    filter(CandidateClass == "IL17RB-low candidate") %>%
    arrange(IL17RB)
) %>%
  pull(CellLineName) %>%
  unique()

heat_long <- heat_long %>%
  mutate(
    CellLineName = factor(CellLineName, levels = cell_order),
    Gene = factor(
      Gene,
      levels = c("IL17RB", tuft_genes_manuscript)
    )
  )

pF <- ggplot(
  heat_long,
  aes(
    x = CellLineName,
    y = Gene,
    fill = Z
  )
) +
  geom_tile() +
  facet_grid(
    . ~ CandidateClass,
    scales = "free_x",
    space = "free_x"
  ) +
  scale_fill_gradient2(
    low = "navy",
    mid = "white",
    high = "firebrick",
    midpoint = 0,
    name = "Gene-wise
z score"
  ) +
  labs(
    title = "F  Candidate IL17RB-high and IL17RB-low experimental models",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "right",
    strip.text = element_text(face = "bold")
  )

# ----------------------------
# 21. Combined six-panel publication figure
# ----------------------------

combined <- (pA | pB) /
            (pC | pD) /
            (pE | pF) +
  plot_annotation(
    title = "IL17RB expression and the predefined tuft-cell programme in colon adenocarcinoma cell lines",
    subtitle = "DepMap Public 26Q1"
  )

ggsave(
  file.path(fig_dir, "Figure_CellLine_IL17RB_Tuft_26Q1_6panel.png"),
  combined,
  width = 14,
  height = 15,
  dpi = 600
)

ggsave(
  file.path(fig_dir, "Figure_CellLine_IL17RB_Tuft_26Q1_6panel.pdf"),
  combined,
  width = 14,
  height = 15
)

# Save individual panels too.
ggsave(file.path(fig_dir, "Panel_A_IL17RB_rank.png"), pA, width = 7, height = 5, dpi = 600)
ggsave(file.path(fig_dir, "Panel_B_IL17RB_vs_tuft_score.png"), pB, width = 6, height = 5, dpi = 600)
ggsave(file.path(fig_dir, "Panel_C_tuft_score_high_low.png"), pC, width = 5.5, height = 5, dpi = 600)
ggsave(file.path(fig_dir, "Panel_D_IL17RB_vs_POU2F3.png"), pD, width = 6, height = 5, dpi = 600)
ggsave(file.path(fig_dir, "Panel_E_gene_level_spearman_summary.png"), pE, width = 6.5, height = 5, dpi = 600)
ggsave(file.path(fig_dir, "Panel_F_candidate_heatmap.png"), pF, width = 8, height = 5.5, dpi = 600)

# ----------------------------
# 22. Full 66-model heatmap for supplementary use
# ----------------------------

full_heat <- dat %>%
  arrange(desc(IL17RB)) %>%
  select(
    CellLineName,
    IL17RB,
    all_of(tuft_genes_manuscript)
  ) %>%
  pivot_longer(
    cols = c("IL17RB", all_of(tuft_genes_manuscript)),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  group_by(Gene) %>%
  mutate(
    Z = as.numeric(scale(Expression))
  ) %>%
  ungroup()

full_cell_order <- dat %>%
  arrange(desc(IL17RB)) %>%
  pull(CellLineName)

full_heat <- full_heat %>%
  mutate(
    CellLineName = factor(
      CellLineName,
      levels = full_cell_order
    ),
    Gene = factor(
      Gene,
      levels = c("IL17RB", tuft_genes_manuscript)
    )
  )

p_full_heat <- ggplot(
  full_heat,
  aes(
    x = CellLineName,
    y = Gene,
    fill = Z
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    low = "navy",
    mid = "white",
    high = "firebrick",
    midpoint = 0,
    name = "Gene-wise\nz score"
  ) +
  labs(
    title = "IL17RB and predefined tuft-cell gene expression across all strict-colon models",
    subtitle = "Cell lines ordered by decreasing IL17RB expression",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 6
    ),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "Supplementary_Full_CellLine_Heatmap.png"),
  p_full_heat,
  width = 14,
  height = 5.8,
  dpi = 600
)

ggsave(
  file.path(fig_dir, "Supplementary_Full_CellLine_Heatmap.pdf"),
  p_full_heat,
  width = 14,
  height = 5.8
)

# ----------------------------
# 23. Reproducibility manifest
# ----------------------------

manifest_lines <- c(
  "DepMap cell-line analysis manifest",
  "================================",
  paste0("Release: DepMap Public 26Q1"),
  paste0("Analysis date/time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  paste0("Working directory: ", project_dir),
  paste0("Model file: ", basename(model_file)),
  paste0("Expression file: ", basename(expr_file)),
  if (!is.na(readme_file)) paste0("README file: ", basename(readme_file)) else "README file: not found",
  "",
  "Expression source:",
  "  OmicsExpressionTPMLogp1HumanProteinCodingGenes",
  "  Values are DepMap-provided log-transformed TPM; no additional log transformation applied.",
  "",
  "Strict colon filter:",
  paste0("  OncotreePrimaryDisease = ", target_primary_disease),
  paste0("  OncotreeSubtype = ", target_subtype),
  paste0("  ModelType = ", target_model_type),
  paste0("  IsDefaultEntryForModel = Yes"),
  paste0("  Final N = ", nrow(dat)),
  "",
  "Primary exposure:",
  "  Continuous IL17RB expression",
  "",
  "Predefined IL17RB-independent tuft module:",
  paste0("  ", paste(tuft_genes_manuscript, collapse = ", ")),
  "  Each gene standardised across strict-colon cell lines; module score = arithmetic mean of gene-wise z scores.",
  "  DepMap 26Q1 column IRAG2 is mapped to manuscript gene label LRMP.",
  "",
  "Primary inferential test:",
  "  Spearman correlation: continuous IL17RB vs tuft-module score.",
  "",
  "Secondary analyses:",
  "  Median IL17RB high/low module-score comparison by two-sided Wilcoxon rank-sum test.",
  "  Complete nine-gene Spearman family with Benjamini-Hochberg correction.",
  "  Complete nine-gene high/low Wilcoxon family with Benjamini-Hochberg correction.",
  "  POU2F3 shown as the prespecified representative tuft-lineage marker; its q value is taken from the complete nine-gene family.",
  "  The figure reports the complete nine-gene Spearman association summary.",
  "",
  "Analysis notes:",
  "  Median grouping is secondary/descriptive and is not used as the primary definition of IL17RB biology.",
  "  Cell-line associations are exploratory and intended for experimental-model nomination.",
  "",
  "R session information:",
  paste(capture.output(sessionInfo()), collapse = "\n")
)

writeLines(
  manifest_lines,
  con = file.path(out_dir, "RUN_MANIFEST.txt")
)

# ----------------------------
# 24. Console summary
# ----------------------------

cat("\n============================================\n")
cat("DepMap 26Q1 IL17RB / tuft-cell analysis DONE\n")
cat("============================================\n")
cat("Strict colon adenocarcinoma cell lines: ", nrow(dat), "\n", sep = "")
cat("Median IL17RB: ", sprintf("%.4f", median_il17rb), "\n", sep = "")
cat(
  "Primary Spearman rho: ",
  sprintf("%.4f", rho_val),
  "; P = ",
  format.pval(p_primary, digits = 4),
  "\n",
  sep = ""
)
cat(
  "Secondary high/low Wilcoxon P: ",
  format.pval(p_group, digits = 4),
  "\n",
  sep = ""
)
cat("Main six-panel figure: figures/Figure_CellLine_IL17RB_Tuft_26Q1_6panel.png\n")
cat("Outputs: ", out_dir, "\n", sep = "")
cat("============================================\n")
