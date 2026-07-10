################################################################################
# FUNDC1_PD_Project
# Script 02: Quality Control
#
# Purpose:
#   Load the raw GSE7621 objects saved by Script 01, assess data quality
#   (missing values, distribution, sample outliers), determine whether log2
#   transformation is required, normalize if necessary, and save a clean,
#   analysis-ready expression matrix for Script 03 (Probe Annotation).
#
# Inputs (from Script 01, in 01_Data/processed/):
#   - GSE7621_expr_matrix_raw.rds
#   - GSE7621_pheno_data.rds
#   - GSE7621_feature_data.rds
#
# Outputs:
#   - 04_Figures/02_QC_boxplot_before.png / _after.png
#   - 04_Figures/02_QC_density_before.png / _after.png
#   - 04_Figures/02_QC_PCA.png
#   - 01_Data/processed/GSE7621_expr_matrix_clean.rds  (QC-passed, log2, normalized)
#   - 05_Tables/02_QC_summary.csv
#   - 07_Logs/02_Quality_Control_sessionInfo_<timestamp>.txt
#
# Notes:
#   - No probe-to-gene annotation happens here (that's Script 03).
#   - No sample exclusion is performed automatically. PCA/boxplot outliers
#     are flagged in the console/log for the user to review and decide on
#     manually -- automatic removal is a scientific judgment call that
#     should not be silently hardcoded into a pipeline script.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_cran_packages  <- c("ggplot2", "ggrepel")
required_bioc_packages  <- c("limma")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
for (pkg in required_bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
  library(ggrepel)
})

# ------------------------------------------------------------------------- #
# 2. Paths (matching the folder layout confirmed in Script 01's run)
# ------------------------------------------------------------------------- #
project_root <- getwd()
# NOTE: Script 01, as actually run, saved its .rds outputs into 03_Results/
# (confirmed via list.files()), not 01_Data/processed/. This path is set to
# match that real output location rather than the original template.
results_dir  <- file.path(project_root, "03_Results")
figures_dir  <- file.path(project_root, "04_Figures")
tables_dir   <- file.path(project_root, "05_Tables")
log_dir      <- file.path(project_root, "07_Logs")

# All downstream Script 02 outputs (clean matrix, group labels) are also
# written back into 03_Results/ to keep everything from this pipeline stage
# in one place, consistent with where Script 01 already writes.
data_processed_dir <- results_dir

for (d in c(figures_dir, tables_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------------------------------------------------- #
# 3. Load Script 01 outputs
# ------------------------------------------------------------------------- #
expr_path  <- file.path(results_dir, "GSE7621_expr_matrix.rds")
pheno_path <- file.path(results_dir, "GSE7621_pheno_data.rds")

if (!file.exists(expr_path) || !file.exists(pheno_path)) {
  stop(
    "Could not find Script 01 outputs in ", results_dir, ".\n",
    "Expected: GSE7621_expr_matrix.rds and GSE7621_pheno_data.rds.\n",
    "Re-run Script 01 first, or check that the working directory is the ",
    "project root (currently: ", project_root, ")."
  )
}

expr_matrix <- readRDS(expr_path)
pheno_data  <- readRDS(pheno_path)

message("Loaded expression matrix: ", nrow(expr_matrix), " probes x ",
        ncol(expr_matrix), " samples")

# Re-check sample alignment before doing anything else -- this should have
# been guaranteed in Script 01, but QC never trusts upstream silently.
if (!identical(colnames(expr_matrix), rownames(pheno_data))) {
  stop("Sample order mismatch between expr_matrix and pheno_data. Aborting QC.")
}

# ------------------------------------------------------------------------- #
# 4. Identify group labels (PD vs Control)
# ------------------------------------------------------------------------- #
# GSE7621's disease-status label lives in one of the characteristics_ch1
# columns. We search for it programmatically but require user confirmation
# via the printed table, since GEO metadata phrasing varies across series.

char_cols <- grep("characteristics_ch1", colnames(pheno_data), value = TRUE)

group_col <- NULL
for (col in char_cols) {
  vals <- tolower(as.character(pheno_data[[col]]))
  if (any(grepl("parkinson|control|disease state", vals))) {
    group_col <- col
    break
  }
}

if (is.null(group_col)) {
  stop(
    "Could not automatically identify the disease-status column.\n",
    "Inspect pheno_data[, grep('characteristics_ch1', colnames(pheno_data))] ",
    "manually and set 'group_col' by hand before re-running."
  )
}

message("Using phenotype column for group assignment: ", group_col)
print(table(pheno_data[[group_col]]))

# Standardize into a clean factor: "PD" vs "Control"
group <- factor(
  ifelse(grepl("parkinson", tolower(pheno_data[[group_col]])), "PD", "Control"),
  levels = c("Control", "PD")
)
names(group) <- rownames(pheno_data)

message("\nFinal group counts:")
print(table(group))

if (any(is.na(group))) {
  stop("Some samples could not be classified as PD or Control. Review group_col.")
}

# ------------------------------------------------------------------------- #
# 5. Missing value check
# ------------------------------------------------------------------------- #
n_na <- sum(is.na(expr_matrix))
message("\nMissing values in expression matrix: ", n_na)

if (n_na > 0) {
  # Probe-wise removal is the standard, conservative approach for microarray
  # QC: drop probes with ANY missing value rather than imputing, since
  # imputing expression values can introduce artificial signal.
  na_probes <- rowSums(is.na(expr_matrix)) > 0
  message("Removing ", sum(na_probes), " probes with at least one missing value.")
  expr_matrix <- expr_matrix[!na_probes, ]
} else {
  message("No missing values detected -- no probes removed.")
}

# ------------------------------------------------------------------------- #
# 6. Determine whether log2 transformation is required
# ------------------------------------------------------------------------- #
# Heuristic (standard for GEO microarray data, matches GEO2R's own logic):
# if the 99th percentile of expression values is > 100, the data are very
# likely on a linear (non-log) scale and require log2 transformation.

qx <- as.numeric(quantile(expr_matrix, probs = c(0, 0.25, 0.5, 0.75, 0.99, 1.0),
                          na.rm = TRUE))
message("\nExpression value quantiles (0, 25, 50, 75, 99, 100%):")
print(qx)

needs_log2 <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)

if (needs_log2) {
  message("\nData appear to be on a LINEAR scale -> applying log2(x + 1) transform.")
  expr_matrix[expr_matrix < 0] <- NA  # guard against negative values before log
  expr_matrix <- log2(expr_matrix + 1)
} else {
  message("\nData appear to already be log-transformed -> no log2 transform applied.")
}

# ------------------------------------------------------------------------- #
# 7. Boxplot BEFORE normalization (post log2 decision)
# ------------------------------------------------------------------------- #
png(file.path(figures_dir, "02_QC_boxplot_before.png"),
    width = 2400, height = 1400, res = 300)
boxplot(expr_matrix,
        main = "Expression Distribution per Sample (Before Normalization)",
        xlab = "Sample", ylab = "log2 Expression",
        las = 2, cex.axis = 0.5, col = ifelse(group == "PD", "#E76F51", "#457B9D"))
legend("topright", legend = c("Control", "PD"),
       fill = c("#457B9D", "#E76F51"), bty = "n")
dev.off()

# ------------------------------------------------------------------------- #
# 8. Density plot BEFORE normalization
# ------------------------------------------------------------------------- #
png(file.path(figures_dir, "02_QC_density_before.png"),
    width = 2400, height = 1600, res = 300)
plotDensities(expr_matrix, group = group, legend = "topright",
              main = "Density Plot (Before Normalization)")
dev.off()

# ------------------------------------------------------------------------- #
# 9. Normalization
# ------------------------------------------------------------------------- #
# Quantile normalization (via limma::normalizeBetweenArrays) forces all
# samples to have the same expression value distribution, correcting for
# technical (non-biological) variation between arrays -- standard practice
# for cross-sample microarray comparisons prior to differential expression.

message("\nApplying quantile normalization (normalizeBetweenArrays)...")
expr_matrix_norm <- normalizeBetweenArrays(expr_matrix, method = "quantile")

# ------------------------------------------------------------------------- #
# 10. Boxplot & density plot AFTER normalization
# ------------------------------------------------------------------------- #
png(file.path(figures_dir, "02_QC_boxplot_after.png"),
    width = 2400, height = 1400, res = 300)
boxplot(expr_matrix_norm,
        main = "Expression Distribution per Sample (After Normalization)",
        xlab = "Sample", ylab = "log2 Expression",
        las = 2, cex.axis = 0.5, col = ifelse(group == "PD", "#E76F51", "#457B9D"))
legend("topright", legend = c("Control", "PD"),
       fill = c("#457B9D", "#E76F51"), bty = "n")
dev.off()

png(file.path(figures_dir, "02_QC_density_after.png"),
    width = 2400, height = 1600, res = 300)
plotDensities(expr_matrix_norm, group = group, legend = "topright",
              main = "Density Plot (After Normalization)")
dev.off()

# ------------------------------------------------------------------------- #
# 11. PCA (sample-level outlier / structure check)
# ------------------------------------------------------------------------- #
# PCA on the normalized matrix (samples as points, probes as features) shows
# whether PD and Control samples separate along major axes of variation, and
# flags any sample that is an extreme outlier (possible technical failure).

pca <- prcomp(t(expr_matrix_norm), scale. = TRUE)
pca_var <- round(100 * summary(pca)$importance[2, 1:2], 1)

pca_df <- data.frame(
  Sample = colnames(expr_matrix_norm),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Group = group
)

pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
  geom_point(size = 3, alpha = 0.85) +
  ggrepel::geom_text_repel(size = 2.8, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  labs(
    title = "PCA of GSE7621 Samples (After Normalization)",
    x = paste0("PC1 (", pca_var[1], "% variance)"),
    y = paste0("PC2 (", pca_var[2], "% variance)")
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(figures_dir, "02_QC_PCA.png"), pca_plot,
       width = 7, height = 5.5, dpi = 300)

# Flag potential outliers: samples > 3 SD from the mean on PC1 or PC2.
pc1_out <- abs(scale(pca_df$PC1)) > 3
pc2_out <- abs(scale(pca_df$PC2)) > 3
outliers <- pca_df$Sample[pc1_out | pc2_out]

if (length(outliers) > 0) {
  message("\nPotential outlier sample(s) flagged by PCA (>3 SD on PC1/PC2): ",
          paste(outliers, collapse = ", "),
          "\nThese are NOT removed automatically -- review the PCA plot and ",
          "decide manually whether exclusion is scientifically justified.")
} else {
  message("\nNo extreme PCA outliers detected (>3 SD on PC1/PC2).")
}

# ------------------------------------------------------------------------- #
# 12. Save QC summary table
# ------------------------------------------------------------------------- #
qc_summary <- data.frame(
  Metric = c(
    "N_probes_after_NA_removal",
    "N_samples",
    "N_PD",
    "N_Control",
    "Log2_transform_applied",
    "Normalization_method",
    "PCA_PC1_variance_pct",
    "PCA_PC2_variance_pct",
    "N_potential_outliers"
  ),
  Value = c(
    nrow(expr_matrix_norm),
    ncol(expr_matrix_norm),
    sum(group == "PD"),
    sum(group == "Control"),
    needs_log2,
    "quantile",
    pca_var[1],
    pca_var[2],
    length(outliers)
  )
)

write.csv(qc_summary, file.path(tables_dir, "02_QC_summary.csv"), row.names = FALSE)

# ------------------------------------------------------------------------- #
# 13. Save clean, QC-passed expression matrix + group labels for Script 03
# ------------------------------------------------------------------------- #
saveRDS(expr_matrix_norm, file.path(data_processed_dir, "GSE7621_expr_matrix_clean.rds"))
saveRDS(group,            file.path(data_processed_dir, "GSE7621_group_labels.rds"))

message("\nSaved to ", data_processed_dir, ":")
message("  - GSE7621_expr_matrix_clean.rds  (log2, quantile-normalized, NA-free)")
message("  - GSE7621_group_labels.rds       (PD / Control factor, sample-ordered)")

# ------------------------------------------------------------------------- #
# 14. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("02_Quality_Control_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 02 (Quality Control) complete. ===")
message("Review 04_Figures/02_QC_boxplot_after.png, 02_QC_density_after.png, ",
        "and 02_QC_PCA.png before proceeding to Script 03 (Probe Annotation).")