################################################################################
# FUNDC1_PD_Project
# Script 11: Validation (GSE49036)
#
# Purpose:
#   Independently repeat data loading, QC, annotation, and differential
#   expression on GSE49036 (validation cohort, substantia nigra, GPL570
#   microarray -- same platform as the discovery cohort), WITHOUT merging
#   it with the discovery cohort (GSE7621), and directly compare FUNDC1's
#   direction of change and significance between the two independent
#   cohorts.
#
#   NOTE: GSE20292 was originally planned as the validation cohort per the
#   project design, but was found to lack any FUNDC1 probe on its platform
#   (GPL96 / HG-U133A) -- confirmed by searching feature_data both by
#   FUNDC1's Entrez Gene ID (197132) and by gene title text ("FUN14"),
#   neither of which returned a match. GSE49036 (GPL570) was substituted;
#   see the GSE_ID assignment below for full justification.
#
# Design principle (per project instructions): datasets are NEVER merged.
#   This script re-runs the full Scripts 01-05 pipeline on GSE20292
#   independently, then compares the two cohorts' RESULTS side-by-side
#   (e.g. forest plot of logFC + CI), which is the statistically correct
#   way to validate a finding across independent studies -- merging raw
#   expression data from different platforms/batches would introduce batch
#   effects that could produce spurious agreement or disagreement.
#
# Inputs:
#   - Downloads GSE20292 directly from GEO (or uses cached copy in 01_Data/)
#   - 03_Results/GSE7621_FUNDC1_DE_stats.csv equivalent (Script 04 DEG table,
#     for the discovery-cohort comparison figure)
#
# Outputs:
#   - 03_Results/GSE20292_expr_matrix_annotated.rds, _DEG_table.rds, etc.
#     (mirrors the GSE7621 outputs from Scripts 01-04)
#   - 05_Tables/11_FUNDC1_validation_comparison.csv
#   - 04_Figures/11_FUNDC1_validation_forest_plot.png
#   - 04_Figures/11_FUNDC1_validation_boxplot.png
#   - 07_Logs/11_Validation_sessionInfo_<timestamp>.txt
#
# Notes:
#   - GSE20292 uses GPL96 (Affymetrix HG-U133A), a DIFFERENT platform from
#     GSE7621's GPL570 (HG-U133 Plus 2.0). GPL96 is essentially the "A" half
#     of GPL570's probe design, so FUNDC1 should still be represented, but
#     probe IDs will differ and must be re-annotated independently -- this
#     script does NOT assume the same probe ID as Script 03.
#   - Steps mirror Scripts 01-04 but are condensed into one script per your
#     instruction that validation should repeat the same discovery pipeline;
#     each step retains the same QC/annotation logic and decision rules
#     (log2 detection, quantile normalization, highest-mean-expression probe
#     collapse, limma moderated t-test) for direct methodological consistency
#     with the discovery cohort.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_bioc_packages <- c("GEOquery", "Biobase", "limma")
required_cran_packages <- c("ggplot2", "ggrepel", "dplyr")

for (pkg in required_bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}
for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

# ------------------------------------------------------------------------- #
# 2. Paths
# ------------------------------------------------------------------------- #
project_root <- getwd()
data_dir     <- file.path(project_root, "01_Data")
results_dir  <- file.path(project_root, "03_Results")
figures_dir  <- file.path(project_root, "04_Figures")
tables_dir   <- file.path(project_root, "05_Tables")
log_dir      <- file.path(project_root, "07_Logs")

for (d in c(data_dir, results_dir, figures_dir, tables_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

GSE_ID <- "GSE49036"
# NOTE: The original validation cohort planned for this project, GSE20292,
# was confirmed to NOT include a FUNDC1 probe on its platform (GPL96 /
# HG-U133A) -- verified by searching feature_data by Entrez Gene ID (197132)
# and by gene title text ("FUN14"), both of which returned zero matches.
# GSE49036 was substituted instead: it uses GPL570 (the SAME platform as the
# discovery cohort, GSE7621), is substantia nigra tissue (same brain region),
# and is a well-established, independently published validation cohort
# frequently paired with GSE7621 in the PD transcriptomics literature (e.g.
# Zhou et al. 2023, Parkinson's Disease journal; Frontiers in Aging
# Neuroscience 2025). This substitution should be explicitly stated and
# justified in the manuscript's Methods/Limitations section.

# ------------------------------------------------------------------------- #
# 3. Load GSE20292 (mirrors Script 01)
# ------------------------------------------------------------------------- #
message("=== Step 1/5: Loading ", GSE_ID, " ===")

gse_list <- tryCatch(
  getGEO(GSE_ID, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = data_dir),
  error = function(e) stop("Failed to download/parse ", GSE_ID, ": ", conditionMessage(e))
)

if (length(gse_list) == 0) stop("getGEO() returned an empty list for ", GSE_ID, ".")
if (length(gse_list) > 1) {
  message("Note: ", GSE_ID, " returned ", length(gse_list),
          " ExpressionSets. Using the first one.")
}
eset <- gse_list[[1]]

expr_matrix  <- exprs(eset)
pheno_data   <- pData(eset)
feature_data <- fData(eset)

message("Loaded: ", nrow(expr_matrix), " probes x ", ncol(expr_matrix), " samples")

if (!identical(colnames(expr_matrix), rownames(pheno_data))) {
  stop("Sample ID mismatch between expression matrix and phenotype data. Aborting.")
}

saveRDS(expr_matrix, file.path(results_dir, paste0(GSE_ID, "_expr_matrix.rds")))
saveRDS(pheno_data, file.path(results_dir, paste0(GSE_ID, "_pheno_data.rds")))
saveRDS(feature_data, file.path(results_dir, paste0(GSE_ID, "_feature_data.rds")))

# ------------------------------------------------------------------------- #
# 4. Quality control (mirrors Script 02)
# ------------------------------------------------------------------------- #
message("\n=== Step 2/5: Quality Control ===")

# Identify group labels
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
    "Could not automatically identify the disease-status column in ", GSE_ID, ".\n",
    "Inspect pheno_data[, grep('characteristics_ch1', colnames(pheno_data))] ",
    "manually and set 'group_col' by hand before re-running."
  )
}
message("Using phenotype column for group assignment: ", group_col)
print(table(pheno_data[[group_col]]))

group <- factor(
  ifelse(grepl("parkinson", tolower(pheno_data[[group_col]])), "PD", "Control"),
  levels = c("Control", "PD")
)
names(group) <- rownames(pheno_data)
message("\nFinal group counts:")
print(table(group))

if (any(is.na(group))) stop("Some samples could not be classified as PD or Control.")

# Missing values
n_na <- sum(is.na(expr_matrix))
message("Missing values: ", n_na)
if (n_na > 0) {
  na_probes <- rowSums(is.na(expr_matrix)) > 0
  message("Removing ", sum(na_probes), " probes with missing values.")
  expr_matrix <- expr_matrix[!na_probes, ]
}

# Log2 transform decision
qx <- as.numeric(quantile(expr_matrix, probs = c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE))
message("Expression quantiles (0/25/50/75/99/100%): ", paste(round(qx, 2), collapse = ", "))
needs_log2 <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
if (needs_log2) {
  message("Data appear linear-scale -> applying log2(x + 1).")
  expr_matrix[expr_matrix < 0] <- NA
  expr_matrix <- log2(expr_matrix + 1)
} else {
  message("Data appear already log-transformed -> no log2 transform applied.")
}

# Quantile normalization
message("Applying quantile normalization...")
expr_matrix_norm <- normalizeBetweenArrays(expr_matrix, method = "quantile")

# QC plots
png(file.path(figures_dir, paste0("11_", GSE_ID, "_QC_boxplot.png")), width = 2400, height = 1400, res = 300)
boxplot(expr_matrix_norm, main = paste0(GSE_ID, ": Expression Distribution (Normalized)"),
        xlab = "Sample", ylab = "log2 Expression", las = 2, cex.axis = 0.5,
        col = ifelse(group == "PD", "#E76F51", "#457B9D"))
legend("topright", legend = c("Control", "PD"), fill = c("#457B9D", "#E76F51"), bty = "n")

dev.off()

pca <- prcomp(t(expr_matrix_norm), scale. = TRUE)
pca_var <- round(100 * summary(pca)$importance[2, 1:2], 1)
pca_df <- data.frame(Sample = colnames(expr_matrix_norm), PC1 = pca$x[, 1],
                     PC2 = pca$x[, 2], Group = group)
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3, alpha = 0.85) +
  scale_color_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  labs(title = paste0("PCA: ", GSE_ID, " (Validation Cohort)"),
       x = paste0("PC1 (", pca_var[1], "%)"), y = paste0("PC2 (", pca_var[2], "%)")) +
  theme_bw(base_size = 12) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(figures_dir, paste0("11_", GSE_ID, "_QC_PCA.png")), pca_plot, width = 7, height = 5.5, dpi = 300)

saveRDS(expr_matrix_norm, file.path(results_dir, paste0(GSE_ID, "_expr_matrix_clean.rds")))
saveRDS(group, file.path(results_dir, paste0(GSE_ID, "_group_labels.rds")))

# ------------------------------------------------------------------------- #
# 5. Probe annotation (mirrors Script 03)
# ------------------------------------------------------------------------- #
message("\n=== Step 3/5: Probe Annotation ===")

symbol_col_candidates <- c("Gene symbol", "Gene Symbol", "GENE_SYMBOL", "Symbol")
symbol_col <- intersect(symbol_col_candidates, colnames(feature_data))[1]
if (is.na(symbol_col) || length(symbol_col) == 0) {
  fuzzy_match <- grep("symbol", colnames(feature_data), ignore.case = TRUE, value = TRUE)
  if (length(fuzzy_match) == 0) {
    stop("Could not locate a gene symbol column in ", GSE_ID, " feature_data.\n",
         "Available columns: ", paste(colnames(feature_data), collapse = ", "))
  }
  symbol_col <- fuzzy_match[1]
}
message("Using feature_data column: '", symbol_col, "'")

probe_to_symbol <- data.frame(
  ProbeID = rownames(feature_data),
  Symbol = as.character(feature_data[[symbol_col]]),
  stringsAsFactors = FALSE
)
probe_to_symbol$Symbol <- trimws(probe_to_symbol$Symbol)
probe_to_symbol$Symbol[probe_to_symbol$Symbol == ""] <- NA
probe_to_symbol$Symbol <- sapply(strsplit(probe_to_symbol$Symbol, "///"),
                                 function(x) trimws(x[1]))

probe_to_symbol <- probe_to_symbol[match(rownames(expr_matrix_norm), probe_to_symbol$ProbeID), ]
if (!identical(probe_to_symbol$ProbeID, rownames(expr_matrix_norm))) {
  stop("Failed to align probe_to_symbol with expr_matrix_norm rownames.")
}

keep <- !is.na(probe_to_symbol$Symbol)
message("Probes with no gene symbol (removed): ", sum(!keep), " / ", length(keep))
expr_matrix_annot <- expr_matrix_norm[keep, , drop = FALSE]
probe_to_symbol_kept <- probe_to_symbol[keep, ]

probe_mean_expr <- rowMeans(expr_matrix_annot)
collapse_df <- data.frame(ProbeID = probe_to_symbol_kept$ProbeID,
                          Symbol = probe_to_symbol_kept$Symbol,
                          MeanExpr = probe_mean_expr, stringsAsFactors = FALSE)
best_probe_per_gene <- collapse_df %>%
  group_by(Symbol) %>%
  slice_max(order_by = MeanExpr, n = 1, with_ties = FALSE) %>%
  ungroup()

message("Unique gene symbols after collapse: ", nrow(best_probe_per_gene))

expr_matrix_gene <- expr_matrix_annot[best_probe_per_gene$ProbeID, , drop = FALSE]
rownames(expr_matrix_gene) <- best_probe_per_gene$Symbol

if (!identical(colnames(expr_matrix_gene), names(group))) {
  stop("Sample order mismatch between expr_matrix_gene and group labels.")
}

if (!"FUNDC1" %in% rownames(expr_matrix_gene)) {
  stop(
    "FUNDC1 not found in ", GSE_ID, " after annotation.\n",
    "Before concluding FUNDC1 is genuinely absent from this platform, verify ",
    "by searching feature_data for FUNDC1's Entrez Gene ID (197132) and for ",
    "the gene title text 'FUN14', not just the Symbol column -- older/aliased ",
    "annotations can cause a false negative here. If confirmed absent, this ",
    "is a real limitation to report, not a code error."
  )
}

fundc1_probes_v <- collapse_df %>% filter(Symbol == "FUNDC1")
message("FUNDC1 probe(s) on ", GSE_ID, ":")
print(fundc1_probes_v)

saveRDS(expr_matrix_gene, file.path(results_dir, paste0(GSE_ID, "_expr_matrix_annotated.rds")))

# ------------------------------------------------------------------------- #
# 6. Differential expression (mirrors Script 04)
# ------------------------------------------------------------------------- #
message("\n=== Step 4/5: Differential Expression ===")

design_v <- model.matrix(~ 0 + group)
colnames(design_v) <- levels(group)
contrast_v <- makeContrasts(PD_vs_Control = PD - Control, levels = design_v)

fit_v  <- lmFit(expr_matrix_gene, design_v)
fit2_v <- contrasts.fit(fit_v, contrast_v)
fit2_v <- eBayes(fit2_v)

deg_table_v <- topTable(fit2_v, coef = "PD_vs_Control", number = Inf, sort.by = "P")
deg_table_v$Gene <- rownames(deg_table_v)
deg_table_v <- deg_table_v[, c("Gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]

n_sig_v <- sum(deg_table_v$adj.P.Val < 0.05)
message("Total genes tested: ", nrow(deg_table_v), "; significant DEGs (adj.p<0.05): ", n_sig_v)

fundc1_stats_v <- deg_table_v[deg_table_v$Gene == "FUNDC1", ]
message("\n=== FUNDC1 differential expression in VALIDATION cohort (", GSE_ID, ") ===")
print(fundc1_stats_v)

saveRDS(deg_table_v, file.path(results_dir, paste0(GSE_ID, "_DEG_table.rds")))
write.csv(deg_table_v, file.path(tables_dir, paste0("11_", GSE_ID, "_DEG_table_full.csv")), row.names = FALSE)

# ------------------------------------------------------------------------- #
# 7. Compare discovery (GSE7621) vs validation (GSE20292) FUNDC1 results
# ------------------------------------------------------------------------- #
message("\n=== Step 5/5: Discovery vs Validation Comparison ===")

discovery_deg_path <- file.path(results_dir, "GSE7621_DEG_table.rds")
if (!file.exists(discovery_deg_path)) {
  stop("Cannot find discovery cohort DEG table (GSE7621_DEG_table.rds from ",
       "Script 04). Ensure Script 04 was completed successfully first.")
}
deg_table_discovery <- readRDS(discovery_deg_path)
fundc1_stats_discovery <- deg_table_discovery[deg_table_discovery$Gene == "FUNDC1", ]

# Compute 95% CI for logFC in both cohorts (logFC +/- 1.96 * SE; SE derived
# from limma's t-statistic and logFC: SE = logFC / t).
fundc1_stats_discovery$SE <- fundc1_stats_discovery$logFC / fundc1_stats_discovery$t
fundc1_stats_v$SE <- fundc1_stats_v$logFC / fundc1_stats_v$t

comparison_df <- data.frame(
  Cohort = c("Discovery (GSE7621)", paste0("Validation (", GSE_ID, ")")),
  N_Control = c(sum(readRDS(file.path(results_dir, "GSE7621_group_labels.rds")) == "Control"),
                sum(group == "Control")),
  N_PD = c(sum(readRDS(file.path(results_dir, "GSE7621_group_labels.rds")) == "PD"),
           sum(group == "PD")),
  logFC = c(fundc1_stats_discovery$logFC, fundc1_stats_v$logFC),
  CI_lower = c(fundc1_stats_discovery$logFC - 1.96 * abs(fundc1_stats_discovery$SE),
               fundc1_stats_v$logFC - 1.96 * abs(fundc1_stats_v$SE)),
  CI_upper = c(fundc1_stats_discovery$logFC + 1.96 * abs(fundc1_stats_discovery$SE),
               fundc1_stats_v$logFC + 1.96 * abs(fundc1_stats_v$SE)),
  P_value = c(fundc1_stats_discovery$P.Value, fundc1_stats_v$P.Value),
  Adj_P_value = c(fundc1_stats_discovery$adj.P.Val, fundc1_stats_v$adj.P.Val)
)

same_direction <- sign(comparison_df$logFC[1]) == sign(comparison_df$logFC[2])
message("\nFUNDC1 direction of change:")
message("  Discovery (GSE7621):   logFC = ", round(comparison_df$logFC[1], 3),
        " (", ifelse(comparison_df$logFC[1] > 0, "UP", "DOWN"), " in PD), ",
        "adj.p = ", signif(comparison_df$Adj_P_value[1], 3))
message("  Validation (", GSE_ID, "): logFC = ", round(comparison_df$logFC[2], 3),
        " (", ifelse(comparison_df$logFC[2] > 0, "UP", "DOWN"), " in PD), ",
        "adj.p = ", signif(comparison_df$Adj_P_value[2], 3))
message("  Same direction of change across both cohorts: ", same_direction)

write.csv(comparison_df, file.path(tables_dir, "11_FUNDC1_validation_comparison.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 8. Forest plot: FUNDC1 logFC + 95% CI, discovery vs validation
# ------------------------------------------------------------------------- #
comparison_df$Cohort <- factor(comparison_df$Cohort, levels = rev(comparison_df$Cohort))

forest_plot <- ggplot(comparison_df, aes(x = logFC, y = Cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.15, linewidth = 0.6) +
  geom_point(aes(color = Cohort), size = 4) +
  scale_color_manual(values = setNames(c("#457B9D", "#E76F51"),
                                       c("Discovery (GSE7621)",
                                         paste0("Validation (", GSE_ID, ")")))) +
  labs(
    title = "FUNDC1 Differential Expression: Discovery vs Validation Cohort",
    subtitle = paste0("Same direction of change: ", same_direction),
    x = expression(log[2]~"Fold Change (PD vs Control) \u00b1 95% CI"),
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(figures_dir, "11_FUNDC1_validation_forest_plot.png"), forest_plot,
       width = 7.5, height = 4, dpi = 300)

# ------------------------------------------------------------------------- #
# 9. FUNDC1 boxplot for the validation cohort (mirrors Script 05)
# ------------------------------------------------------------------------- #
fundc1_expr_v <- expr_matrix_gene["FUNDC1", ]
fundc1_df_v <- data.frame(Sample = names(fundc1_expr_v),
                          Expression = as.numeric(fundc1_expr_v),
                          Group = group[names(fundc1_expr_v)])

fundc1_plot_v <- ggplot(fundc1_df_v, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(color = Group), width = 0.12, size = 2, alpha = 0.85) +
  scale_fill_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  scale_color_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  labs(title = paste0("FUNDC1 Expression: Validation Cohort (", GSE_ID, ")"),
       subtitle = paste0("logFC = ", round(fundc1_stats_v$logFC, 3),
                         ", adj.P.Val = ", signif(fundc1_stats_v$adj.P.Val, 3)),
       x = NULL, y = expression(log[2]~"FUNDC1 expression")) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(figures_dir, "11_FUNDC1_validation_boxplot.png"), fundc1_plot_v,
       width = 5.5, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 10. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("11_Validation_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 11 (Validation, ", GSE_ID, ") complete. ===")
message("This result (whether FUNDC1 replicates in the same direction, and ",
        "whether it reaches significance in an independent cohort) is the ",
        "central validation finding of the entire project.")

