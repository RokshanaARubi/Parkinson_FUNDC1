################################################################################
# FUNDC1_PD_Project
# Script 04: Differential Expression
#
# Purpose:
#   Run limma-based differential expression (PD vs Control) on the annotated
#   GSE7621 gene-level expression matrix, generate a full DEG table (logFC,
#   p-value, adjusted p-value), a volcano plot, and a heatmap of top DEGs.
#   Specifically report FUNDC1's differential expression statistics.
#
# Inputs (from Script 03, in 03_Results/):
#   - GSE7621_expr_matrix_annotated.rds  (21,709 genes x 25 samples)
#   - GSE7621_group_labels.rds           (PD / Control factor, sample-ordered)
#
# Outputs:
#   - 05_Tables/04_DEG_table_full.csv       (all genes, logFC/p/adj.p)
#   - 05_Tables/04_DEG_table_significant.csv (adj.p < 0.05 subset)
#   - 05_Tables/04_FUNDC1_DE_stats.csv
#   - 04_Figures/04_Volcano_plot.png
#   - 04_Figures/04_Heatmap_topDEGs.png
#   - 03_Results/GSE7621_limma_fit.rds       (fitted limma object, for reuse)
#   - 07_Logs/04_Differential_Expression_sessionInfo_<timestamp>.txt
#
# Notes:
#   - limma (moderated t-statistics via empirical Bayes shrinkage) is used
#     rather than a simple t-test because it borrows information across all
#     genes to stabilize variance estimates -- standard and expected for
#     microarray DE analysis, especially with a modest sample size (n=25).
#   - Significance threshold: adjusted p-value (Benjamini-Hochberg FDR) < 0.05
#     is used as the primary DEG cutoff, per standard transcriptomics
#     convention; |logFC| is reported but not used as a hard filter, since
#     imposing an arbitrary fold-change cutoff on top of FDR control is a
#     common source of irreproducibility across studies.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_bioc_packages <- c("limma")
required_cran_packages <- c("ggplot2", "ggrepel", "pheatmap")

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
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

# ------------------------------------------------------------------------- #
# 2. Paths
# ------------------------------------------------------------------------- #
project_root <- getwd()
results_dir  <- file.path(project_root, "03_Results")
figures_dir  <- file.path(project_root, "04_Figures")
tables_dir   <- file.path(project_root, "05_Tables")
log_dir      <- file.path(project_root, "07_Logs")

for (d in c(figures_dir, tables_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------------------------------------------------- #
# 3. Load Script 03 outputs
# ------------------------------------------------------------------------- #
expr_path  <- file.path(results_dir, "GSE7621_expr_matrix_annotated.rds")
group_path <- file.path(results_dir, "GSE7621_group_labels.rds")

missing_files <- Filter(Negate(file.exists), c(expr_path, group_path))
if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n  ", paste(missing_files, collapse = "\n  "),
    "\nEnsure Script 03 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

expr_matrix <- readRDS(expr_path)
group       <- readRDS(group_path)

message("Loaded annotated expression matrix: ", nrow(expr_matrix), " genes x ",
        ncol(expr_matrix), " samples")
print(table(group))

if (!identical(colnames(expr_matrix), names(group))) {
  stop("Sample order mismatch between expr_matrix and group labels. Aborting.")
}

# ------------------------------------------------------------------------- #
# 4. Build design matrix and fit limma model
# ------------------------------------------------------------------------- #
# Design: intercept-free, two-level factor design (Control, PD), so that
# contrast coefficients map directly and unambiguously onto "PD - Control".

design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)  # "Control", "PD"

message("\nDesign matrix (first 6 rows):")
print(head(design))

# Contrast: PD vs Control. Positive logFC => higher in PD; negative => higher
# in Control. This direction is used consistently throughout the project
# (including the validation cohort in Script 11), so results are comparable.
contrast_matrix <- makeContrasts(PD_vs_Control = PD - Control, levels = design)

fit  <- lmFit(expr_matrix, design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# ------------------------------------------------------------------------- #
# 5. Extract full DEG table
# ------------------------------------------------------------------------- #
deg_table <- topTable(fit2, coef = "PD_vs_Control", number = Inf, sort.by = "P")
deg_table$Gene <- rownames(deg_table)
deg_table <- deg_table[, c("Gene", "logFC", "AveExpr", "t", "P.Value",
                           "adj.P.Val", "B")]

n_sig <- sum(deg_table$adj.P.Val < 0.05)
message("\nTotal genes tested: ", nrow(deg_table))
message("Significant DEGs (adj.P.Val < 0.05): ", n_sig)

write.csv(deg_table, file.path(tables_dir, "04_DEG_table_full.csv"), row.names = FALSE)
write.csv(deg_table[deg_table$adj.P.Val < 0.05, ],
          file.path(tables_dir, "04_DEG_table_significant.csv"), row.names = FALSE)

# ------------------------------------------------------------------------- #
# 6. FUNDC1-specific differential expression result
# ------------------------------------------------------------------------- #
if (!"FUNDC1" %in% deg_table$Gene) {
  stop("FUNDC1 not found in DEG table -- this should not happen after Script 03. ",
       "Check that expr_matrix rownames were preserved correctly.")
}

fundc1_stats <- deg_table[deg_table$Gene == "FUNDC1", ]
message("\n=== FUNDC1 differential expression (PD vs Control) ===")
print(fundc1_stats)

write.csv(fundc1_stats, file.path(tables_dir, "04_FUNDC1_DE_stats.csv"), row.names = FALSE)

fundc1_direction <- ifelse(fundc1_stats$logFC > 0, "UP in PD", "DOWN in PD")
fundc1_sig_flag  <- ifelse(fundc1_stats$adj.P.Val < 0.05, "SIGNIFICANT", "not significant")
message("\nFUNDC1 summary: logFC = ", round(fundc1_stats$logFC, 3),
        " (", fundc1_direction, "), adj.P.Val = ",
        signif(fundc1_stats$adj.P.Val, 3), " (", fundc1_sig_flag, ")")

# ------------------------------------------------------------------------- #
# 7. Volcano plot (all genes, FUNDC1 highlighted)
# ------------------------------------------------------------------------- #
deg_table$Significance <- "Not significant"
deg_table$Significance[deg_table$adj.P.Val < 0.05 & deg_table$logFC > 0]  <- "Up in PD"
deg_table$Significance[deg_table$adj.P.Val < 0.05 & deg_table$logFC < 0]  <- "Down in PD"
deg_table$Significance <- factor(deg_table$Significance,
                                 levels = c("Up in PD", "Down in PD", "Not significant"))

volcano_plot <- ggplot(deg_table, aes(x = logFC, y = -log10(P.Value))) +
  geom_point(aes(color = Significance), size = 1.3, alpha = 0.6) +
  scale_color_manual(values = c("Up in PD" = "#E76F51",
                                "Down in PD" = "#457B9D",
                                "Not significant" = "grey75")) +
  geom_hline(yintercept = -log10(max(deg_table$P.Value[deg_table$adj.P.Val < 0.05],
                                     na.rm = TRUE)),
             linetype = "dashed", color = "grey40", linewidth = 0.3) +
  # Highlight FUNDC1 specifically, regardless of its significance status.
  geom_point(data = fundc1_stats, aes(x = logFC, y = -log10(P.Value)),
             color = "black", size = 3, shape = 21, fill = "yellow", stroke = 1) +
  ggrepel::geom_text_repel(
    data = fundc1_stats, aes(x = logFC, y = -log10(P.Value), label = "FUNDC1"),
    fontface = "bold", size = 4, nudge_y = 0.5, segment.color = "black"
  ) +
  labs(
    title = "Differential Expression: Parkinson's Disease vs Control (GSE7621)",
    subtitle = paste0(n_sig, " significant DEGs (adj. P < 0.05) out of ",
                      nrow(deg_table), " genes tested"),
    x = expression(log[2]~"Fold Change (PD vs Control)"),
    y = expression(-log[10]~"(P-value)")
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.title = element_blank())

ggsave(file.path(figures_dir, "04_Volcano_plot.png"), volcano_plot,
       width = 8, height = 6.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 8. Heatmap of top DEGs
# ------------------------------------------------------------------------- #
# Top 50 DEGs by adjusted p-value (or all significant genes if fewer than 50)
# are shown, z-score scaled per gene (row) so the heatmap reflects relative
# expression pattern across samples rather than absolute log2 intensity.

n_heatmap_genes <- min(50, n_sig)

if (n_heatmap_genes < 2) {
  message("\nFewer than 2 significant DEGs -- skipping heatmap (not enough genes to cluster).")
} else {
  top_genes <- deg_table$Gene[order(deg_table$adj.P.Val)][1:n_heatmap_genes]
  heatmap_matrix <- expr_matrix[top_genes, , drop = FALSE]
  
  # Order samples by group for visual clarity (Control block, then PD block).
  sample_order <- names(sort(group))
  heatmap_matrix <- heatmap_matrix[, sample_order]
  
  annotation_col <- data.frame(Group = group[sample_order])
  rownames(annotation_col) <- sample_order
  
  ann_colors <- list(Group = c(Control = "#457B9D", PD = "#E76F51"))
  
  png(file.path(figures_dir, "04_Heatmap_topDEGs.png"),
      width = 2600, height = 3000, res = 300)
  pheatmap(
    heatmap_matrix,
    scale = "row",
    cluster_cols = FALSE,      # samples ordered by group, not clustered
    cluster_rows = TRUE,       # genes clustered by expression similarity
    show_colnames = FALSE,
    annotation_col = annotation_col,
    annotation_colors = ann_colors,
    color = colorRampPalette(c("#457B9D", "white", "#E76F51"))(100),
    main = paste0("Top ", n_heatmap_genes, " DEGs: PD vs Control (GSE7621)"),
    fontsize_row = 6
  )
  dev.off()
}

# ------------------------------------------------------------------------- #
# 9. Save fitted limma object (for reuse, e.g. in reporting/methods checks)
# ------------------------------------------------------------------------- #
saveRDS(fit2, file.path(results_dir, "GSE7621_limma_fit.rds"))
saveRDS(deg_table, file.path(results_dir, "GSE7621_DEG_table.rds"))

message("\nSaved to ", results_dir, ":")
message("  - GSE7621_limma_fit.rds")
message("  - GSE7621_DEG_table.rds")
message("Saved to ", tables_dir, ":")
message("  - 04_DEG_table_full.csv, 04_DEG_table_significant.csv, 04_FUNDC1_DE_stats.csv")
message("Saved to ", figures_dir, ":")
message("  - 04_Volcano_plot.png",
        if (n_heatmap_genes >= 2) ", 04_Heatmap_topDEGs.png" else " (heatmap skipped)")

# ------------------------------------------------------------------------- #
# 10. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("04_Differential_Expression_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 04 (Differential Expression) complete. ===")
message("Review the FUNDC1 result above -- this is the primary finding this ",
        "project is built around -- before proceeding to Script 05 ",
        "(FUNDC1 Expression Analysis).")