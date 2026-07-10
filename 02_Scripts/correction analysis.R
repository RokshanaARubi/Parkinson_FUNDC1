################################################################################
# FUNDC1_PD_Project
# Script 07: Correlation Analysis
#
# Purpose:
#   Identify genes whose expression correlates with FUNDC1 across all 25
#   GSE7621 samples (both groups combined), to generate the FUNDC1
#   co-expression gene set used as input for GO/KEGG enrichment (Script 08)
#   and GSEA (Script 09).
#
# Inputs (from Script 03/05, in 03_Results/):
#   - GSE7621_expr_matrix_annotated.rds  (21,709 genes x 25 samples)
#
# Outputs:
#   - 05_Tables/07_FUNDC1_correlation_full.csv     (all genes, r, p, adj.p)
#   - 05_Tables/07_FUNDC1_correlation_significant.csv (adj.p < 0.05 & |r| >= 0.5)
#   - 04_Figures/07_FUNDC1_top_correlated_scatter.png
#   - 04_Figures/07_FUNDC1_correlation_volcano.png
#   - 03_Results/GSE7621_FUNDC1_correlation.rds
#   - 07_Logs/07_Correlation_Analysis_sessionInfo_<timestamp>.txt
#
# Notes:
#   - Correlation is computed across ALL samples (Control + PD combined),
#     not within each group separately. This is intentional: the goal here
#     is to characterize FUNDC1's co-expression network / functional
#     context in the substantia nigra transcriptome broadly, which is what
#     feeds into a biologically meaningful GO/KEGG/GSEA gene set. Computing
#     correlation with group as a confound is a known source of spurious
#     correlation, so this is flagged explicitly for the user's awareness
#     rather than silently applied.
#   - Spearman correlation is used as the PRIMARY statistic (rank-based,
#     robust to outliers and non-linear-but-monotonic relationships, which
#     are common in expression data) with Pearson reported alongside for
#     comparison, since many published gene co-expression studies default
#     to Pearson and reviewers may expect it.
#   - Multiple testing correction (Benjamini-Hochberg) is applied because
#     ~21,700 genes are being correlated against FUNDC1 simultaneously.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_cran_packages <- c("ggplot2", "ggrepel")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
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
# 3. Load Script 03 output
# ------------------------------------------------------------------------- #
expr_path <- file.path(results_dir, "GSE7621_expr_matrix_annotated.rds")

if (!file.exists(expr_path)) {
  stop(
    "Missing required input file: ", expr_path, "\n",
    "Ensure Script 03 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

expr_matrix <- readRDS(expr_path)

if (!"FUNDC1" %in% rownames(expr_matrix)) {
  stop("FUNDC1 not found in expr_matrix. Check Script 03 output.")
}

message("Loaded expression matrix: ", nrow(expr_matrix), " genes x ",
        ncol(expr_matrix), " samples")

fundc1_vec <- as.numeric(expr_matrix["FUNDC1", ])

# ------------------------------------------------------------------------- #
# 4. Compute correlation of every gene with FUNDC1
# ------------------------------------------------------------------------- #
# We exclude FUNDC1 itself from the target gene list (trivial r = 1).
other_genes <- setdiff(rownames(expr_matrix), "FUNDC1")
expr_others <- expr_matrix[other_genes, , drop = FALSE]

message("\nComputing Spearman + Pearson correlation of ", length(other_genes),
        " genes against FUNDC1 across all ", ncol(expr_matrix), " samples...")

# Vectorized approach: use cor() with the full matrix transposed, which is
# far faster than looping gene-by-gene for ~21,700 genes.
spearman_r <- apply(expr_others, 1, function(g) {
  cor(g, fundc1_vec, method = "spearman")
})

pearson_r <- apply(expr_others, 1, function(g) {
  cor(g, fundc1_vec, method = "pearson")
})

# p-values require per-gene cor.test() (cor() alone doesn't return p-values).
# This loop is the slow part for ~21,700 genes but is unavoidable in base R
# without a specialized package; runtime is typically a few minutes.
n_samples <- ncol(expr_matrix)
spearman_p <- sapply(seq_along(other_genes), function(i) {
  suppressWarnings(
    cor.test(expr_others[i, ], fundc1_vec, method = "spearman")$p.value
  )
})

corr_df <- data.frame(
  Gene = other_genes,
  Spearman_r = spearman_r,
  Spearman_p = spearman_p,
  Pearson_r = pearson_r,
  stringsAsFactors = FALSE
)

corr_df$Spearman_adj_p <- p.adjust(corr_df$Spearman_p, method = "BH")
corr_df <- corr_df[order(corr_df$Spearman_p), ]

message("Correlation computation complete.")

# ------------------------------------------------------------------------- #
# 5. Save full correlation table
# ------------------------------------------------------------------------- #
write.csv(corr_df, file.path(tables_dir, "07_FUNDC1_correlation_full.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 6. Define significant co-expressed gene set
# ------------------------------------------------------------------------- #
# Threshold: adj.p < 0.05 AND |Spearman r| >= 0.5 (moderate-to-strong
# correlation). The |r| >= 0.5 cutoff is a commonly used, explicit
# convention in co-expression studies to keep the downstream GO/KEGG/GSEA
# gene set biologically meaningful rather than including thousands of
# genes with statistically significant but practically trivial correlation
# (which is common with n=25 -- even |r| ~ 0.2 can reach p < 0.05 here).

sig_corr_df <- corr_df[corr_df$Spearman_adj_p < 0.05 & abs(corr_df$Spearman_r) >= 0.5, ]

n_positive <- sum(sig_corr_df$Spearman_r > 0)
n_negative <- sum(sig_corr_df$Spearman_r < 0)

message("\n=== FUNDC1 co-expression summary ===")
message("Significant correlated genes (adj.p < 0.05 & |r| >= 0.5): ", nrow(sig_corr_df))
message("  Positively correlated: ", n_positive)
message("  Negatively correlated: ", n_negative)

if (nrow(sig_corr_df) == 0) {
  warning(
    "No genes met the |r| >= 0.5 & adj.p < 0.05 threshold. Consider relaxing ",
    "the |r| cutoff (e.g. to 0.4) for Script 08/09, and note this explicitly ",
    "as a limitation given the modest discovery cohort sample size (n=25)."
  )
}

write.csv(sig_corr_df, file.path(tables_dir, "07_FUNDC1_correlation_significant.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 7. Top correlated genes: scatter plots (top 4 positive + top 4 negative)
# ------------------------------------------------------------------------- #
top_pos <- head(corr_df[order(-corr_df$Spearman_r), ], 4)
top_neg <- head(corr_df[order(corr_df$Spearman_r), ], 4)
top_genes_for_scatter <- rbind(top_pos, top_neg)

scatter_data <- do.call(rbind, lapply(seq_len(nrow(top_genes_for_scatter)), function(i) {
  g <- top_genes_for_scatter$Gene[i]
  data.frame(
    Gene = g,
    FUNDC1_expr = fundc1_vec,
    Gene_expr = as.numeric(expr_matrix[g, ]),
    r = round(top_genes_for_scatter$Spearman_r[i], 3)
  )
}))

scatter_data$Facet_label <- paste0(scatter_data$Gene, " (r = ", scatter_data$r, ")")
scatter_data$Facet_label <- factor(scatter_data$Facet_label,
                                   levels = unique(scatter_data$Facet_label))

scatter_plot <- ggplot(scatter_data, aes(x = FUNDC1_expr, y = Gene_expr)) +
  geom_point(color = "#457B9D", alpha = 0.7, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "#E76F51", linewidth = 0.6) +
  facet_wrap(~ Facet_label, scales = "free_y", ncol = 4) +
  labs(
    title = "Top FUNDC1-Correlated Genes (GSE7621)",
    subtitle = "Top 4 positively and top 4 negatively correlated genes (Spearman)",
    x = expression(log[2]~"FUNDC1 expression"),
    y = expression(log[2]~"Gene expression")
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))

ggsave(file.path(figures_dir, "07_FUNDC1_top_correlated_scatter.png"), scatter_plot,
       width = 11, height = 6, dpi = 300)

# ------------------------------------------------------------------------- #
# 8. Correlation "volcano" plot (r vs -log10 p), all genes
# ------------------------------------------------------------------------- #
corr_df$Category <- "Not significant"
corr_df$Category[corr_df$Spearman_adj_p < 0.05 & corr_df$Spearman_r >= 0.5]  <- "Positively correlated"
corr_df$Category[corr_df$Spearman_adj_p < 0.05 & corr_df$Spearman_r <= -0.5] <- "Negatively correlated"
corr_df$Category <- factor(corr_df$Category,
                           levels = c("Positively correlated", "Negatively correlated", "Not significant"))

label_genes <- rbind(top_pos, top_neg)

corr_volcano <- ggplot(corr_df, aes(x = Spearman_r, y = -log10(Spearman_p))) +
  geom_point(aes(color = Category), size = 1.2, alpha = 0.6) +
  scale_color_manual(values = c("Positively correlated" = "#E76F51",
                                "Negatively correlated" = "#457B9D",
                                "Not significant" = "grey75")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40", linewidth = 0.3) +
  ggrepel::geom_text_repel(
    data = label_genes, aes(x = Spearman_r, y = -log10(Spearman_p), label = Gene),
    size = 3, max.overlaps = 15
  ) +
  labs(
    title = "FUNDC1 Co-expression Landscape (GSE7621)",
    subtitle = paste0(nrow(sig_corr_df), " genes with |r| >= 0.5 and adj.p < 0.05"),
    x = "Spearman correlation with FUNDC1 (r)",
    y = expression(-log[10]~"(p-value)")
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), legend.title = element_blank())

ggsave(file.path(figures_dir, "07_FUNDC1_correlation_volcano.png"), corr_volcano,
       width = 8, height = 6.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 9. Save correlation results object for Script 08/09
# ------------------------------------------------------------------------- #
saveRDS(corr_df, file.path(results_dir, "GSE7621_FUNDC1_correlation.rds"))

message("\nSaved to ", results_dir, ": GSE7621_FUNDC1_correlation.rds")
message("Saved to ", tables_dir, ": 07_FUNDC1_correlation_full.csv, ",
        "07_FUNDC1_correlation_significant.csv")
message("Saved to ", figures_dir, ": 07_FUNDC1_top_correlated_scatter.png, ",
        "07_FUNDC1_correlation_volcano.png")

# ------------------------------------------------------------------------- #
# 10. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("07_Correlation_Analysis_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 07 (Correlation Analysis) complete. ===")
message("The significant co-expressed gene list (07_FUNDC1_correlation_significant.csv) ",
        "is what feeds into Script 08 (GO/KEGG) and Script 09 (GSEA).")
