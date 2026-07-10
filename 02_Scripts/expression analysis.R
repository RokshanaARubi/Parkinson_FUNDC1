################################################################################
# FUNDC1_PD_Project
# Script 05: FUNDC1 Expression Analysis
#
# Purpose:
#   Perform a focused, gene-specific analysis of FUNDC1 expression in
#   GSE7621 (PD vs Control): publication-quality boxplot with individual
#   sample points, parametric (t-test) AND non-parametric (Wilcoxon)
#   statistical comparison, effect size (Cohen's d), and a plain-language
#   summary consistent with the limma result from Script 04.
#
# Inputs (from Scripts 03-04, in 03_Results/):
#   - GSE7621_expr_matrix_annotated.rds
#   - GSE7621_group_labels.rds
#   - GSE7621_DEG_table.rds   (for cross-referencing the limma result)
#
# Outputs:
#   - 04_Figures/05_FUNDC1_boxplot.png
#   - 05_Tables/05_FUNDC1_statistical_comparison.csv
#   - 07_Logs/05_FUNDC1_Expression_sessionInfo_<timestamp>.txt
#
# Notes:
#   - The t-test here is reported ALONGSIDE the limma moderated-t result
#     from Script 04, not as a replacement for it. limma's empirical Bayes
#     shrinkage (borrowing variance information across all genes) is the
#     more statistically appropriate method for a single gene drawn from a
#     genome-wide experiment, and is the figure that should be quoted as
#     the primary DE statistic in the manuscript. The plain two-sample
#     t-test and Wilcoxon test are included here as widely-expected,
#     easily-interpretable companion statistics for a gene-level results
#     figure, and as a robustness check (do the conclusions change if you
#     don't borrow information across genes, or if you drop the normality
#     assumption entirely?).
#   - With n=9 (Control) vs n=16 (PD), the Wilcoxon rank-sum test is
#     particularly informative as a normality-free complement, since
#     group sizes are unequal and small.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_cran_packages <- c("ggplot2", "ggbeeswarm", "effsize")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggbeeswarm)
  library(effsize)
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
# 3. Load Script 03/04 outputs
# ------------------------------------------------------------------------- #
expr_path  <- file.path(results_dir, "GSE7621_expr_matrix_annotated.rds")
group_path <- file.path(results_dir, "GSE7621_group_labels.rds")
deg_path   <- file.path(results_dir, "GSE7621_DEG_table.rds")

missing_files <- Filter(Negate(file.exists), c(expr_path, group_path, deg_path))
if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n  ", paste(missing_files, collapse = "\n  "),
    "\nEnsure Scripts 03 and 04 completed successfully, and that the ",
    "working directory is the project root (currently: ", project_root, ")."
  )
}

expr_matrix <- readRDS(expr_path)
group       <- readRDS(group_path)
deg_table   <- readRDS(deg_path)

if (!identical(colnames(expr_matrix), names(group))) {
  stop("Sample order mismatch between expr_matrix and group labels. Aborting.")
}

if (!"FUNDC1" %in% rownames(expr_matrix)) {
  stop("FUNDC1 not found in expr_matrix. Check Script 03 output.")
}

# ------------------------------------------------------------------------- #
# 4. Extract FUNDC1 expression vector
# ------------------------------------------------------------------------- #
fundc1_expr <- expr_matrix["FUNDC1", ]

fundc1_df <- data.frame(
  Sample = names(fundc1_expr),
  Expression = as.numeric(fundc1_expr),
  Group = group[names(fundc1_expr)]
)

message("FUNDC1 expression summary by group:")
print(tapply(fundc1_df$Expression, fundc1_df$Group, summary))

# ------------------------------------------------------------------------- #
# 5. Statistical comparisons
# ------------------------------------------------------------------------- #
control_vals <- fundc1_df$Expression[fundc1_df$Group == "Control"]
pd_vals      <- fundc1_df$Expression[fundc1_df$Group == "PD"]

# 5a. Welch's two-sample t-test (does not assume equal variances -- more
#     appropriate than Student's t-test given the unequal group sizes, n=9
#     vs n=16, and avoids an unjustified equal-variance assumption).
t_test_result <- t.test(pd_vals, control_vals, var.equal = FALSE)

# 5b. Wilcoxon rank-sum test (Mann-Whitney U) -- normality-free robustness
#     check, appropriate given the small Control group (n=9).
wilcox_result <- wilcox.test(pd_vals, control_vals, exact = FALSE)

# 5c. Cohen's d effect size, with Hedges' correction for small sample bias.
cohend_result <- effsize::cohen.d(pd_vals, control_vals, hedges.correction = TRUE)

# 5d. Cross-reference against the Script 04 limma (moderated t) result --
#     this is the statistic that should be quoted as primary in the paper.
limma_stats <- deg_table[deg_table$Gene == "FUNDC1", ]

message("\n=== FUNDC1: PD vs Control statistical comparison ===")
message("Welch t-test:      t = ", round(t_test_result$statistic, 3),
        ", df = ", round(t_test_result$parameter, 1),
        ", p = ", signif(t_test_result$p.value, 3))
message("Wilcoxon rank-sum: W = ", round(wilcox_result$statistic, 3),
        ", p = ", signif(wilcox_result$p.value, 3))
message("Cohen's d (Hedges-corrected): d = ", round(cohend_result$estimate, 3),
        " (", cohend_result$magnitude, ")")
message("limma moderated-t (Script 04, primary statistic): logFC = ",
        round(limma_stats$logFC, 3), ", raw p = ", signif(limma_stats$P.Value, 3),
        ", adj.P.Val = ", signif(limma_stats$adj.P.Val, 3))

# ------------------------------------------------------------------------- #
# 6. Save statistical comparison table
# ------------------------------------------------------------------------- #
stat_summary <- data.frame(
  Method = c("Welch two-sample t-test", "Wilcoxon rank-sum test",
             "Cohen's d (Hedges-corrected)", "limma moderated t-test (primary)"),
  Statistic = c(
    round(as.numeric(t_test_result$statistic), 3),
    round(as.numeric(wilcox_result$statistic), 3),
    round(as.numeric(cohend_result$estimate), 3),
    round(limma_stats$t, 3)
  ),
  P_value = c(
    signif(t_test_result$p.value, 3),
    signif(wilcox_result$p.value, 3),
    NA,
    signif(limma_stats$P.Value, 3)
  ),
  Adjusted_P_value = c(NA, NA, NA, signif(limma_stats$adj.P.Val, 3)),
  Notes = c(
    "Does not assume equal variances",
    "Normality-free robustness check",
    cohend_result$magnitude,
    "Empirical Bayes moderated variance; primary reported statistic"
  )
)

write.csv(stat_summary, file.path(tables_dir, "05_FUNDC1_statistical_comparison.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 7. Publication-quality boxplot with individual sample points
# ------------------------------------------------------------------------- #
# Beeswarm-style jitter avoids overplotting while still showing every
# individual sample -- standard for small-n gene expression figures where
# hiding individual data points behind a boxplot alone would obscure spread.

p_label <- paste0("Welch t-test p = ", signif(t_test_result$p.value, 3),
                  "\nlimma adj.P.Val = ", signif(limma_stats$adj.P.Val, 3))

fundc1_plot <- ggplot(fundc1_df, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5, linewidth = 0.4) +
  ggbeeswarm::geom_beeswarm(aes(color = Group), size = 2.2, alpha = 0.85, cex = 2.5) +
  scale_fill_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  scale_color_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  annotate("text", x = 1.5, y = max(fundc1_df$Expression) * 1.03,
           label = p_label, size = 3.3, hjust = 0.5) +
  labs(
    title = "FUNDC1 Expression: Parkinson's Disease vs Control",
    subtitle = "GSE7621 (substantia nigra, GPL570 microarray, discovery cohort)",
    x = NULL,
    y = expression(log[2]~"FUNDC1 expression")
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  ) +
  ylim(NA, max(fundc1_df$Expression) * 1.12)

ggsave(file.path(figures_dir, "05_FUNDC1_boxplot.png"), fundc1_plot,
       width = 5.5, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 8. Save FUNDC1 expression values (for use in Script 06 ROC analysis)
# ------------------------------------------------------------------------- #
saveRDS(fundc1_df, file.path(results_dir, "GSE7621_FUNDC1_expression.rds"))

message("\nSaved to ", results_dir, ": GSE7621_FUNDC1_expression.rds")
message("Saved to ", tables_dir, ": 05_FUNDC1_statistical_comparison.csv")
message("Saved to ", figures_dir, ": 05_FUNDC1_boxplot.png")

# ------------------------------------------------------------------------- #
# 9. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("05_FUNDC1_Expression_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 05 (FUNDC1 Expression Analysis) complete. ===")
message("Note: report the limma adj.P.Val as the primary DE statistic in the ",
        "manuscript; the t-test/Wilcoxon results are companion/robustness ",
        "statistics for the figure legend, not a substitute.")
