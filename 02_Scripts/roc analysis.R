################################################################################
# FUNDC1_PD_Project
# Script 06: ROC Analysis
#
# Purpose:
#   Evaluate FUNDC1 expression's diagnostic/discriminative potential for
#   distinguishing PD from Control in GSE7621 using ROC curve analysis
#   (AUC, 95% CI, optimal cutoff, sensitivity, specificity).
#
# Inputs (from Script 05, in 03_Results/):
#   - GSE7621_FUNDC1_expression.rds  (Sample, Expression, Group data.frame)
#
# Outputs:
#   - 04_Figures/06_FUNDC1_ROC_curve.png
#   - 05_Tables/06_FUNDC1_ROC_summary.csv
#   - 07_Logs/06_ROC_Analysis_sessionInfo_<timestamp>.txt
#
# Notes:
#   - AUC alone does not indicate clinical utility, and a single-gene AUC
#     from a discovery cohort of n=25 should be interpreted as a candidate
#     signal to be confirmed in the validation cohort (Script 11), NOT as
#     evidence of a ready-to-deploy diagnostic biomarker. This distinction
#     is stated explicitly in the console output and results table so it
#     isn't lost when these numbers are later dropped into a manuscript.
#   - The DeLong method is used for the AUC confidence interval (pROC
#     default for two unpaired ROC curves / single curve CI), which is
#     analytic rather than bootstrap-based and is standard for this type
#     of comparison.
#   - Youden's J statistic is used to select the "optimal" cutoff -- this
#     is a common convention, not a claim that this specific threshold has
#     been clinically validated.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
required_cran_packages <- c("pROC", "ggplot2")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(pROC)
  library(ggplot2)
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
# 3. Load Script 05 output
# ------------------------------------------------------------------------- #
fundc1_path <- file.path(results_dir, "GSE7621_FUNDC1_expression.rds")

if (!file.exists(fundc1_path)) {
  stop(
    "Missing required input file: ", fundc1_path, "\n",
    "Ensure Script 05 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

fundc1_df <- readRDS(fundc1_path)

message("Loaded FUNDC1 expression data: ", nrow(fundc1_df), " samples")
print(table(fundc1_df$Group))

# ------------------------------------------------------------------------- #
# 4. Run ROC analysis
# ------------------------------------------------------------------------- #
# pROC::roc() expects response (the true class) and predictor (the
# continuous score). We explicitly set direction and levels to guarantee
# the AUC is oriented consistently: here we test whether LOWER FUNDC1
# expression predicts PD, matching the downregulation trend found in
# Scripts 04-05 (direction = ">" means predictor is expected to be higher
# in the first level (Control) and lower in the second (PD)).

roc_obj <- roc(
  response  = fundc1_df$Group,
  predictor = fundc1_df$Expression,
  levels    = c("Control", "PD"),
  direction = ">",     # Control expected higher than PD, per Script 04/05 trend
  ci        = TRUE,    # DeLong CI for AUC
  quiet     = TRUE
)

auc_value <- as.numeric(auc(roc_obj))
auc_ci    <- ci.auc(roc_obj)

message("\n=== FUNDC1 ROC analysis (PD vs Control, GSE7621) ===")
message("AUC = ", round(auc_value, 3),
        " (95% CI: ", round(auc_ci[1], 3), " - ", round(auc_ci[3], 3), ")")

# ------------------------------------------------------------------------- #
# 5. Optimal cutoff (Youden's J statistic)
# ------------------------------------------------------------------------- #
# Youden's J = sensitivity + specificity - 1, maximized at the "optimal"
# operating point. Reported as a candidate threshold, not a validated
# clinical cutoff -- this requires external validation (Script 11) and
# ideally a prospective cohort before any clinical claim.

optimal_coords <- coords(
  roc_obj, x = "best", best.method = "youden",
  ret = c("threshold", "sensitivity", "specificity", "ppv", "npv", "accuracy"),
  transpose = FALSE
)

message("\nOptimal cutoff (Youden's J):")
print(optimal_coords)

# ------------------------------------------------------------------------- #
# 6. Save ROC summary table
# ------------------------------------------------------------------------- #
roc_summary <- data.frame(
  Metric = c(
    "AUC",
    "AUC_95CI_lower",
    "AUC_95CI_upper",
    "Optimal_threshold_log2_expr",
    "Sensitivity_at_optimal",
    "Specificity_at_optimal",
    "PPV_at_optimal",
    "NPV_at_optimal",
    "Accuracy_at_optimal",
    "N_Control",
    "N_PD",
    "Direction"
  ),
  Value = c(
    round(auc_value, 3),
    round(auc_ci[1], 3),
    round(auc_ci[3], 3),
    round(optimal_coords$threshold, 3),
    round(optimal_coords$sensitivity, 3),
    round(optimal_coords$specificity, 3),
    round(optimal_coords$ppv, 3),
    round(optimal_coords$npv, 3),
    round(optimal_coords$accuracy, 3),
    sum(fundc1_df$Group == "Control"),
    sum(fundc1_df$Group == "PD"),
    "Lower FUNDC1 expression predicts PD (per observed downregulation trend)"
  )
)

write.csv(roc_summary, file.path(tables_dir, "06_FUNDC1_ROC_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 7. Publication-quality ROC curve plot
# ------------------------------------------------------------------------- #
roc_df <- data.frame(
  Specificity = rev(roc_obj$specificities),
  Sensitivity = rev(roc_obj$sensitivities)
)

auc_label <- paste0("AUC = ", round(auc_value, 3),
                    " (95% CI: ", round(auc_ci[1], 3), "\u2013", round(auc_ci[3], 3), ")")

roc_plot <- ggplot(roc_df, aes(x = 1 - Specificity, y = Sensitivity)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(color = "#E76F51", linewidth = 1) +
  geom_point(
    data = data.frame(x = 1 - optimal_coords$specificity, y = optimal_coords$sensitivity),
    aes(x = x, y = y), color = "black", size = 2.5
  ) +
  annotate("text", x = 0.6, y = 0.15, label = auc_label, size = 4, hjust = 0) +
  labs(
    title = "ROC Curve: FUNDC1 Expression as a Classifier of PD vs Control",
    subtitle = "GSE7621 (substantia nigra, GPL570 microarray, discovery cohort)",
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  coord_equal() +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(figures_dir, "06_FUNDC1_ROC_curve.png"), roc_plot,
       width = 6, height = 6, dpi = 300)

# ------------------------------------------------------------------------- #
# 8. Save ROC object for reuse (e.g. comparison with validation cohort ROC)
# ------------------------------------------------------------------------- #
saveRDS(roc_obj, file.path(results_dir, "GSE7621_FUNDC1_roc.rds"))

message("\nSaved to ", results_dir, ": GSE7621_FUNDC1_roc.rds")
message("Saved to ", tables_dir, ": 06_FUNDC1_ROC_summary.csv")
message("Saved to ", figures_dir, ": 06_FUNDC1_ROC_curve.png")

# ------------------------------------------------------------------------- #
# 9. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("06_ROC_Analysis_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 06 (ROC Analysis) complete. ===")
message("Remember: this AUC reflects the DISCOVERY cohort only (n=25). Treat ",
        "it as a candidate signal pending confirmation in the validation ",
        "cohort (GSE20292, Script 11), not as a standalone diagnostic claim.")