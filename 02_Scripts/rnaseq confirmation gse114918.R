################################################################################
# FUNDC1_PD_Project
# Script 13: RNA-seq Confirmation (GSE114918)
#
# Purpose:
#   Provide an RNA-seq-based confirmation of FUNDC1's differential expression
#   direction (PD vs Control), independent of the microarray platforms used
#   in the discovery (GSE7621) and validation (GSE49036) cohorts.
#
# IMPORTANT DESIGN NOTE (read before running):
#   GSE114918's primary published purpose was comparing SNc vs VTA dopamine
#   neuron SUBTYPES (differential vulnerability study), not primarily a PD
#   vs Control study. However, the source publication states the cohort
#   includes both Control and PD cases, each with SNc and VTA samples. To
#   keep this comparison analogous to the discovery/validation cohorts
#   (which are whole substantia nigra tissue), this script:
#     1. Identifies BOTH the disease-status AND brain-region annotations in
#        the sample metadata,
#     2. RESTRICTS the analysis to SNc samples only (excluding VTA), since
#        mixing regions would confound any PD vs Control comparison,
#     3. Proceeds with PD vs Control DE only on this SNc subset.
#   If brain-region metadata cannot be reliably identified, the script stops
#   rather than risk silently mixing SNc and VTA samples into one
#   comparison -- this would be a serious, hard-to-detect methodological
#   error if it happened silently.
#
# IMPORTANT DATA-FORMAT NOTE:
#   Unlike the microarray series used in Scripts 01-11, RNA-seq GEO series
#   frequently do NOT include expression values in the series matrix file
#   itself (only sample metadata) -- actual counts are often deposited as a
#   separate supplementary file. This script checks for that and provides
#   clear next-step instructions if the series matrix's expression matrix
#   turns out to be empty, rather than failing with a cryptic error.
#
# Inputs:
#   - Downloads GSE114918 from GEO (series matrix; supplementary counts file
#     if needed, per the data-format note above)
#
# Outputs:
#   - 03_Results/GSE114918_SNc_expr_matrix_annotated.rds, _DEG_table.rds
#   - 05_Tables/13_FUNDC1_RNAseq_confirmation_comparison.csv
#   - 04_Figures/13_FUNDC1_RNAseq_boxplot.png
#   - 04_Figures/13_FUNDC1_three_cohort_forest_plot.png
#   - 07_Logs/13_RNAseq_Confirmation_sessionInfo_<timestamp>.txt
#
# Notes:
#   - DESeq2 is used for the counts-based DE analysis (NOT limma), since
#     limma's continuous-intensity assumptions don't apply to raw RNA-seq
#     counts. DESeq2's own independent filtering, size-factor normalization,
#     and negative-binomial dispersion modeling are the standard, appropriate
#     approach for this data type.
#   - Given the very small likely subgroup size after restricting to SNc-only
#     PD vs Control samples (RNA-seq cohorts here are typically smaller than
#     the microarray series), results should be interpreted as a directional
#     confirmation, not a well-powered standalone test.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
options(timeout = 1200)
if (.Platform$OS.type == "windows") options(download.file.method = "wininet")

install_and_verify <- function(pkg, bioc = FALSE, max_attempts = 3) {
  for (attempt in seq_len(max_attempts)) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      message("  '", pkg, "' already installed and loadable.")
      return(invisible(TRUE))
    }
    message("  Installing '", pkg, "' (attempt ", attempt, "/", max_attempts, ")...")
    tryCatch(
      {
        if (bioc) {
          if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
          BiocManager::install(pkg, update = FALSE, ask = FALSE, force = TRUE)
        } else {
          install.packages(pkg)
        }
      },
      error = function(e) message("    Install attempt failed: ", conditionMessage(e))
    )
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Failed to install/load '", pkg, "' after ", max_attempts, " attempts.")
  }
  invisible(TRUE)
}

install_and_verify("GEOquery", bioc = TRUE)
install_and_verify("Biobase", bioc = TRUE)
install_and_verify("DESeq2", bioc = TRUE)
install_and_verify("ggplot2", bioc = FALSE)
install_and_verify("dplyr", bioc = FALSE)

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(DESeq2)
  library(ggplot2)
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

GSE_ID <- "GSE114918"

# ------------------------------------------------------------------------- #
# 3. Load GSE114918 series matrix (metadata; may or may not include exprs)
# ------------------------------------------------------------------------- #
message("=== Step 1: Loading ", GSE_ID, " series matrix ===")

gse_list <- tryCatch(
  getGEO(GSE_ID, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = data_dir),
  error = function(e) stop("Failed to download/parse ", GSE_ID, ": ", conditionMessage(e))
)

if (length(gse_list) == 0) stop("getGEO() returned an empty list for ", GSE_ID, ".")
eset <- gse_list[[1]]

pheno_data <- pData(eset)
expr_matrix_check <- exprs(eset)

message("Series matrix sample metadata: ", nrow(pheno_data), " samples")
message("Series matrix expression data dimensions: ",
        nrow(expr_matrix_check), " features x ", ncol(expr_matrix_check), " samples")

# ------------------------------------------------------------------------- #
# 4. Check whether expression data is actually present
# ------------------------------------------------------------------------- #
if (nrow(expr_matrix_check) == 0 || all(is.na(expr_matrix_check))) {
  message(
    "\n*** The series matrix for ", GSE_ID, " does NOT contain expression ",
    "values (this is common for RNA-seq GEO series -- counts are often only ",
    "in a supplementary file). ***\n",
    "\nAttempting to locate and download supplementary files..."
  )
  
  supp_files <- tryCatch(
    getGEOSuppFiles(GSE_ID, baseDir = data_dir, makeDirectory = TRUE, fetch_files = TRUE),
    error = function(e) {
      message("Could not auto-download supplementary files: ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(supp_files) || nrow(supp_files) == 0) {
    stop(
      "No supplementary expression files could be found/downloaded automatically ",
      "for ", GSE_ID, ".\n\n",
      "MANUAL STEP REQUIRED:\n",
      "1. Visit https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", GSE_ID, "\n",
      "2. Look for a supplementary counts/RPKM/FPKM matrix file (often a .txt.gz ",
      "or .csv.gz under 'Series' supplementary files, or check the associated ",
      "Mendeley Data repository referenced in the original publication).\n",
      "3. Download it manually and place it in: ", file.path(data_dir, GSE_ID), "\n",
      "4. Tell me the exact filename and column layout, and I will update this ",
      "script to read it directly instead of relying on getGEOSuppFiles()."
    )
  }
  
  message("Downloaded supplementary file(s):")
  print(rownames(supp_files))
  stop(
    "Supplementary file(s) downloaded to ", file.path(data_dir, GSE_ID), " -- ",
    "but this script does not yet know their internal format (column layout, ",
    "gene ID type, counts vs normalized values). Please inspect the file(s) ",
    "listed above and share the first few lines/columns with me so I can ",
    "write the correct parsing step, rather than guessing at a format that ",
    "could silently misalign samples or genes."
  )
}

# If we reach here, expression data WAS present in the series matrix.
message("\nExpression data found directly in series matrix -- proceeding.")
feature_data <- fData(eset)

# ------------------------------------------------------------------------- #
# 5. Identify disease-status AND brain-region columns
# ------------------------------------------------------------------------- #
message("\n=== Step 2: Identifying disease status and brain region ===")

char_cols <- grep("characteristics_ch1", colnames(pheno_data), value = TRUE)

message("Available characteristics columns and their values:")
for (col in char_cols) {
  message("  ", col, ": ", paste(unique(as.character(pheno_data[[col]])), collapse = " | "))
}

group_col <- NULL
region_col <- NULL
for (col in char_cols) {
  vals <- tolower(as.character(pheno_data[[col]]))
  if (is.null(group_col) && any(grepl("parkinson|control|disease state|diagnosis", vals))) {
    group_col <- col
  }
  if (is.null(region_col) && any(grepl("\\bsnc\\b|\\bvta\\b|substantia nigra|ventral tegmental|region|tissue", vals))) {
    region_col <- col
  }
}

if (is.null(group_col)) {
  stop(
    "Could not automatically identify a disease-status column in ", GSE_ID, ".\n",
    "Review the characteristics columns printed above and set 'group_col' ",
    "manually before re-running this section."
  )
}
if (is.null(region_col)) {
  stop(
    "Could not automatically identify a brain-region (SNc vs VTA) column in ",
    GSE_ID, ".\n",
    "This is REQUIRED before proceeding -- without it, SNc and VTA samples ",
    "could be silently mixed into the PD vs Control comparison, confounding ",
    "the result. Review the characteristics columns printed above and set ",
    "'region_col' manually before re-running."
  )
}

message("\nUsing '", group_col, "' for disease status and '", region_col,
        "' for brain region.")

# ------------------------------------------------------------------------- #
# 6. Restrict to SNc samples only, then assign PD/Control group
# ------------------------------------------------------------------------- #
region_vals <- tolower(as.character(pheno_data[[region_col]]))
is_snc <- grepl("\\bsnc\\b|substantia nigra", region_vals) & !grepl("\\bvta\\b", region_vals)

message("SNc samples identified: ", sum(is_snc), " / ", length(is_snc))

if (sum(is_snc) < 6) {
  stop(
    "Fewer than 6 SNc samples identified (", sum(is_snc), ") -- too few for a ",
    "meaningful PD vs Control comparison. Verify 'region_col' and the SNc ",
    "detection pattern are correct by inspecting pheno_data[[region_col]] ",
    "manually."
  )
}

pheno_snc <- pheno_data[is_snc, ]
group_vals <- tolower(as.character(pheno_snc[[group_col]]))
group_snc <- factor(
  ifelse(grepl("parkinson|\\bpd\\b", group_vals), "PD", "Control"),
  levels = c("Control", "PD")
)
names(group_snc) <- rownames(pheno_snc)

message("\nSNc-only group counts:")
print(table(group_snc))

if (any(is.na(group_snc)) || length(unique(group_snc)) < 2) {
  stop(
    "Could not cleanly classify SNc samples into both PD and Control groups.\n",
    "Inspect pheno_snc[[group_col]] manually -- the disease-status wording ",
    "in this series may differ from 'parkinson'/'control' and need a custom ",
    "pattern."
  )
}

expr_matrix_snc <- expr_matrix_check[, rownames(pheno_snc), drop = FALSE]

# ------------------------------------------------------------------------- #
# 7. Determine if data are raw counts (DESeq2) or already normalized
# ------------------------------------------------------------------------- #
# Raw counts are non-negative integers with a wide dynamic range; if values
# look like already-normalized continuous data (e.g. FPKM/TPM/log-values),
# DESeq2's integer-count assumption would be violated.
looks_like_counts <- all(expr_matrix_snc >= 0, na.rm = TRUE) &&
  all(abs(expr_matrix_snc - round(expr_matrix_snc)) < 1e-6, na.rm = TRUE)

message("\nData appear to be raw integer counts: ", looks_like_counts)

if (!looks_like_counts) {
  stop(
    "Expression values do not look like raw integer counts (required for ",
    "DESeq2). They may already be normalized (FPKM/TPM/log-CPM).\n",
    "Inspect summary(as.vector(expr_matrix_snc)) manually, then tell me the ",
    "apparent value range/units so I can switch this script to an ",
    "appropriate limma-based approach for pre-normalized continuous data ",
    "instead of DESeq2."
  )
}

# ------------------------------------------------------------------------- #
# 8. Differential expression via DESeq2
# ------------------------------------------------------------------------- #
message("\n=== Step 3: Differential expression (DESeq2, SNc PD vs Control) ===")

count_matrix <- round(expr_matrix_snc)
storage.mode(count_matrix) <- "integer"

col_data <- data.frame(Group = group_snc, row.names = names(group_snc))

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = col_data, design = ~ Group)

# Standard, conservative pre-filter: keep genes with at least 10 total reads
# across all samples (DESeq2 vignette recommendation), before running DESeq.
dds <- dds[rowSums(counts(dds)) >= 10, ]
message("Genes retained after low-count filtering: ", nrow(dds))

dds <- DESeq(dds)
res <- results(dds, contrast = c("Group", "PD", "Control"), alpha = 0.05)
res_df <- as.data.frame(res)
res_df$Gene <- rownames(res_df)

n_sig_rnaseq <- sum(res_df$padj < 0.05, na.rm = TRUE)
message("Total genes tested: ", nrow(res_df), "; significant (padj<0.05): ", n_sig_rnaseq)

if (!"FUNDC1" %in% res_df$Gene) {
  stop(
    "FUNDC1 not found in the RNA-seq gene identifiers for ", GSE_ID, ".\n",
    "Check whether rownames(count_matrix) are gene symbols or another ID ",
    "type (e.g. Ensembl IDs) -- if Ensembl, FUNDC1's ID is ENSG00000155636 ",
    "and this script needs an ID-conversion step added."
  )
}

fundc1_stats_rnaseq <- res_df[res_df$Gene == "FUNDC1", ]
message("\n=== FUNDC1 differential expression, RNA-seq confirmation (",
        GSE_ID, ", SNc only) ===")
print(fundc1_stats_rnaseq)

saveRDS(res_df, file.path(results_dir, paste0(GSE_ID, "_SNc_DEG_table.rds")))
write.csv(res_df, file.path(tables_dir, "13_GSE114918_SNc_DEG_table_full.csv"), row.names = FALSE)

vst_expr <- assay(vst(dds, blind = TRUE))
saveRDS(vst_expr, file.path(results_dir, paste0(GSE_ID, "_SNc_expr_matrix_annotated.rds")))

# ------------------------------------------------------------------------- #
# 9. Three-cohort comparison: discovery, validation, RNA-seq confirmation
# ------------------------------------------------------------------------- #
message("\n=== Step 4: Three-cohort FUNDC1 comparison ===")

deg_discovery <- readRDS(file.path(results_dir, "GSE7621_DEG_table.rds"))
fundc1_disc <- deg_discovery[deg_discovery$Gene == "FUNDC1", ]
fundc1_disc$SE <- fundc1_disc$logFC / fundc1_disc$t

validation_comp <- read.csv(file.path(tables_dir, "11_FUNDC1_validation_comparison.csv"),
                            stringsAsFactors = FALSE)

# DESeq2's 'log2FoldChange' and 'lfcSE' map directly onto the logFC/SE
# convention used for the other two cohorts.
three_cohort_df <- data.frame(
  Cohort = c("Discovery (GSE7621)", validation_comp$Cohort[2],
             paste0("RNA-seq (", GSE_ID, ", SNc)")),
  logFC = c(fundc1_disc$logFC, validation_comp$logFC[2], fundc1_stats_rnaseq$log2FoldChange),
  CI_lower = c(fundc1_disc$logFC - 1.96 * abs(fundc1_disc$SE),
               validation_comp$CI_lower[2],
               fundc1_stats_rnaseq$log2FoldChange - 1.96 * fundc1_stats_rnaseq$lfcSE),
  CI_upper = c(fundc1_disc$logFC + 1.96 * abs(fundc1_disc$SE),
               validation_comp$CI_upper[2],
               fundc1_stats_rnaseq$log2FoldChange + 1.96 * fundc1_stats_rnaseq$lfcSE),
  P_value = c(fundc1_disc$P.Value, validation_comp$P_value[2], fundc1_stats_rnaseq$pvalue),
  Adj_P_value = c(fundc1_disc$adj.P.Val, validation_comp$Adj_P_value[2], fundc1_stats_rnaseq$padj)
)

all_same_direction <- length(unique(sign(three_cohort_df$logFC))) == 1

message("\nFUNDC1 across all three cohorts:")
print(three_cohort_df)
message("\nAll three cohorts show the same direction of change: ", all_same_direction)

write.csv(three_cohort_df, file.path(tables_dir, "13_FUNDC1_RNAseq_confirmation_comparison.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 10. Three-cohort forest plot
# ------------------------------------------------------------------------- #
three_cohort_df$Cohort <- factor(three_cohort_df$Cohort, levels = rev(three_cohort_df$Cohort))

forest_plot_3 <- ggplot(three_cohort_df, aes(x = logFC, y = Cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper), width = 0.15, linewidth = 0.6, orientation = "y") +
  geom_point(size = 4, color = "#457B9D") +
  labs(
    title = "FUNDC1 Differential Expression Across Three Independent Cohorts",
    subtitle = paste0("Same direction in all cohorts: ", all_same_direction),
    x = expression(log[2]~"Fold Change (PD vs Control) \u00b1 95% CI"),
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(figures_dir, "13_FUNDC1_three_cohort_forest_plot.png"), forest_plot_3,
       width = 8, height = 4.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 11. FUNDC1 boxplot for the RNA-seq cohort (VST-transformed values)
# ------------------------------------------------------------------------- #
fundc1_vst <- vst_expr["FUNDC1", ]
fundc1_df_rnaseq <- data.frame(Sample = names(fundc1_vst),
                               Expression = as.numeric(fundc1_vst),
                               Group = group_snc[names(fundc1_vst)])

fundc1_plot_rnaseq <- ggplot(fundc1_df_rnaseq, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(color = Group), width = 0.12, size = 2, alpha = 0.85) +
  scale_fill_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  scale_color_manual(values = c("Control" = "#457B9D", "PD" = "#E76F51")) +
  labs(title = paste0("FUNDC1 Expression: RNA-seq Confirmation (", GSE_ID, ", SNc)"),
       subtitle = paste0("log2FC = ", round(fundc1_stats_rnaseq$log2FoldChange, 3),
                         ", padj = ", signif(fundc1_stats_rnaseq$padj, 3)),
       x = NULL, y = "VST-transformed expression") +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

ggsave(file.path(figures_dir, "13_FUNDC1_RNAseq_boxplot.png"), fundc1_plot_rnaseq,
       width = 5.5, height = 5.5, dpi = 300)

# ------------------------------------------------------------------------- #
# 12. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("13_RNAseq_Confirmation_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 13 (RNA-seq Confirmation) complete. ===")
message("Given the likely small SNc-only PD vs Control sample size in this ",
        "cohort, treat this as a directional confirmation across an ",
        "independent technology (RNA-seq vs microarray), not a fourth ",
        "independently powered significance test.")