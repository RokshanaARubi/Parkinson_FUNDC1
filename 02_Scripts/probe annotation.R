################################################################################
# FUNDC1_PD_Project
# Script 03: Probe Annotation
#
# Purpose:
#   Map Affymetrix GPL570 probe IDs in the QC'd GSE7621 expression matrix to
#   HGNC gene symbols, collapse multiple probes mapping to the same gene into
#   a single value per gene (standard practice for downstream DE/enrichment
#   analysis), and confirm that FUNDC1 is present and uniquely resolvable.
#
# Inputs (from Scripts 01-02, in 03_Results/):
#   - GSE7621_expr_matrix_clean.rds   (log2, quantile-normalized, NA-free)
#   - GSE7621_feature_data.rds        (probe/platform annotation, from Script 01)
#   - GSE7621_group_labels.rds        (PD / Control factor)
#
# Outputs:
#   - 03_Results/GSE7621_expr_matrix_annotated.rds  (gene-symbol x sample matrix)
#   - 05_Tables/03_Annotation_summary.csv
#   - 05_Tables/03_FUNDC1_probe_mapping.csv
#   - 07_Logs/03_Probe_Annotation_sessionInfo_<timestamp>.txt
#
# Notes:
#   - We annotate using the feature_data saved directly from the GEO series
#     matrix (via GEOquery's AnnotGPL = TRUE in Script 01), which already
#     contains manufacturer + NCBI-curated gene symbols for GPL570. This is
#     preferred over a separate annotation package (e.g. hgu133plus2.db)
#     because it guarantees the annotation matches exactly what was
#     deposited alongside this specific series, avoiding version drift
#     between the platform annotation package and the actual GEO record.
#   - Multiple probes per gene are collapsed by MAXIMUM MEAN EXPRESSION
#     across all samples (the standard "most informative probe" approach
#     used in limma/GEO2R workflows), not by averaging, since averaging
#     probes with different hybridization efficiencies can dilute genuine
#     signal.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
# No new Bioconductor annotation packages required -- we use the feature
# data already bundled with the GEO series matrix (see Notes above).
required_cran_packages <- c("dplyr")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(dplyr)
})

# ------------------------------------------------------------------------- #
# 2. Paths
# ------------------------------------------------------------------------- #
project_root <- getwd()
results_dir  <- file.path(project_root, "03_Results")
tables_dir   <- file.path(project_root, "05_Tables")
log_dir      <- file.path(project_root, "07_Logs")

for (d in c(tables_dir, log_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------------------------------------------------- #
# 3. Load Script 01/02 outputs
# ------------------------------------------------------------------------- #
expr_path    <- file.path(results_dir, "GSE7621_expr_matrix_clean.rds")
feature_path <- file.path(results_dir, "GSE7621_feature_data.rds")
group_path   <- file.path(results_dir, "GSE7621_group_labels.rds")

missing_files <- Filter(Negate(file.exists), c(expr_path, feature_path, group_path))
if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n  ", paste(missing_files, collapse = "\n  "),
    "\nEnsure Scripts 01 and 02 have both completed successfully, and that ",
    "the working directory is the project root (currently: ", project_root, ")."
  )
}

expr_matrix  <- readRDS(expr_path)
feature_data <- readRDS(feature_path)
group        <- readRDS(group_path)

message("Loaded QC'd expression matrix: ", nrow(expr_matrix), " probes x ",
        ncol(expr_matrix), " samples")
message("Loaded feature/annotation table: ", nrow(feature_data), " rows x ",
        ncol(feature_data), " columns")

# ------------------------------------------------------------------------- #
# 4. Identify the gene symbol column in feature_data
# ------------------------------------------------------------------------- #
# GEOquery's AnnotGPL=TRUE typically provides a "Gene symbol" column (NCBI-
# curated). We search case-insensitively for common naming variants since
# this can differ slightly across GEO platform annotation versions.

symbol_col_candidates <- c("Gene symbol", "Gene Symbol", "GENE_SYMBOL",
                           "Symbol", "gene_assignment")
symbol_col <- intersect(symbol_col_candidates, colnames(feature_data))[1]

if (is.na(symbol_col) || length(symbol_col) == 0) {
  # Fall back to a fuzzy, case-insensitive search
  fuzzy_match <- grep("symbol", colnames(feature_data), ignore.case = TRUE, value = TRUE)
  if (length(fuzzy_match) > 0) {
    symbol_col <- fuzzy_match[1]
  } else {
    stop(
      "Could not locate a gene symbol column in feature_data.\n",
      "Available columns: ", paste(colnames(feature_data), collapse = ", "), "\n",
      "Inspect GSE7621_feature_data.rds manually and set 'symbol_col' by hand."
    )
  }
}

message("\nUsing feature_data column for gene symbols: '", symbol_col, "'")

# ------------------------------------------------------------------------- #
# 5. Build a clean probe -> gene symbol lookup table
# ------------------------------------------------------------------------- #
# feature_data rownames are probe IDs (e.g. "1007_s_at"), matching the
# expression matrix rownames exactly, since both derive from the same
# ExpressionSet in Script 01.

probe_to_symbol <- data.frame(
  ProbeID = rownames(feature_data),
  Symbol  = as.character(feature_data[[symbol_col]]),
  stringsAsFactors = FALSE
)

# Clean up: trim whitespace, treat blank strings as NA, and note that some
# platforms encode multi-gene probes as "///"-delimited strings (e.g.
# "GENE1 /// GENE2"). We keep only the FIRST gene symbol per probe for
# uniqueness -- probes mapping ambiguously to multiple genes contribute
# less reliable signal to any single gene's DE estimate.
probe_to_symbol$Symbol <- trimws(probe_to_symbol$Symbol)
probe_to_symbol$Symbol[probe_to_symbol$Symbol == ""] <- NA
multi_gene_probes <- grepl("///", probe_to_symbol$Symbol)
probe_to_symbol$Symbol <- sapply(strsplit(probe_to_symbol$Symbol, "///"),
                                 function(x) trimws(x[1]))

message("\nProbes with multiple gene symbols (kept first symbol only): ",
        sum(multi_gene_probes, na.rm = TRUE))

# Confirm probe order matches the expression matrix before merging.
if (!identical(probe_to_symbol$ProbeID, rownames(expr_matrix))) {
  # Reorder defensively rather than assuming identical order.
  probe_to_symbol <- probe_to_symbol[match(rownames(expr_matrix),
                                           probe_to_symbol$ProbeID), ]
  if (!identical(probe_to_symbol$ProbeID, rownames(expr_matrix))) {
    stop("Failed to align probe_to_symbol with expr_matrix rownames after reordering.")
  }
}

# ------------------------------------------------------------------------- #
# 6. Remove probes with no gene symbol (unannotated / control probes)
# ------------------------------------------------------------------------- #
n_unannotated <- sum(is.na(probe_to_symbol$Symbol))
message("\nProbes with no gene symbol (removed): ", n_unannotated,
        " out of ", nrow(probe_to_symbol))

keep <- !is.na(probe_to_symbol$Symbol)
expr_matrix_annot   <- expr_matrix[keep, , drop = FALSE]
probe_to_symbol_kept <- probe_to_symbol[keep, ]

# ------------------------------------------------------------------------- #
# 7. Collapse multiple probes per gene -> one row per gene symbol
# ------------------------------------------------------------------------- #
# Standard approach: for genes represented by multiple probes, keep the
# probe with the HIGHEST MEAN EXPRESSION across all samples (the most
# informative / most reliably detected probe), rather than averaging.

probe_mean_expr <- rowMeans(expr_matrix_annot)

collapse_df <- data.frame(
  ProbeID = probe_to_symbol_kept$ProbeID,
  Symbol  = probe_to_symbol_kept$Symbol,
  MeanExpr = probe_mean_expr,
  stringsAsFactors = FALSE
)

best_probe_per_gene <- collapse_df %>%
  group_by(Symbol) %>%
  slice_max(order_by = MeanExpr, n = 1, with_ties = FALSE) %>%
  ungroup()

message("\nUnique gene symbols after collapsing multi-probe genes: ",
        nrow(best_probe_per_gene), " (from ", nrow(collapse_df), " annotated probes)")

expr_matrix_gene <- expr_matrix_annot[best_probe_per_gene$ProbeID, , drop = FALSE]
rownames(expr_matrix_gene) <- best_probe_per_gene$Symbol

# Final alignment check with group labels before saving.
if (!identical(colnames(expr_matrix_gene), names(group))) {
  stop("Sample order mismatch between expr_matrix_gene and group labels. Aborting.")
}

# ------------------------------------------------------------------------- #
# 8. Confirm FUNDC1 is present and report its probe mapping
# ------------------------------------------------------------------------- #
fundc1_all_probes <- collapse_df %>% filter(Symbol == "FUNDC1")

if (nrow(fundc1_all_probes) == 0) {
  stop(
    "FUNDC1 was not found in the annotated probe set.\n",
    "This is a critical failure for this project -- inspect probe_to_symbol ",
    "manually (e.g. grep('FUNDC1', feature_data[[symbol_col]])) to check for ",
    "naming/case variants before proceeding."
  )
}

message("\nFUNDC1 probe(s) found on GPL570:")
print(fundc1_all_probes)

fundc1_selected_probe <- best_probe_per_gene %>% filter(Symbol == "FUNDC1")
message("\nProbe selected to represent FUNDC1 (highest mean expression): ",
        fundc1_selected_probe$ProbeID,
        " (mean log2 expr = ", round(fundc1_selected_probe$MeanExpr, 3), ")")

write.csv(fundc1_all_probes, file.path(tables_dir, "03_FUNDC1_probe_mapping.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 9. Save annotation summary table
# ------------------------------------------------------------------------- #
annotation_summary <- data.frame(
  Metric = c(
    "N_probes_input",
    "N_probes_unannotated_removed",
    "N_probes_annotated",
    "N_unique_genes_final",
    "Symbol_column_used",
    "FUNDC1_n_probes_on_platform",
    "FUNDC1_probe_selected",
    "FUNDC1_mean_log2_expression"
  ),
  Value = c(
    nrow(expr_matrix),
    n_unannotated,
    nrow(expr_matrix_annot),
    nrow(expr_matrix_gene),
    symbol_col,
    nrow(fundc1_all_probes),
    fundc1_selected_probe$ProbeID,
    round(fundc1_selected_probe$MeanExpr, 3)
  )
)

write.csv(annotation_summary, file.path(tables_dir, "03_Annotation_summary.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 10. Save gene-level annotated expression matrix for Script 04 (DE analysis)
# ------------------------------------------------------------------------- #
saveRDS(expr_matrix_gene, file.path(results_dir, "GSE7621_expr_matrix_annotated.rds"))

message("\nSaved to ", results_dir, ":")
message("  - GSE7621_expr_matrix_annotated.rds  (", nrow(expr_matrix_gene),
        " genes x ", ncol(expr_matrix_gene), " samples)")

# ------------------------------------------------------------------------- #
# 11. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("03_Probe_Annotation_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 03 (Probe Annotation) complete. ===")
message("Confirm FUNDC1 was found (see 05_Tables/03_FUNDC1_probe_mapping.csv) ",
        "before proceeding to Script 04 (Differential Expression).")
# 