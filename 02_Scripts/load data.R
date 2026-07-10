################################################################################
# FUNDC1_PD_Project
# Script 01: Load Data
#
# Purpose:
#   Download (or load a locally cached copy of) the GSE7621 series matrix file,
#   extract the expression matrix and phenotype (sample metadata) table, run
#   basic structural/integrity checks, and save clean R objects to disk for
#   all downstream scripts (02_QC, 03_Annotation, 04_DE, ...).
#
# Dataset:
#   GSE7621 - Human substantia nigra, Affymetrix HG-U133 Plus 2.0 (GPL570)
#   Parkinson's disease vs. Control, microarray, discovery cohort.
#
# Notes:
#   - This script does NOT normalize, log-transform, annotate probes, or
#     perform any statistical analysis. Its only job is to reliably obtain
#     RAW-AS-DEPOSITED data + metadata and confirm the files are internally
#     consistent (correct dimensions, matching sample IDs, no silent
#     corruption). All processing decisions are deferred to Script 02.
#   - Kept deliberately conservative and defensive because every downstream
#     script depends on this one being correct.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
# We use GEOquery (Bioconductor) to fetch/parse the GEO Series Matrix file.
# It returns an ExpressionSet object bundling (a) the expression matrix,
# (b) sample-level phenotype data, and (c) feature (probe) data.

required_packages <- c("GEOquery", "Biobase")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager")
    }
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
})

# ------------------------------------------------------------------------- #
# 2. Project folder structure
# ------------------------------------------------------------------------- #
# We assume the working directory is the project root: FUNDC1_PD_Project/
# If the folders don't exist yet (e.g. first run), create them so the script
# is fully reproducible on a fresh clone/checkout.

project_root <- getwd()

folders <- c(
  "01_Data",
  "02_Scripts",
  "03_Results",
  "04_Figures",
  "05_Tables",
  "06_Manuscript"
)

for (f in folders) {
  dir_path <- file.path(project_root, f)
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
    message("Created missing folder: ", dir_path)
  }
}

data_dir    <- file.path(project_root, "01_Data")
results_dir <- file.path(project_root, "03_Results")

# ------------------------------------------------------------------------- #
# 3. Download / load GSE7621
# ------------------------------------------------------------------------- #
# getGEO() first checks 'destdir' for a cached series matrix file before
# hitting the network, so re-running this script will not re-download data
# once it exists locally. This is important for reproducibility on shared
# systems with limited or no internet access.

gse_id <- "GSE7621"

message("Fetching ", gse_id, " ...")

gse_list <- tryCatch(
  {
    getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = data_dir)
  },
  error = function(e) {
    stop(
      "Failed to download/parse ", gse_id, ".\n",
      "Original error: ", conditionMessage(e), "\n",
      "Common causes: no internet access, NCBI GEO temporarily down, ",
      "or a corrupted cached file in 01_Data (delete the .soft.gz / ",
      "series_matrix.txt.gz files there and retry)."
    )
  }
)

# GEOquery returns a LIST of ExpressionSets because some GEO Series contain
# more than one platform. GSE7621 uses a single platform (GPL570), but we
# defensively handle the list structure rather than assuming length == 1.

if (length(gse_list) == 0) {
  stop("getGEO() returned an empty list for ", gse_id, ". Nothing to load.")
}

if (length(gse_list) > 1) {
  message(
    "Note: ", gse_id, " returned ", length(gse_list),
    " ExpressionSets (multiple platforms). Using the first one. ",
    "Inspect 'gse_list' manually if this is unexpected."
  )
}

eset <- gse_list[[1]]

# ------------------------------------------------------------------------- #
# 4. Extract expression matrix and phenotype data
# ------------------------------------------------------------------------- #
# exprs()    -> numeric matrix, rows = probes, columns = samples (GSM IDs)
# pData()    -> data.frame, rows = samples, columns = clinical/experimental
#               metadata as deposited by the original authors (title,
#               characteristics_ch1, source, etc.)
# fData()    -> data.frame, rows = probes, columns = platform annotation
#               (used later in Script 03, kept here for completeness)

expr_matrix <- exprs(eset)
pheno_data  <- pData(eset)
feature_data <- fData(eset)

message("Expression matrix dimensions: ",
        nrow(expr_matrix), " probes x ", ncol(expr_matrix), " samples")
message("Phenotype table dimensions: ",
        nrow(pheno_data), " samples x ", ncol(pheno_data), " variables")

# ------------------------------------------------------------------------- #
# 5. Integrity checks
# ------------------------------------------------------------------------- #
# These checks catch the most common silent failure modes when working with
# GEO data: mismatched sample order, empty matrices, unexpected platform,
# or duplicate sample IDs.

# 5a. Sample IDs must match exactly, in the same order, between the
#     expression matrix columns and the phenotype table rows.
if (!identical(colnames(expr_matrix), rownames(pheno_data))) {
  stop(
    "Sample ID mismatch between expression matrix and phenotype data.\n",
    "This must be resolved before any downstream analysis, otherwise ",
    "expression values will be attributed to the wrong samples."
  )
}

# 5b. Matrix should not be empty.
if (nrow(expr_matrix) == 0 || ncol(expr_matrix) == 0) {
  stop("Expression matrix is empty (0 probes or 0 samples). Aborting.")
}

# 5c. Check for duplicated sample IDs (would indicate a parsing problem).
if (any(duplicated(colnames(expr_matrix)))) {
  stop("Duplicate sample IDs detected in expression matrix. Aborting.")
}

# 5d. Confirm platform is GPL570, as expected for GSE7621. This is a
#     sanity check, not a hard requirement, so it warns rather than stops --
#     GEO occasionally updates platform annotations for older series.
platform_id <- unique(pheno_data$platform_id)
if (length(platform_id) != 1 || platform_id != "GPL570") {
  warning(
    "Expected platform GPL570 for ", gse_id, " but found: ",
    paste(platform_id, collapse = ", "),
    ". Verify this is the correct/expected series matrix file."
  )
}

# 5e. Quick look at group labels as deposited (PD vs Control). We do NOT
#     harmonize/relabel groups here -- that is a QC/annotation decision left
#     to Script 02 -- but we print what's available so the user can confirm
#     the disease-status column to use downstream.
message("\nAvailable phenotype columns (first 10 shown):")
print(utils::head(colnames(pheno_data), 10))

message("\nPreview of 'title' column (sample descriptions):")
print(utils::head(pheno_data$title, 10))

# Look for likely disease-status columns among the "characteristics_ch1*"
# fields, which is where GEO typically stores case/control labels.
char_cols <- grep("characteristics_ch1", colnames(pheno_data), value = TRUE)
if (length(char_cols) > 0) {
  message("\nPreview of characteristics_ch1 columns (used to identify PD vs Control):")
  print(utils::head(pheno_data[, char_cols, drop = FALSE], 10))
} else {
  warning(
    "No 'characteristics_ch1' columns found. Disease-status group labels ",
    "will need to be located manually in 'pheno_data' before Script 02/04."
  )
}

# ------------------------------------------------------------------------- #
# 6. Check for missing values in the expression matrix
# ------------------------------------------------------------------------- #
# A full NA scan here is cheap and catches corrupted downloads early.
# Detailed missing-value handling (imputation/removal strategy) is deferred
# to Script 02, per the project's QC phase.

n_na <- sum(is.na(expr_matrix))
message("\nTotal missing values in expression matrix: ", n_na)

if (n_na > 0) {
  pct_na <- round(100 * n_na / length(expr_matrix), 3)
  warning(
    "Expression matrix contains ", n_na, " missing values (",
    pct_na, "% of all values). This will be addressed in Script 02 (QC)."
  )
}

# ------------------------------------------------------------------------- #
# 7. Save clean R objects for downstream scripts
# ------------------------------------------------------------------------- #
# We save both the full ExpressionSet (for provenance / re-extraction if
# needed) and the individual components (for convenient direct loading in
# later scripts without needing to re-parse the ExpressionSet each time).

saveRDS(eset,         file = file.path(results_dir, "GSE7621_eset.rds"))
saveRDS(expr_matrix,  file = file.path(results_dir, "GSE7621_expr_matrix.rds"))
saveRDS(pheno_data,   file = file.path(results_dir, "GSE7621_pheno_data.rds"))
saveRDS(feature_data, file = file.path(results_dir, "GSE7621_feature_data.rds"))

message("\nSaved to ", results_dir, ":")
message("  - GSE7621_eset.rds          (full ExpressionSet)")
message("  - GSE7621_expr_matrix.rds   (expression matrix: probes x samples)")
message("  - GSE7621_pheno_data.rds    (sample metadata)")
message("  - GSE7621_feature_data.rds  (probe/platform annotation)")

# ------------------------------------------------------------------------- #
# 8. Session info (reproducibility log)
# ------------------------------------------------------------------------- #
# Recording package versions alongside the data is good practice for
# publication-quality, reproducible pipelines.

sessioninfo_path <- file.path(results_dir, "script01_sessionInfo.txt")
writeLines(capture.output(sessionInfo()), sessioninfo_path)
message("\nSession info written to: ", sessioninfo_path)

message("\nScript 01 complete. Review the printed phenotype preview above ",
        "to confirm which column identifies PD vs Control before proceeding ",
        "to Script 02 (Quality Control).")

