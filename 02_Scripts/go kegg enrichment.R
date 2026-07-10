################################################################################
# FUNDC1_PD_Project
# Script 08: GO + KEGG Enrichment  (gprofiler2 version)
#
# Purpose:
#   Perform Gene Ontology (Biological Process, Molecular Function, Cellular
#   Component) and KEGG pathway over-representation analysis on the set of
#   genes significantly correlated with FUNDC1 (from Script 07), to
#   characterize the biological context of FUNDC1's co-expression network.
#
# CHANGE OF TOOL: this version uses gprofiler2 instead of clusterProfiler.
#   gprofiler2 is a small, dependency-light CRAN package that queries the
#   g:Profiler web service (https://biit.cs.ut.ee/gprofiler/) directly,
#   avoiding the large local annotation database downloads (org.Hs.eg.db,
#   Biostrings, fgsea, etc.) that caused repeated installation failures.
#   g:Profiler is a well-established, peer-reviewed, widely-cited enrichment
#   tool and is an entirely acceptable, standard alternative to
#   clusterProfiler for this kind of analysis. It requires an internet
#   connection at run time (the same requirement GEO downloads already had).
#
# Inputs (from Script 07, in 05_Tables/ and 03_Results/):
#   - 07_FUNDC1_correlation_significant.csv
#   - GSE7621_FUNDC1_correlation.rds  (background/universe gene list)
#
# Outputs:
#   - 05_Tables/08_GO_BP_results.csv, 08_GO_MF_results.csv, 08_GO_CC_results.csv
#   - 05_Tables/08_KEGG_results.csv
#   - 04_Figures/08_GO_BP_dotplot.png (+ MF, CC)
#   - 04_Figures/08_KEGG_dotplot.png
#   - 03_Results/GSE7621_GO_KEGG_results.rds
#   - 07_Logs/08_GO_KEGG_sessionInfo_<timestamp>.txt
#
# Notes:
#   - The BACKGROUND/UNIVERSE for enrichment is set to all genes tested in
#     Script 07 (~21,700 genes actually measured on GPL570), not g:Profiler's
#     default whole-genome background (domain_scope = "custom"). This
#     matters: using the whole genome as background when your experiment
#     only measured ~21,700 genes can inflate enrichment significance for
#     terms simply well-represented on the array. State this explicitly in
#     the manuscript's Methods section.
#   - g:Profiler's own multiple-testing correction ("g_SCS", its default) is
#     replaced here with standard Benjamini-Hochberg FDR (correction_method
#     = "fdr") for consistency with the rest of this pipeline (limma,
#     correlation analysis), and because g_SCS is a g:Profiler-specific
#     method less familiar to most reviewers.
#   - adj.p (BH) < 0.05 is used as the enrichment significance threshold.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management
# ------------------------------------------------------------------------- #
# gprofiler2 is a lightweight CRAN package (no large downloads, no compiled
# dependencies) -- installs the same way as ggplot2/dplyr.
required_cran_packages <- c("gprofiler2", "ggplot2")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(gprofiler2)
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
# 3. Load Script 07 outputs (gene set + background universe)
# ------------------------------------------------------------------------- #
sig_corr_path   <- file.path(tables_dir, "07_FUNDC1_correlation_significant.csv")
full_corr_path  <- file.path(results_dir, "GSE7621_FUNDC1_correlation.rds")

missing_files <- Filter(Negate(file.exists), c(sig_corr_path, full_corr_path))
if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n  ", paste(missing_files, collapse = "\n  "),
    "\nEnsure Script 07 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

sig_corr_df  <- read.csv(sig_corr_path, stringsAsFactors = FALSE)
full_corr_df <- readRDS(full_corr_path)

gene_set <- unique(sig_corr_df$Gene)
universe <- unique(c(full_corr_df$Gene, "FUNDC1"))

message("FUNDC1-correlated gene set for enrichment: ", length(gene_set), " genes")
message("Background universe (all genes tested in Script 07): ", length(universe), " genes")

if (length(gene_set) < 10) {
  warning(
    "Gene set has fewer than 10 genes -- GO/KEGG enrichment results with ",
    "such a small input set should be interpreted very cautiously and may ",
    "yield few or no significant terms."
  )
}

# ------------------------------------------------------------------------- #
# 4. Run g:Profiler enrichment (GO:BP, GO:MF, GO:CC, KEGG)
# ------------------------------------------------------------------------- #
message("\nQuerying g:Profiler (requires internet connection)...")

gost_result <- tryCatch(
  gost(
    query           = gene_set,
    organism        = "hsapiens",
    ordered_query   = FALSE,
    significant     = FALSE,        # keep all terms; we filter by adj.p ourselves
    exclude_iea     = FALSE,
    correction_method = "fdr",      # standard BH FDR, consistent with rest of pipeline
    domain_scope    = "custom",     # restrict background to our measured gene universe
    custom_bg       = universe,
    sources         = c("GO:BP", "GO:MF", "GO:CC", "KEGG"),
    evcodes         = TRUE          # include the actual overlapping gene symbols
  ),
  error = function(e) {
    stop(
      "g:Profiler query failed: ", conditionMessage(e), "\n",
      "This usually means no internet connection is available, or the ",
      "g:Profiler service (https://biit.cs.ut.ee/gprofiler/) is temporarily ",
      "down. Check your connection and retry; if the problem persists, try ",
      "again in a few minutes."
    )
  }
)

if (is.null(gost_result) || is.null(gost_result$result) || nrow(gost_result$result) == 0) {
  stop("g:Profiler returned no results at all -- check that 'gene_set' contains ",
       "valid, current HGNC gene symbols.")
}

result_df <- gost_result$result

# gprofiler2 returns list-columns (e.g. 'parents', 'intersection') that don't
# write to CSV cleanly -- flatten them to comma-separated strings.
result_df$parents <- sapply(result_df$parents, function(x) paste(x, collapse = ","))

message("g:Profiler returned ", nrow(result_df), " total terms across all sources.")

# ------------------------------------------------------------------------- #
# 5. Split results by source and save tables
# ------------------------------------------------------------------------- #
split_and_save <- function(df, source_code, filename, label) {
  sub_df <- df[df$source == source_code, ]
  sub_df <- sub_df[order(sub_df$p_value), ]
  n_sig <- sum(sub_df$p_value < 0.05)
  message("  ", label, ": ", nrow(sub_df), " terms tested, ",
          n_sig, " significant (adj.p < 0.05)")
  write.csv(sub_df, file.path(tables_dir, filename), row.names = FALSE)
  sub_df
}

go_bp_df <- split_and_save(result_df, "GO:BP", "08_GO_BP_results.csv", "GO Biological Process")
go_mf_df <- split_and_save(result_df, "GO:MF", "08_GO_MF_results.csv", "GO Molecular Function")
go_cc_df <- split_and_save(result_df, "GO:CC", "08_GO_CC_results.csv", "GO Cellular Component")
kegg_df  <- split_and_save(result_df, "KEGG",  "08_KEGG_results.csv",  "KEGG pathways")

# Note: in gprofiler2's output, the adjusted p-value IS the 'p_value' column
# when correction_method = "fdr" is specified (gprofiler2 overwrites p_value
# with the corrected value; the raw/uncorrected p-value is not separately
# retained in the standard output). This is stated explicitly here to avoid
# any ambiguity when reading the saved CSVs.
message("\nNote: the 'p_value' column in all saved tables is already ",
        "BH-FDR-adjusted (correction_method = 'fdr' was used), i.e. it is ",
        "equivalent to 'adj.P.Val' elsewhere in this pipeline.")

# ------------------------------------------------------------------------- #
# 6. Dotplots (top 15 terms by adjusted p-value, if any are significant)
# ------------------------------------------------------------------------- #
make_dotplot <- function(df, title_text, filename) {
  sig_df <- df[df$p_value < 0.05, ]
  if (nrow(sig_df) == 0) {
    message("No significant terms for '", title_text, "' -- skipping dotplot.")
    return(invisible(NULL))
  }
  plot_df <- head(sig_df[order(sig_df$p_value), ], 15)
  plot_df$term_name <- factor(plot_df$term_name, levels = rev(plot_df$term_name))
  
  p <- ggplot(plot_df, aes(x = -log10(p_value), y = term_name)) +
    geom_point(aes(size = intersection_size, color = -log10(p_value))) +
    scale_color_gradient(low = "#457B9D", high = "#E76F51", name = expression(-log[10]~"(adj.p)")) +
    labs(
      title = title_text,
      x = expression(-log[10]~"(adjusted p-value)"),
      y = NULL,
      size = "Gene count"
    ) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"))
  
  ggsave(file.path(figures_dir, filename), p, width = 8.5, height = 7, dpi = 300)
}

make_dotplot(go_bp_df, "GO Biological Process: FUNDC1-Correlated Genes", "08_GO_BP_dotplot.png")
make_dotplot(go_mf_df, "GO Molecular Function: FUNDC1-Correlated Genes", "08_GO_MF_dotplot.png")
make_dotplot(go_cc_df, "GO Cellular Component: FUNDC1-Correlated Genes", "08_GO_CC_dotplot.png")
make_dotplot(kegg_df,  "KEGG Pathway Enrichment: FUNDC1-Correlated Genes", "08_KEGG_dotplot.png")

# ------------------------------------------------------------------------- #
# 7. Highlight any mitophagy/autophagy/mitochondria-related terms
# ------------------------------------------------------------------------- #
keyword_pattern <- "mitophagy|autophagy|mitochondri|oxidative phosphorylation"

flag_matches <- function(df, source_name) {
  sig <- df[df$p_value < 0.05, ]
  if (nrow(sig) == 0) return(NULL)
  matches <- sig[grepl(keyword_pattern, sig$term_name, ignore.case = TRUE), ]
  if (nrow(matches) > 0) {
    matches$Source <- source_name
    return(matches[, c("Source", "term_id", "term_name", "p_value", "intersection_size")])
  }
  NULL
}

mito_related <- do.call(rbind, list(
  flag_matches(go_bp_df, "GO_BP"),
  flag_matches(go_mf_df, "GO_MF"),
  flag_matches(go_cc_df, "GO_CC"),
  flag_matches(kegg_df,  "KEGG")
))

if (!is.null(mito_related) && nrow(mito_related) > 0) {
  message("\nMitophagy/autophagy/mitochondria-related significant terms found:")
  print(mito_related)
  write.csv(mito_related, file.path(tables_dir, "08_mitophagy_related_terms.csv"),
            row.names = FALSE)
} else {
  message("\nNo significant terms directly matched mitophagy/autophagy/",
          "mitochondria keywords. Review the full GO/KEGG tables manually -- ",
          "biologically relevant terms may be phrased differently.")
}

# ------------------------------------------------------------------------- #
# 8. Save all results
# ------------------------------------------------------------------------- #
go_kegg_results <- list(
  full_result = result_df,
  GO_BP = go_bp_df, GO_MF = go_mf_df, GO_CC = go_cc_df, KEGG = kegg_df,
  query_metadata = gost_result$meta
)
saveRDS(go_kegg_results, file.path(results_dir, "GSE7621_GO_KEGG_results.rds"))

message("\nSaved to ", results_dir, ": GSE7621_GO_KEGG_results.rds")
message("Saved to ", tables_dir, ": 08_GO_BP/MF/CC_results.csv, 08_KEGG_results.csv")
message("Saved to ", figures_dir, ": GO/KEGG dotplots (where significant terms exist)")

# ------------------------------------------------------------------------- #
# 9. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("08_GO_KEGG_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 08 (GO + KEGG Enrichment, gprofiler2) complete. ===")
message("Review 08_mitophagy_related_terms.csv (if produced) and the full ",
        "GO/KEGG tables before proceeding to Script 09.")
message("\nIMPORTANT for your Methods section: state that GO/KEGG enrichment ",
        "was performed using g:Profiler (gprofiler2 R package; Kolberg et al., ",
        "Nucleic Acids Research 2023) rather than clusterProfiler, with a ",
        "custom background restricted to genes measured on GPL570 and BH-FDR ",
        "correction.")
