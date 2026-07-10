################################################################################
# FUNDC1_PD_Project
# Script 09: GSEA (Gene Set Enrichment Analysis)
#
# Purpose:
#   Run GSEA on the FULL ranked gene list from the Script 04 limma DE
#   analysis (PD vs Control), using MSigDB Hallmark and KEGG gene sets, to
#   identify pathways associated with the overall PD transcriptomic
#   signature -- complementing Script 08's over-representation analysis
#   (which only tested the smaller FUNDC1-correlated gene subset).
#
#   A custom, literature-curated "mitophagy core" gene set is also tested
#   directly, since it may not correspond to any single MSigDB pathway.
#
# Tool choice: fgsea + msigdbr (NOT clusterProfiler)
#   fgsea is the actual GSEA computational engine that clusterProfiler's
#   GSEA functions call internally -- using it directly is not a lesser
#   method, just a lighter-weight path to the same algorithm. msigdbr
#   provides MSigDB gene sets as a plain data frame (gene symbols directly,
#   no Entrez/org.Hs.eg.db mapping step required), avoiding the annotation
#   database installation issues encountered with clusterProfiler.
#
# Inputs (from Script 04, in 03_Results/):
#   - GSE7621_DEG_table.rds  (full ranked gene list, all ~21,700 genes)
#
# Outputs:
#   - 05_Tables/09_GSEA_Hallmark_results.csv
#   - 05_Tables/09_GSEA_KEGG_results.csv
#   - 05_Tables/09_GSEA_mitophagy_custom_geneset.csv
#   - 04_Figures/09_GSEA_Hallmark_NES_barplot.png
#   - 04_Figures/09_GSEA_KEGG_NES_barplot.png
#   - 04_Figures/09_GSEA_mitophagy_enrichment_plot.png
#   - 03_Results/GSE7621_GSEA_results.rds
#   - 07_Logs/09_GSEA_sessionInfo_<timestamp>.txt
#
# Notes:
#   - Genes are ranked by the limma MODERATED T-STATISTIC (not logFC alone),
#     which is standard practice for limma -> GSEA pipelines: it accounts
#     for both effect size and variance, giving a more statistically sound
#     ranking than fold-change alone.
#   - fgsea's default is the more accurate (and slower) exact/adaptive
#     multi-level p-value estimation; nPermSimple is set to a reasonable
#     value for stable results without excessive runtime.
#   - Significance threshold: adj.p (BH, fgsea's default) < 0.05, consistent
#     with the rest of the pipeline.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management (robust install, learned from Script 08's issues)
# ------------------------------------------------------------------------- #
options(timeout = 1200)
if (.Platform$OS.type == "windows") {
  options(download.file.method = "wininet")
}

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
    stop(
      "Failed to install/load '", pkg, "' after ", max_attempts, " attempts.\n",
      "Try in your console:\n  remove.packages('", pkg, "')\n  ",
      if (bioc) paste0("BiocManager::install('", pkg, "', force = TRUE)")
      else paste0("install.packages('", pkg, "')"),
      "\nIf downloads keep failing partway through, this usually means a ",
      "network/firewall issue interrupting large transfers."
    )
  }
  invisible(TRUE)
}

message("Checking/installing required packages...")
install_and_verify("fgsea", bioc = TRUE)
install_and_verify("msigdbr", bioc = FALSE)
install_and_verify("ggplot2", bioc = FALSE)
install_and_verify("dplyr", bioc = FALSE)

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(ggplot2)
  library(dplyr)
})

message("All required packages installed and loaded successfully.")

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
# 3. Load Script 04 DEG table and build ranked gene list
# ------------------------------------------------------------------------- #
deg_path <- file.path(results_dir, "GSE7621_DEG_table.rds")

if (!file.exists(deg_path)) {
  stop(
    "Missing required input file: ", deg_path, "\n",
    "Ensure Script 04 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

deg_table <- readRDS(deg_path)

# Rank by moderated t-statistic (standard for limma -> GSEA), positive =
# higher in PD, negative = higher in Control (matching Script 04's contrast
# direction: PD - Control).
ranked_genes <- deg_table$t
names(ranked_genes) <- deg_table$Gene
ranked_genes <- sort(ranked_genes, decreasing = TRUE)

message("Ranked gene list built: ", length(ranked_genes), " genes ",
        "(ranked by limma moderated t-statistic, PD vs Control).")

fundc1_rank <- which(names(ranked_genes) == "FUNDC1")
fundc1_percentile <- round(100 * fundc1_rank / length(ranked_genes), 1)
message("FUNDC1 rank position: ", fundc1_rank, " / ", length(ranked_genes),
        " (", fundc1_percentile, " percentile from the 'up in PD' end)")

# ------------------------------------------------------------------------- #
# 4. Retrieve MSigDB Hallmark and KEGG gene sets via msigdbr
# ------------------------------------------------------------------------- #
message("\nRetrieving MSigDB gene sets via msigdbr...")

hallmark_df <- msigdbr(species = "Homo sapiens", category = "H")
kegg_df     <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG_LEGACY")

# msigdbr's KEGG_LEGACY subcategory name changed across package versions; if
# empty, fall back to the current KEGG subcategory name.
if (nrow(kegg_df) == 0) {
  kegg_df <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
}
if (nrow(kegg_df) == 0) {
  warning(
    "No KEGG gene sets retrieved from msigdbr under either subcategory name. ",
    "Check available categories with: msigdbr_collections(). KEGG GSEA will ",
    "be skipped; Hallmark GSEA will still run."
  )
}

# Convert to fgsea's expected format: a named list of gene symbol vectors.
hallmark_list <- split(hallmark_df$gene_symbol, hallmark_df$gs_name)
kegg_list     <- if (nrow(kegg_df) > 0) split(kegg_df$gene_symbol, kegg_df$gs_name) else NULL

message("Hallmark gene sets retrieved: ", length(hallmark_list))
if (!is.null(kegg_list)) message("KEGG gene sets retrieved: ", length(kegg_list))

# ------------------------------------------------------------------------- #
# 5. Custom literature-curated "core mitophagy" gene set
# ------------------------------------------------------------------------- #
# Since FUNDC1 is a specific mitophagy receptor and no single MSigDB pathway
# may precisely capture "core mitophagy machinery," we test a small,
# explicitly-listed custom gene set directly. This list is NOT exhaustive --
# it should be described and cited in the manuscript's Methods (e.g. drawn
# from reviews of PINK1/Parkin-dependent and receptor-mediated mitophagy).
mitophagy_core_genes <- c(
  "FUNDC1", "PINK1", "PRKN", "BNIP3", "BNIP3L", "OPTN", "NDP52", "CALCOCO2",
  "ULK1", "ATG5", "ATG7", "ATG12", "MAP1LC3A", "MAP1LC3B", "SQSTM1",
  "TBK1", "VDAC1", "MFN1", "MFN2", "TOMM20", "TOMM7", "USP30"
)

custom_gene_sets <- list("Custom_Core_Mitophagy_Genes" = mitophagy_core_genes)

n_present <- sum(mitophagy_core_genes %in% names(ranked_genes))
message("\nCustom mitophagy gene set: ", n_present, " / ",
        length(mitophagy_core_genes), " genes present in the ranked list.")

# ------------------------------------------------------------------------- #
# 6. Run fgsea for each gene set collection
# ------------------------------------------------------------------------- #
run_fgsea_safe <- function(pathways, stats, label) {
  if (is.null(pathways) || length(pathways) == 0) {
    message("Skipping ", label, " (no gene sets available).")
    return(NULL)
  }
  message("\nRunning fgsea: ", label, " (", length(pathways), " gene sets)...")
  set.seed(42)  # reproducibility for fgsea's stochastic p-value estimation
  res <- fgsea(pathways = pathways, stats = stats, minSize = 10, maxSize = 500, eps = 0)
  res <- res[order(res$padj), ]
  n_sig <- sum(res$padj < 0.05, na.rm = TRUE)
  message("  ", label, ": ", nrow(res), " gene sets tested, ",
          n_sig, " significant (adj.p < 0.05)")
  res
}

hallmark_res <- run_fgsea_safe(hallmark_list, ranked_genes, "Hallmark")
kegg_res     <- run_fgsea_safe(kegg_list, ranked_genes, "KEGG")
mitophagy_res <- run_fgsea_safe(custom_gene_sets, ranked_genes, "Custom Core Mitophagy")

# ------------------------------------------------------------------------- #
# 7. Save result tables (flatten leadingEdge list-column for CSV export)
# ------------------------------------------------------------------------- #
save_fgsea_csv <- function(res, filename) {
  if (is.null(res)) return(invisible(NULL))
  out <- as.data.frame(res)
  out$leadingEdge <- sapply(res$leadingEdge, function(x) paste(x, collapse = ","))
  write.csv(out, file.path(tables_dir, filename), row.names = FALSE)
}

save_fgsea_csv(hallmark_res, "09_GSEA_Hallmark_results.csv")
save_fgsea_csv(kegg_res, "09_GSEA_KEGG_results.csv")
save_fgsea_csv(mitophagy_res, "09_GSEA_mitophagy_custom_geneset.csv")

if (!is.null(mitophagy_res)) {
  message("\n=== Custom Core Mitophagy gene set GSEA result ===")
  print(mitophagy_res[, c("pathway", "NES", "pval", "padj", "size")])
}

# ------------------------------------------------------------------------- #
# 8. NES barplots for top significant Hallmark/KEGG gene sets
# ------------------------------------------------------------------------- #
make_nes_barplot <- function(res, title_text, filename) {
  if (is.null(res)) return(invisible(NULL))
  sig_res <- res[!is.na(res$padj) & res$padj < 0.05, ]
  if (nrow(sig_res) == 0) {
    message("No significant gene sets for '", title_text, "' -- skipping barplot.")
    return(invisible(NULL))
  }
  plot_df <- sig_res %>%
    arrange(desc(abs(NES))) %>%
    head(20) %>%
    mutate(pathway_clean = gsub("_", " ", pathway))
  plot_df$pathway_clean <- factor(plot_df$pathway_clean,
                                  levels = plot_df$pathway_clean[order(plot_df$NES)])
  
  p <- ggplot(plot_df, aes(x = NES, y = pathway_clean, fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#E76F51", `FALSE` = "#457B9D"),
                      labels = c(`TRUE` = "Up in PD", `FALSE` = "Up in Control"),
                      name = NULL) +
    labs(
      title = title_text,
      x = "Normalized Enrichment Score (NES)",
      y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold"))
  
  ggsave(file.path(figures_dir, filename), p, width = 9, height = 7, dpi = 300)
}

make_nes_barplot(hallmark_res, "GSEA: MSigDB Hallmark Gene Sets (PD vs Control)",
                 "09_GSEA_Hallmark_NES_barplot.png")
make_nes_barplot(kegg_res, "GSEA: KEGG Gene Sets (PD vs Control)",
                 "09_GSEA_KEGG_NES_barplot.png")

# ------------------------------------------------------------------------- #
# 9. Classic GSEA enrichment plot for the custom mitophagy gene set
# ------------------------------------------------------------------------- #
if (!is.null(mitophagy_res) && "Custom_Core_Mitophagy_Genes" %in% names(custom_gene_sets)) {
  mito_plot <- plotEnrichment(custom_gene_sets[["Custom_Core_Mitophagy_Genes"]], ranked_genes) +
    ggtitle(paste0(
      "GSEA Enrichment: Core Mitophagy Gene Set (PD vs Control)\n",
      "NES = ", round(mitophagy_res$NES[mitophagy_res$pathway == "Custom_Core_Mitophagy_Genes"], 3),
      ", adj.p = ", signif(mitophagy_res$padj[mitophagy_res$pathway == "Custom_Core_Mitophagy_Genes"], 3)
    )) +
    theme(plot.title = element_text(face = "bold", size = 10))
  
  ggsave(file.path(figures_dir, "09_GSEA_mitophagy_enrichment_plot.png"), mito_plot,
         width = 7, height = 5, dpi = 300)
}

# ------------------------------------------------------------------------- #
# 10. Save all GSEA results
# ------------------------------------------------------------------------- #
gsea_results <- list(
  ranked_genes = ranked_genes,
  Hallmark = hallmark_res,
  KEGG = kegg_res,
  Custom_Mitophagy = mitophagy_res
)
saveRDS(gsea_results, file.path(results_dir, "GSE7621_GSEA_results.rds"))

message("\nSaved to ", results_dir, ": GSE7621_GSEA_results.rds")
message("Saved to ", tables_dir, ": 09_GSEA_Hallmark_results.csv, ",
        "09_GSEA_KEGG_results.csv, 09_GSEA_mitophagy_custom_geneset.csv")
message("Saved to ", figures_dir, ": NES barplots + mitophagy enrichment plot ",
        "(where applicable)")

# ------------------------------------------------------------------------- #
# 11. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("09_GSEA_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 09 (GSEA) complete. ===")
message("Pay special attention to the Custom Core Mitophagy gene set result ",
        "and FUNDC1's individual rank position printed above -- these are ",
        "directly relevant to your primary research question.")
message("\nMethods note: GSEA was performed using fgsea (Korotkevich et al., ",
        "2021) with MSigDB Hallmark and KEGG gene sets (msigdbr R package), ",
        "ranking genes by the limma moderated t-statistic from the PD vs ",
        "Control contrast.")
