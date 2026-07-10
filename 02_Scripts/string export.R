################################################################################
# FUNDC1_PD_Project
# Script 10: STRING Export (Protein-Protein Interaction Network)
#
# Purpose:
#   Query the STRING database's REST API for protein-protein interactions
#   among FUNDC1 and its top correlated genes, identify FUNDC1's direct
#   interaction partners specifically, and export a Cytoscape-compatible
#   network file plus a static preview image.
#
# Tool choice: STRING REST API via httr/jsonlite (NOT the STRINGdb
#   Bioconductor package)
#   The STRINGdb Bioconductor package requires downloading and caching a
#   full local copy of STRING's interaction database (hundreds of MB) and
#   several Bioconductor dependencies -- the same category of large-download
#   issue encountered in Script 08. STRING's public REST API
#   (https://string-db.org/help/api/) provides the identical underlying
#   data (network edges, confidence scores, functional partners) via simple
#   HTTP requests, using only lightweight, dependency-free CRAN packages.
#   This is a standard, documented, and commonly-cited way to programmatically
#   access STRING data.
#
# Inputs (from Scripts 03/07, in 03_Results/ and 05_Tables/):
#   - 07_FUNDC1_correlation_significant.csv
#
# Outputs:
#   - 05_Tables/10_STRING_network_edges.csv       (full network, Cytoscape-ready)
#   - 05_Tables/10_STRING_FUNDC1_direct_partners.csv
#   - 04_Figures/10_STRING_network_preview.png    (static STRING-rendered image)
#   - 03_Results/GSE7621_STRING_network.rds
#   - 07_Logs/10_STRING_Export_sessionInfo_<timestamp>.txt
#
# Notes:
#   - STRING queries are limited to a manageable gene set (top correlated
#     genes by |Spearman r|, default top 100) plus FUNDC1 itself, rather
#     than the full ~2,100-gene correlated set. This is a practical
#     necessity (STRING's API and Cytoscape visualization both become
#     unwieldy/uninterpretable beyond a few hundred nodes) and a common
#     convention in published PPI network figures -- state this restriction
#     explicitly in the manuscript's Methods.
#   - Default STRING confidence threshold: 0.4 (medium confidence), STRING's
#     own standard default, applied via the API's required_score parameter.
#   - The exported edge CSV uses the format Cytoscape's "Import Network From
#     File" expects: source node, target node, edge attributes (combined
#     score, etc.) as separate columns.
################################################################################

# ------------------------------------------------------------------------- #
# 1. Package management (lightweight CRAN packages only)
# ------------------------------------------------------------------------- #
required_cran_packages <- c("httr", "jsonlite", "ggplot2", "png")

for (pkg in required_cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(httr)
  library(jsonlite)
  library(ggplot2)
  library(png)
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
# 3. Load Script 07 output and select the gene set to submit to STRING
# ------------------------------------------------------------------------- #
sig_corr_path <- file.path(tables_dir, "07_FUNDC1_correlation_significant.csv")

if (!file.exists(sig_corr_path)) {
  stop(
    "Missing required input file: ", sig_corr_path, "\n",
    "Ensure Script 07 completed successfully, and that the working ",
    "directory is the project root (currently: ", project_root, ")."
  )
}

sig_corr_df <- read.csv(sig_corr_path, stringsAsFactors = FALSE)

TOP_N_GENES <- 100  # practical cap for network size/interpretability

top_genes_df <- sig_corr_df[order(-abs(sig_corr_df$Spearman_r)), ]
top_genes_df <- head(top_genes_df, TOP_N_GENES)

network_genes <- unique(c("FUNDC1", top_genes_df$Gene))

message("Genes submitted to STRING network query: ", length(network_genes),
        " (FUNDC1 + top ", TOP_N_GENES, " correlated genes by |r|)")

# ------------------------------------------------------------------------- #
# 4. Query STRING API: map gene symbols to STRING identifiers
# ------------------------------------------------------------------------- #
# STRING requires an initial ID-mapping step for reliable results (gene
# symbols can be ambiguous across species/aliases).

STRING_SPECIES <- 9606  # NCBI taxonomy ID for Homo sapiens
STRING_API_BASE <- "https://string-db.org/api"

message("\nMapping gene symbols to STRING identifiers...")

map_response <- tryCatch(
  POST(
    url = paste0(STRING_API_BASE, "/tsv/get_string_ids"),
    body = list(
      identifiers = paste(network_genes, collapse = "\r"),
      species = STRING_SPECIES,
      limit = 1,
      echo_query = 1
    ),
    encode = "form"
  ),
  error = function(e) {
    stop(
      "Failed to connect to the STRING API: ", conditionMessage(e), "\n",
      "Check your internet connection. If the problem persists, STRING's ",
      "servers (https://string-db.org) may be temporarily unavailable -- ",
      "try again later."
    )
  }
)

if (status_code(map_response) != 200) {
  stop("STRING ID-mapping request failed with HTTP status ", status_code(map_response),
       ". Response: ", content(map_response, "text", encoding = "UTF-8"))
}

id_map_df <- read.delim(text = content(map_response, "text", encoding = "UTF-8"),
                        stringsAsFactors = FALSE)

n_mapped <- nrow(id_map_df)
n_unmapped <- length(network_genes) - length(unique(id_map_df$queryItem))
message("Mapped ", length(unique(id_map_df$queryItem)), " / ", length(network_genes),
        " genes to STRING identifiers (", n_unmapped, " unmapped, excluded from network).")

if (nrow(id_map_df) == 0) {
  stop("STRING returned no mapped identifiers at all -- check gene symbols and ",
       "internet connectivity.")
}

string_ids <- unique(id_map_df$stringId)

# ------------------------------------------------------------------------- #
# 5. Query STRING API: retrieve the interaction network
# ------------------------------------------------------------------------- #
STRING_CONFIDENCE_THRESHOLD <- 400  # STRING's default "medium confidence" (0.4 * 1000)

message("\nRetrieving STRING interaction network (confidence >= 0.4)...")

network_response <- tryCatch(
  POST(
    url = paste0(STRING_API_BASE, "/tsv/network"),
    body = list(
      identifiers = paste(string_ids, collapse = "%0d"),
      species = STRING_SPECIES,
      required_score = STRING_CONFIDENCE_THRESHOLD
    ),
    encode = "form"
  ),
  error = function(e) stop("STRING network request failed: ", conditionMessage(e))
)

if (status_code(network_response) != 200) {
  stop("STRING network request failed with HTTP status ", status_code(network_response))
}

network_edges_raw <- content(network_response, "text", encoding = "UTF-8")

if (nchar(trimws(network_edges_raw)) == 0) {
  stop("STRING returned an empty network -- no interactions found at the ",
       "current confidence threshold (0.4) among the submitted genes.")
}

network_edges <- read.delim(text = network_edges_raw, stringsAsFactors = FALSE)

message("Network retrieved: ", nrow(network_edges), " edges among ",
        length(unique(c(network_edges$preferredName_A, network_edges$preferredName_B))),
        " nodes.")

# ------------------------------------------------------------------------- #
# 6. Save Cytoscape-ready edge table
# ------------------------------------------------------------------------- #
# Cytoscape's "Import Network From File" expects a simple table with source/
# target columns plus edge attributes; we keep gene symbols (not STRING IDs)
# as source/target for direct readability in Cytoscape.

cytoscape_edges <- data.frame(
  Source = network_edges$preferredName_A,
  Target = network_edges$preferredName_B,
  Combined_Score = network_edges$score,
  Experimental_Score = network_edges$escore,
  Database_Score = network_edges$dscore,
  Textmining_Score = network_edges$tscore,
  stringsAsFactors = FALSE
)

write.csv(cytoscape_edges, file.path(tables_dir, "10_STRING_network_edges.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------- #
# 7. Identify FUNDC1's DIRECT interaction partners specifically
# ------------------------------------------------------------------------- #
fundc1_direct <- cytoscape_edges[
  cytoscape_edges$Source == "FUNDC1" | cytoscape_edges$Target == "FUNDC1",
]

if (nrow(fundc1_direct) > 0) {
  fundc1_direct$Partner <- ifelse(fundc1_direct$Source == "FUNDC1",
                                  fundc1_direct$Target, fundc1_direct$Source)
  fundc1_direct <- fundc1_direct[order(-fundc1_direct$Combined_Score), ]
  
  message("\n=== FUNDC1 direct interaction partners (within this gene set) ===")
  print(fundc1_direct[, c("Partner", "Combined_Score")])
  
  write.csv(fundc1_direct, file.path(tables_dir, "10_STRING_FUNDC1_direct_partners.csv"),
            row.names = FALSE)
} else {
  message("\nNo direct FUNDC1 interactions found within this gene set at the ",
          "current confidence threshold. This does not mean FUNDC1 has no ",
          "known interactors overall -- it means none of the top ", TOP_N_GENES,
          " correlated genes tested here are annotated as direct STRING ",
          "partners of FUNDC1. Consider a dedicated query of FUNDC1's full ",
          "STRING interaction partner list (all partners genome-wide, not ",
          "restricted to this correlated gene set) as a follow-up if needed.")
}

# ------------------------------------------------------------------------- #
# 8. Retrieve a static STRING network preview image
# ------------------------------------------------------------------------- #
message("\nRetrieving STRING static network preview image...")

image_response <- tryCatch(
  GET(
    url = paste0(STRING_API_BASE, "/image/network"),
    query = list(
      identifiers = paste(string_ids, collapse = "%0d"),
      species = STRING_SPECIES,
      required_score = STRING_CONFIDENCE_THRESHOLD,
      network_flavor = "confidence"
    )
  ),
  error = function(e) NULL
)

if (!is.null(image_response) && status_code(image_response) == 200) {
  writeBin(content(image_response, "raw"),
           file.path(figures_dir, "10_STRING_network_preview.png"))
  message("STRING preview image saved.")
} else {
  message("Could not retrieve STRING preview image (non-fatal -- the edge ",
          "table above is what matters for Cytoscape import). You can also ",
          "generate a nicer figure directly by pasting 'network_genes' into ",
          "https://string-db.org and exporting from there.")
}

# ------------------------------------------------------------------------- #
# 9. Save results object
# ------------------------------------------------------------------------- #
string_results <- list(
  network_genes_submitted = network_genes,
  id_mapping = id_map_df,
  network_edges = cytoscape_edges,
  fundc1_direct_partners = if (exists("fundc1_direct")) fundc1_direct else NULL,
  confidence_threshold = STRING_CONFIDENCE_THRESHOLD / 1000
)
saveRDS(string_results, file.path(results_dir, "GSE7621_STRING_network.rds"))

message("\nSaved to ", results_dir, ": GSE7621_STRING_network.rds")
message("Saved to ", tables_dir, ": 10_STRING_network_edges.csv",
        if (nrow(fundc1_direct) > 0) ", 10_STRING_FUNDC1_direct_partners.csv" else "")
message("Saved to ", figures_dir, ": 10_STRING_network_preview.png (if retrieved)")

# ------------------------------------------------------------------------- #
# 10. Cytoscape import instructions (printed for convenience)
# ------------------------------------------------------------------------- #
message("\n=== To open this network in Cytoscape ===")
message("1. Open Cytoscape (download from https://cytoscape.org if needed)")
message("2. File > Import > Network From File...")
message("3. Select: ", file.path(tables_dir, "10_STRING_network_edges.csv"))
message("4. Set 'Source' as Source Node, 'Target' as Target Node, ",
        "'Combined_Score' as an Edge Attribute")
message("5. Apply a layout (e.g. Layout > Prefuse Force Directed Layout)")

# ------------------------------------------------------------------------- #
# 11. Session info log
# ------------------------------------------------------------------------- #
log_file <- file.path(log_dir, paste0("10_STRING_Export_sessionInfo_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
writeLines(capture.output(sessionInfo()), con = log_file)
message("\nSession info logged to: ", log_file)

message("\n=== Script 10 (STRING Export) complete. ===")
message("Review FUNDC1's direct partners above before proceeding to ",
        "Script 11 (Validation on GSE20292).")
