#!/usr/bin/env Rscript

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)

cran <- c(
  "shiny", "shinydashboard", "shinyjs", "shinyWidgets", "shinycssloaders",
  "DT", "ggplot2", "Matrix", "Seurat", "SeuratObject", "data.table",
  "magick", "tiff", "png", "jpeg", "sf", "arrow", "zip", "svglite",
  "ragg", "FNN", "igraph", "filelock", "ggnewscale", "later", "statmod",
  "jsonlite", "httr", "BiocManager", "plotly", "patchwork", "base64enc",
  "hdf5r", "R.utils", "RhpcBLASctl", "msigdbr", "callr", "curl", "xml2", "digest", "ggrepel"
)
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

bioc <- c("clusterProfiler", "org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi", "edgeR",
          "SingleR", "celldex")
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

# Fetch both default SingleR references during setup. This one-time online step
# leaves the ExperimentHub resources in celldex's local cache for later offline
# browser sessions.
if (all(vapply(c("SingleR", "celldex"), requireNamespace, logical(1), quietly = TRUE))) {
  for (getter in c("MouseRNAseqData", "ImmGenData",
                   "HumanPrimaryCellAtlasData", "BlueprintEncodeData")) {
    tryCatch(get(getter, asNamespace("celldex"))(),
             error = function(e) warning("Could not pre-cache ", getter, ": ", conditionMessage(e)))
  }
}

all <- c(cran, bioc)
status <- data.frame(
  package = all,
  installed = vapply(all, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(all, function(p) if (requireNamespace(p, quietly = TRUE))
    as.character(packageVersion(p)) else NA_character_, character(1))
)
print(status, row.names = FALSE)
if (!all(status$installed)) quit(status = 1)
args <- commandArgs(trailingOnly = TRUE)
if (any(c("--with-monocle3", "--with-cellchat", "--with-advanced") %in% args) &&
    !requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
# Trajectory and Pseudotime Analysis (Monocle 3)
if (any(c("--with-monocle3", "--with-advanced") %in% args) &&
    !requireNamespace("monocle3", quietly = TRUE)) {
  BiocManager::install(c("BiocGenerics", "DelayedArray", "DelayedMatrixStats", "limma", "lme4",
    "S4Vectors", "SingleCellExperiment", "SummarizedExperiment", "batchelor", "HDF5Array",
    "terra", "ggrastr"), ask = FALSE, update = FALSE)
  remotes::install_github("cole-trapnell-lab/monocle3", upgrade = "never")
}
# Cell-Cell Communication (CellChat 2 with spatial support)
if (any(c("--with-cellchat", "--with-advanced") %in% args) &&
    !requireNamespace("CellChat", quietly = TRUE)) {
  install.packages(setdiff(c("NMF", "circlize", "ggalluvial", "ggnetwork", "ggpubr", "sna",
    "future.apply", "collapse", "RANN"), rownames(installed.packages())))
  BiocManager::install(c("ComplexHeatmap", "BiocNeighbors"), ask = FALSE, update = FALSE)
  remotes::install_github("jinworks/CellChat", upgrade = "never")
  # optional, faster Wilcoxon tests in CellChat
  tryCatch(remotes::install_github("immunogenomics/presto", upgrade = "never"),
           error = function(e) message("presto (optional) was not installed: ", conditionMessage(e)))
}
if (!requireNamespace("monocle3", quietly = TRUE))
  message("Monocle3 is optional; rerun this installer with --with-monocle3 for Trajectory and Pseudotime Analysis.")
if (!requireNamespace("CellChat", quietly = TRUE))
  message("CellChat is optional; rerun this installer with --with-cellchat for Cell-Cell Communication.")
