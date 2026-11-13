# XeniumFlow global configuration -------------------------------------------------

# Required and optional R packages are checked first; missing ones are
# installed automatically (R/davis_packages.R). Set DAVIS_SKIP_DEPCHECK=1 (or
# XSDAVIS_SKIP_DEPCHECK=1) to skip the check, e.g. on a locked-down server.
source(file.path("R", "davis_packages.R"), local = FALSE)
XS_PACKAGES_CORE <- c(
  shiny = "CRAN", shinydashboard = "CRAN", shinyjs = "CRAN", shinyWidgets = "CRAN",
  shinycssloaders = "CRAN", DT = "CRAN", ggplot2 = "CRAN", Matrix = "CRAN", Seurat = "CRAN",
  SeuratObject = "CRAN", data.table = "CRAN", magick = "CRAN", tiff = "CRAN", png = "CRAN",
  jpeg = "CRAN", sf = "CRAN", arrow = "CRAN", zip = "CRAN", svglite = "CRAN", ragg = "CRAN",
  FNN = "CRAN", igraph = "CRAN", filelock = "CRAN", ggnewscale = "CRAN", later = "CRAN",
  statmod = "CRAN", jsonlite = "CRAN", httr = "CRAN", plotly = "CRAN", patchwork = "CRAN",
  base64enc = "CRAN", hdf5r = "CRAN", R.utils = "CRAN", RhpcBLASctl = "CRAN", msigdbr = "CRAN",
  callr = "CRAN", curl = "CRAN", xml2 = "CRAN", digest = "CRAN", ggrepel = "CRAN",
  clusterProfiler = "Bioc", enrichplot = "Bioc", org.Hs.eg.db = "Bioc", org.Mm.eg.db = "Bioc",
  AnnotationDbi = "Bioc", edgeR = "Bioc", SingleR = "Bioc", celldex = "Bioc")
XS_PACKAGES_OPTIONAL <- c(
  harmony = "CRAN", leidenbase = "CRAN", irlba = "CRAN", scDblFinder = "Bioc", MAST = "Bioc",
  SingleCellExperiment = "Bioc", SummarizedExperiment = "Bioc", SpatialExperiment = "Bioc",
  Banksy = "Bioc", decoupleR = "Bioc", progeny = "Bioc", dorothea = "Bioc", UCell = "Bioc",
  ComplexHeatmap = "Bioc", NMF = "CRAN", circlize = "CRAN", ggalluvial = "CRAN",
  presto = "github:immunogenomics/presto", monocle3 = "github:cole-trapnell-lab/monocle3",
  CellChat = "github:jinworks/CellChat")
davis_check_packages("XeniumFlow", XS_PACKAGES_CORE, XS_PACKAGES_OPTIONAL)

XS_THREADS <- suppressWarnings(as.integer(Sys.getenv("XS_DAVIS_THREADS", "4")))
if (is.na(XS_THREADS) || XS_THREADS < 1L) XS_THREADS <- 4L
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(XS_THREADS)
  RhpcBLASctl::omp_set_num_threads(XS_THREADS)
}
Sys.setenv(OMP_NUM_THREADS = XS_THREADS, OPENBLAS_NUM_THREADS = XS_THREADS,
           MKL_NUM_THREADS = XS_THREADS, MAGICK_THREAD_LIMIT = XS_THREADS)

options(
  shiny.maxRequestSize = 50 * 1024^3,
  future.globals.maxSize = 12 * 1024^3,
  warn = 1
)

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(shinyjs)
  library(shinyWidgets)
  library(DT)
  library(ggplot2)
  library(Matrix)
  library(Seurat)
})

XS_APP_DIR <- normalizePath(".", mustWork = TRUE)
XS_VERSION <- "0.2.0"
XS_IMAGE_FORMATS <- c("jpg", "png", "pdf", "svg", "tiff", "bmp", "eps", "ps")

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x
xs_help <- function(text) shiny::tags$p(class = "xs-help", text)

# Theme, colours, enrichment plots and analyses shared by the six SpatioProfiler apps.
source(file.path(XS_APP_DIR, "R", "davis_common.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "davis_methods.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "davis_manual_imaging.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "manual_config.R"), local = FALSE)
ggplot2::theme_set(davis_theme())

# Can files be written to dir? (creates it when needed)
xs_dir_writable <- function(dir) {
  if (!dir.exists(dir)) {
    ok <- tryCatch(dir.create(dir, recursive = TRUE, showWarnings = FALSE), error = function(e) FALSE)
    if (!isTRUE(ok) && !dir.exists(dir)) return(FALSE)
  }
  probe <- file.path(dir, paste0(".write_test_", Sys.getpid()))
  ok <- tryCatch(file.create(probe, showWarnings = FALSE), error = function(e) FALSE)
  if (isTRUE(ok)) unlink(probe)
  isTRUE(ok)
}
xs_example_cache_root <- function() {
  tryCatch(tools::R_user_dir("XS-DAVis", which = "cache"),
           error = function(e) file.path(tempdir(), "XeniumFlow"))
}

# Extracted built-in example (see R/example_download.R): data/example in the
# app folder, or the R user cache folder when the app folder is read-only.
# XS_DAVIS_EXAMPLE_DIR sets another location.
XS_EXAMPLE_DIR <- local({
  configured <- Sys.getenv("XS_DAVIS_EXAMPLE_DIR", "")
  app <- file.path(XS_APP_DIR, "data", "example")
  cache <- file.path(xs_example_cache_root(), "example")
  bundle <- "xenium_skin_example.rds"
  if (nzchar(configured)) configured
  else if (file.exists(file.path(app, bundle))) app
  else if (file.exists(file.path(cache, bundle))) cache
  else if (xs_dir_writable(file.path(XS_APP_DIR, "data"))) app
  else cache
})
XS_CONDITION_DIR <- file.path(XS_APP_DIR, "data", "example_condition")

source(file.path(XS_APP_DIR, "R", "core.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "dashboard.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "run_log.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "xenium.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "analysis.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "gene_plots.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "annotation.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "advanced_analysis.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "trajectory.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "enrichment.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "export_helpers.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "spatial_workbench.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "home_manual.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "review_helpers.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "jobs.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "communication_views.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "cellchat.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "export_variants.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "doublet_review.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "xs_ports.R"), local = FALSE)
source(file.path(XS_APP_DIR, "R", "example_download.R"), local = FALSE)
XS_SITE_CONTENT <- xs_read_site_content()
