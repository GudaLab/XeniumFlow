#!/usr/bin/env Rscript
# Trajectory and Pseudotime page (Monocle 3, VisiumFlow layout): learn with
# Seurat clusters as groups (one partition), order from a root cluster, find
# genes with graph_test, plot the top genes or a gene list, and export the
# Trajectory folder of Bulk Downloads. Synthetic data are validation fixtures.
source("global.R")
if (!requireNamespace("monocle3", quietly = TRUE)) {
  message("SKIP: monocle3 is not installed.")
  quit(save = "no", status = 0)
}
options(xs.jobs.synchronous = TRUE)
local({
  set.seed(31)
  n <- 360L
  cells <- paste0("cell_", seq_len(n))
  t <- seq(0, 1, length.out = n)
  # a curved path on the UMAP with three clusters along it
  umap <- cbind(umap_1 = 10 * t + rnorm(n, 0, .15), umap_2 = 4 * sin(3 * t) + rnorm(n, 0, .15))
  rownames(umap) <- cells
  genes <- c("Rise1", "Rise2", "Fall1", "Peak1", paste0("Flat", 1:36))
  mu <- matrix(2, length(genes), n, dimnames = list(genes, cells))
  mu["Rise1", ] <- 1 + 15 * t; mu["Rise2", ] <- 1 + 10 * t^2
  mu["Fall1", ] <- 1 + 15 * (1 - t); mu["Peak1", ] <- 1 + 20 * exp(-((t - .5) / .12)^2)
  counts <- Matrix::Matrix(matrix(stats::rpois(length(mu), mu), nrow(mu), dimnames = dimnames(mu)), sparse = TRUE)
  md <- data.frame(sample = rep(c("S1", "S2"), length.out = n), center_x = 50 * t + runif(n, 0, 5),
    center_y = runif(n, 0, 20), row.names = cells)
  obj <- Seurat::CreateSeuratObject(counts, assay = "Xenium", meta.data = md)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$seurat_clusters <- factor(as.character(cut(t, c(-1, .33, .66, 2), labels = c("0", "1", "2"))))
  obj$xs_cell_type <- factor(ifelse(t < .5, "Early", "Late"))
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(umap, key = "umap_", assay = "Xenium")

  tmp <- tempfile("xs_traj_ui_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  Sys.setenv(XS_DAVIS_VISITOR_FILE = file.path(tmp, "visits.txt"))
  server <- source("server.R", local = TRUE)$value
  shiny::testServer(server, {
    rv$dataset <- list(object = obj, raw_object = obj, images = list(), extents = list(),
                       species = "mouse", loaded_at = Sys.time())
    session$setInputs(trajectory_group = "seurat_clusters", trajectory_partition = "FALSE",
      trajectory_close_loop = "FALSE", trajectory_k = 20, trajectory_label_groups = "FALSE",
      trajectory_label_branch = "TRUE", trajectory_label_roots = "TRUE", trajectory_label_leaves = "FALSE",
      trajectory_pt_label_groups = "TRUE", trajectory_pt_label_branch = "TRUE",
      trajectory_pt_label_roots = "FALSE", trajectory_pt_label_leaves = "FALSE",
      trajectory_neighbor_graph = "principal_graph", trajectory_feature_label = "TRUE",
      trajectory_n_genes = "3")
    session$flushReact()

    message("[1/5] Learn the trajectory (Seurat clusters, one partition)")
    session$setInputs(order_trajectory = 1)    # before learning: a warning only
    session$flushReact()
    stopifnot(is.null(rv$trajectory_model))
    session$setInputs(learn_trajectory = 1)
    session$flushReact()
    m <- rv$trajectory_model
    stopifnot(inherits(m, "xs_trajectory_model"), identical(m$group_by, "seurat_clusters"),
      identical(levels(monocle3::clusters(m$cds)), c("0", "1", "2")),
      length(unique(monocle3::partitions(m$cds))) == 1L,
      inherits(registry$plots$Trajectory_plot$fun(), "ggplot"),
      is.null(registry$plots$Trajectory_cells_in_pseudotime$fun()))

    message("[2/5] Order cells from root cluster 0")
    session$setInputs(trajectory_root = "0", order_trajectory = 2)
    session$flushReact()
    stopifnot(isTRUE(rv$trajectory_ordered), identical(rv$trajectory_model$root_identity, "0"),
      all(c("xs_pseudotime", "xs_pseudotime_raw") %in% names(rv$dataset$object[[]])))
    pt <- rv$dataset$object$xs_pseudotime_raw
    med <- tapply(pt, rv$dataset$object$seurat_clusters, median, na.rm = TRUE)
    stopifnot(med[["0"]] < med[["1"]], med[["1"]] < med[["2"]],
      inherits(registry$plots$Trajectory_cells_in_pseudotime$fun(), "ggplot"),
      inherits(registry$plots$Trajectory_pseudotime_by_cluster$fun(), "patchwork"),
      nrow(registry$tables$Pseudotime_values$fun()) == n)

    message("[3/5] Find genes along the pseudotime")
    session$setInputs(trajectory_find_genes = 1)
    session$flushReact()
    g <- rv$trajectory_genes
    stopifnot(is.data.frame(g), all(c("gene", "morans_I", "q_value") %in% names(g)),
      all(c("Rise1", "Fall1") %in% head(g$gene, 6)), !is.unsorted(g$q_value),
      identical(rv$trajectory_plot_genes, head(g$gene, 3)),
      inherits(registry$plots$Trajectory_pseudotime_UMAP$fun(), "ggplot"),
      inherits(registry$plots$Trajectory_pseudotime_spatial$fun(), "gg"))
    summary_html <- as.character(output$trajectory_summary$html)
    stopifnot(grepl("with Seurat clusters as groups", summary_html), grepl("Root: <b>0</b>", summary_html, fixed = TRUE),
      grepl("genes change along the trajectory", summary_html))

    message("[4/5] Plot the top genes, then a gene list")
    session$setInputs(trajectory_n_genes = "2", trajectory_plot_genes = 1)
    session$flushReact()
    stopifnot(identical(rv$trajectory_plot_genes, head(g$gene, 2)))
    for (k in c("Trajectory_top_genes_UMAP", "Trajectory_top_genes_spatial", "Trajectory_top_genes_trend"))
      stopifnot(!is.null(registry$plots[[k]]$fun()))
    session$setInputs(trajectory_n_genes = "gene_name_list", trajectory_gene_text = "Peak1, NotAGene, Rise2",
                      trajectory_plot_genes = 2)
    session$flushReact()
    stopifnot(identical(rv$trajectory_plot_genes, c("Peak1", "Rise2")))

    message("[5/5] Bulk Downloads folder and reset")
    zip_file <- file.path(tmp, "bulk.zip")
    reg <- list(plots = Filter(function(x) identical(x$page, "Trajectory"), registry$plots),
      tables = Filter(function(x) identical(x$page, "Trajectory"), registry$tables))
    xs_build_bulk_zip(reg, "png", 7, 6, 72, zip_file, auto_size = TRUE)
    files <- zip::zip_list(zip_file)$filename
    log <- readLines(unz(zip_file, "EXPORT_LOG.txt"))
    stopifnot(!any(grepl("^SKIP", log)),
      all(paste0("Trajectory/", c("Trajectory_plot.png", "Trajectory_cells_in_pseudotime.png",
        "Trajectory_pseudotime_by_cluster.png", "Trajectory_pseudotime_UMAP.png", "Trajectory_pseudotime_spatial.png",
        "Trajectory_top_genes_UMAP.png", "Trajectory_top_genes_spatial.png", "Trajectory_top_genes_trend.png",
        "Trajectory_genes.csv", "Pseudotime_values.csv")) %in% files))
    session$setInputs(trajectory_root = "2")
    session$flushReact()
    stopifnot(!isTRUE(rv$trajectory_ordered), is.null(rv$trajectory_genes),
      !"xs_pseudotime" %in% names(rv$dataset$object[[]]), !is.null(rv$trajectory_model))
    session$setInputs(trajectory_group = "xs_cell_type")
    session$flushReact()
    stopifnot(is.null(rv$trajectory_model))
  })
  Sys.unsetenv("XS_DAVIS_VISITOR_FILE")
  message("PASS: trajectory learn, pseudotime, gene test, gene plots and bulk export")
})
