#!/usr/bin/env Rscript
# Synthetic data below are validation fixtures, not biological examples.
source("global.R")
source(file.path("R", "trajectory.R"))

local({
  expect_error_like <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
    if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
      stop("Expected error matching '", pattern, "', got: ", msg)
  }

  if (!requireNamespace("monocle3", quietly = TRUE))
    stop("This focused regression requires monocle3; run the XeniumFlow setup first.")

  message("[1/5] Build a sparse, two-partition Seurat fixture")
  set.seed(992)
  n_cells <- 96L
  n_genes <- 50L
  cells <- paste0("cell_", seq_len(n_cells))
  genes <- paste0("Gene", seq_len(n_genes))
  branch_x <- rep(seq(0, 12, length.out = n_cells / 2L), 2L)
  branch_y <- c(rep(0, n_cells / 2L), rep(80, n_cells / 2L))
  umap <- cbind(UMAP_1 = branch_x, UMAP_2 = branch_y)
  rownames(umap) <- cells

  means <- matrix(2, nrow = n_genes, ncol = n_cells)
  means[1L, ] <- 1 + rep(seq(0, 12, length.out = n_cells / 2L), 2L)
  means[2L, seq_len(n_cells / 2L)] <- 7
  counts <- matrix(stats::rpois(length(means), lambda = means),
                   nrow = n_genes, dimnames = list(genes, cells))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  metadata <- data.frame(
    seurat_clusters = factor(c(rep("Root", 12L), rep("Branch_A", 36L),
                               rep("Branch_B", 48L))),
    xs_cell_type = factor(c(rep("Progenitor", 12L), rep("Mature", 84L))),
    sample = factor(rep(c("Sample_A", "Sample_B"), each = 48L)),
    center_x = umap[, 1L], center_y = umap[, 2L],
    row.names = cells
  )
  obj <- Seurat::CreateSeuratObject(counts, assay = "Xenium", meta.data = metadata)
  obj <- Seurat::NormalizeData(obj, assay = "Xenium", verbose = FALSE)
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = umap, key = "UMAP_", assay = "Xenium"
  )
  no_umap <- obj
  no_umap[["umap"]] <- NULL
  expect_error_like(xs_trajectory_learn_graph(no_umap), "UMAP reduction")

  message("[2/5] Learn the graph without densifying counts")
  progress_fraction <- numeric()
  progress_label <- character()
  model <- xs_trajectory_learn_graph(
    obj, k = 8L, close_loop = FALSE, seed = 74L,
    progress = function(fraction, label) {
      progress_fraction <<- c(progress_fraction, fraction)
      progress_label <<- c(progress_label, label)
    }
  )
  stopifnot(
    inherits(model, "xs_trajectory_model"), identical(model$stage, "learned"),
    !any(vapply(model, inherits, logical(1), what = "Seurat")),
    inherits(SummarizedExperiment::assay(model$cds, "counts"), "sparseMatrix"),
    identical(colnames(model$cds), colnames(obj)),
    all(diff(progress_fraction) >= 0), tail(progress_fraction, 1L) == 1,
    any(grepl("principal graph", progress_label, ignore.case = TRUE))
  )
  learned_plot <- xs_trajectory_graph_plot(model, show_graph_labels = FALSE)
  stopifnot(inherits(learned_plot, "ggplot"))
  expect_error_like(xs_trajectory_pseudotime_plot(model), "Order cells")

  message("[3/5] Order from a selected identity and publish metadata")
  order_progress <- character()
  ordered <- xs_trajectory_order_cells(
    model, root_source = "seurat_clusters", root_identity = "Root",
    progress = function(fraction, label) order_progress <<- c(order_progress, label)
  )
  trajectory_metadata <- xs_trajectory_metadata(ordered)
  stopifnot(
    identical(ordered$stage, "ordered"),
    identical(ordered$root_source, "seurat_clusters"),
    identical(ordered$root_identity, "Root"),
    nrow(trajectory_metadata) == ncol(obj),
    sum(trajectory_metadata$xs_trajectory_root) == 12L,
    all(trajectory_metadata$xs_pseudotime[trajectory_metadata$xs_trajectory_reachable] >= 0),
    all(trajectory_metadata$xs_pseudotime[trajectory_metadata$xs_trajectory_reachable] <= 1),
    all(is.na(trajectory_metadata$xs_pseudotime[!trajectory_metadata$xs_trajectory_reachable])),
    all(is.na(trajectory_metadata$xs_pseudotime_raw[!trajectory_metadata$xs_trajectory_reachable])),
    any(grepl("Order cells", order_progress, ignore.case = TRUE))
  )
  # Monocle versions differ in whether the two separated branches form two
  # partitions (Monocle 1.3 merges two clusters into one); check unreachable
  # cells only when there are two.
  if (length(unique(trajectory_metadata$xs_trajectory_partition)) >= 2L) {
    second_partition <- trajectory_metadata$xs_trajectory_partition[49L]
    stopifnot(all(!trajectory_metadata$xs_trajectory_reachable[
      trajectory_metadata$xs_trajectory_partition == second_partition
    ]))
  } else message("  (one Monocle partition with monocle3 ", packageVersion("monocle3"),
                 "; unreachable-partition check skipped)")
  published <- xs_trajectory_publish(obj, ordered)
  stopifnot(
    all(c("xs_pseudotime", "xs_pseudotime_raw", "xs_trajectory_reachable",
          "xs_trajectory_partition", "xs_trajectory_root") %in% names(published[[]])),
    identical(published@misc$xs_trajectory$root_identity, "Root"),
    identical(published@misc$xs_trajectory$root_source, "seurat_clusters")
  )

  message("[4/5] Build graph, UMAP, spatial, and one-gene plots")
  pseudotime_plot <- xs_trajectory_pseudotime_plot(ordered)
  spatial_plot <- xs_trajectory_spatial_plot(obj, ordered)
  gene_points <- xs_trajectory_gene_plot(obj, ordered, "Gene1", show_points = TRUE)
  gene_no_points <- xs_trajectory_gene_plot(obj, ordered, "Gene1", show_points = FALSE)
  stopifnot(
    inherits(pseudotime_plot, "ggplot"), inherits(spatial_plot, "ggplot"),
    inherits(gene_points, "ggplot"), inherits(gene_no_points, "ggplot"),
    length(gene_points$layers) == length(gene_no_points$layers) + 1L
  )

  message("[5/5] Reject stale models and invalid root/gene choices")
  expect_error_like(
    xs_trajectory_order_cells(model, "missing_field", "Root"),
    "not present"
  )
  expect_error_like(
    xs_trajectory_order_cells(model, "seurat_clusters", "Not a cluster"),
    "No cells"
  )
  expect_error_like(xs_trajectory_gene_plot(obj, ordered, "NotAGene"),
                    "not in the selected assay")
  stale <- subset(obj, cells = colnames(obj)[-1L])
  expect_error_like(xs_trajectory_publish(stale, ordered), "no longer matches")
  no_spatial <- obj
  no_spatial@meta.data$center_x <- NULL
  expect_error_like(xs_trajectory_spatial_plot(no_spatial, ordered), "center_x")

  message("XeniumFlow Monocle trajectory regression test passed")
})
