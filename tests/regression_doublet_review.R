#!/usr/bin/env Rscript
source("global.R")
if (!requireNamespace("scDblFinder", quietly = TRUE)) {
  message("SKIP: optional scDblFinder is not installed")
  quit(status = 0L)
}
set.seed(20)
counts <- matrix(rnbinom(100*400, mu = 5, size = 2), nrow = 100,
  dimnames = list(paste0("G", 1:100), paste0("fixture_", 1:400)))
counts[1:25, seq(1,400,2)] <- counts[1:25, seq(1,400,2)] + 20L
md <- data.frame(sample = rep(c("S1", "S2"), each = 200),
  condition = rep(c("Control", "Treatment"), each = 200),
  center_x = rep(1:200, 2), center_y = rnorm(400), cell_area = 100,
  row.names = colnames(counts))
raw <- CreateSeuratObject(Matrix(counts, sparse = TRUE), assay = "Xenium", meta.data = md)
obj <- xs_cluster(xs_preprocess(raw, nfeatures = 50, npcs = 10), dims = 10, k = 10)
ds <- list(object = obj, raw_object = raw, images = list(), extents = list())
review <- xs_doublet_screen(obj, rate = .05)
stopifnot(nrow(review) == 400L, setequal(review$cell, colnames(obj)),
  all(is.finite(review$score)), all(table(review$sample) == 200L))
bad <- try(xs_doublet_screen(obj, rate = 0), silent = TRUE)
stopifnot(inherits(bad, "try-error"))
selected <- review$cell[1:5]
removed <- xs_remove_reviewed_cells(ds, review, selected)
stopifnot(ncol(removed$dataset$object) == 395L,
  ncol(removed$dataset$raw_object) == 400L,
  !any(selected %in% colnames(removed$dataset$object)),
  all(c("pca", "umap") %in% names(removed$dataset$object@reductions)),
  sum(removed$mapping$Freq) == 395L, nrow(removed$removed) == 5L)
stopifnot(identical(unname(removed$dataset$object$xs_cluster_before_removal),
  as.character(obj$seurat_clusters[match(colnames(removed$dataset$object), colnames(obj))])))
message("PASS: optional all-cell per-sample mixture screen, reviewed removal, reclustering and raw-data preservation")
