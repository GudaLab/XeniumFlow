# Optional exploratory expression-mixture screening, not a validated Xenium caller.
xs_doublet_screen <- function(obj, rate, seed = 1234L, progress = NULL) {
  if (!requireNamespace("scDblFinder", quietly = TRUE))
    stop("Install scDblFinder to enable this optional screen.")
  if (!is.numeric(rate) || length(rate) != 1L || !is.finite(rate) || rate <= 0 || rate >= .5)
    stop("Set an explicit expected mixture fraction between 0 and 0.5; droplet loading defaults are not appropriate for Xenium.")
  if (!all(c("sample", "seurat_clusters") %in% names(obj[[]]))) stop("Assign samples and cluster cells first.")
  counts <- SeuratObject::LayerData(obj, assay = "Xenium", layer = "counts")
  md <- obj[[]]; samples <- xs_natural_levels(md$sample)
  if (anyNA(md$sample) || any(!nzchar(as.character(md$sample)))) stop("Missing sample labels.")
  rows <- lapply(seq_along(samples), function(i) {
    s <- samples[i]; cells <- rownames(md)[as.character(md$sample) == s]
    if (is.function(progress)) progress((i-1)/length(samples), paste("Screen all", length(cells), "cells in", s))
    if (length(cells) < 50L) stop("At least 50 cells per sample are needed for this exploratory screen.")
    if (any(Matrix::colSums(counts[,cells,drop=FALSE]) <= 0)) stop("Apply QC to remove zero-count cells first.")
    sce <- SingleCellExperiment::SingleCellExperiment(list(counts = counts[, cells, drop = FALSE]))
    set.seed(seed + i - 1L)
    sce <- scDblFinder::scDblFinder(sce, clusters = as.character(md[cells, "seurat_clusters"]),
      dbr = rate, nfeatures = min(1000L, nrow(sce)),
      dims = min(20L, nrow(sce)-2L, ncol(sce)-2L),
      BPPARAM = BiocParallel::SerialParam(), verbose = TRUE)
    data.frame(cell = cells, sample = s, previous_cluster = as.character(md[cells, "seurat_clusters"]),
      score = sce$scDblFinder.score, flag = as.character(sce$scDblFinder.class),
      expected_fraction = rate, method = "scDblFinder: exploratory Xenium mixture screen",
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Per-cell snapshot of the cells for the before / after views of Doublet
# Review: groupings, UMAP and tissue coordinates, and the doublet call.
xs_doublet_snapshot <- function(obj, review = NULL, before = NULL) {
  cols <- unname(xs_grouping_choices(obj))
  cols <- unique(c(cols, intersect("xs_cluster_before_removal", names(obj[[]]))))
  extra <- list()
  if (!is.null(before) && "doublet_call" %in% names(before)) {
    extra$doublet_call <- stats::setNames(before$doublet_call, before$cell)
    if ("doublet_score" %in% names(before)) extra$doublet_score <- stats::setNames(before$doublet_score, before$cell)
  } else if (is.data.frame(review) && all(c("cell", "flag") %in% names(review))) {
    extra$doublet_call <- stats::setNames(ifelse(tolower(as.character(review$flag)) == "doublet",
                                                 "Doublet (flagged)", "Singlet"), review$cell)
    if ("score" %in% names(review)) extra$doublet_score <- stats::setNames(as.numeric(review$score), review$cell)
  }
  snap <- davis_cell_snapshot(obj, cols = cols, extra = extra)
  if ("doublet_call" %in% names(snap)) snap$doublet_call[is.na(snap$doublet_call)] <- "Not screened"
  snap
}

xs_remove_reviewed_cells <- function(ds, review, cells, progress = NULL) {
  if (is.null(review) || !length(cells)) stop("Run the screen and explicitly select reviewed cells to remove.")
  cells <- unique(as.character(cells))
  if (any(!cells %in% review$cell) || any(!cells %in% colnames(ds$object)))
    stop("The selected cells do not match the current screen and dataset.")
  old <- ds$object; settings <- old@misc$xs_clustering
  if (is.null(settings)) stop("Original clustering parameters are unavailable; run clustering first.")
  retained <- setdiff(colnames(old), cells)
  if (length(retained) < 50L) stop("Removal would leave fewer than 50 cells.")
  base <- subset(ds$raw_object, cells = retained)
  base <- xs_clear_generated_labels(base)
  base$xs_cluster_before_removal <- as.character(old$seurat_clusters[match(colnames(base), colnames(old))])
  method <- old@misc$xs_normalization %||% "LogNormalize"
  integ <- old@misc$xs_integration %||% list(method = "none", batch_col = "sample")
  obj <- xs_preprocess(base, method = method,
    nfeatures = max(20L, length(Seurat::VariableFeatures(old))),
    npcs = ncol(Seurat::Embeddings(old, "pca")), scale_all = TRUE,
    progress = function(label) if (is.function(progress)) progress(.25, label),
    integration = integ$method, batch_col = integ$batch_col)
  obj <- xs_cluster(obj, dims = length(settings$dims), resolution = settings$resolution,
    k = settings$k, min_dist = settings$min_dist, seed = settings$seed,
    progress = function(label) if (is.function(progress)) progress(.7, label),
    algorithm = settings$algorithm %||% 1L, sketch_cells = settings$sketch_cells %||% 0L)
  obj@misc$xs_mixture_review <- list(removed_cells = cells, method = unique(review$method),
    expected_fraction = unique(review$expected_fraction), timestamp = as.character(Sys.time()))
  ds$object <- obj
  # Keep raw data intact for reversibility via Apply QC / reload.
  list(dataset = ds, mapping = as.data.frame(table(
    previous_cluster = obj$xs_cluster_before_removal, new_cluster = obj$seurat_clusters)),
    removed = review[match(cells, review$cell), , drop = FALSE])
}
