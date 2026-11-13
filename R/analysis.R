# XeniumFlow analysis functions --------------------------------------------------

xs_get_data <- function(obj, assay = NULL) {
  assay <- assay %||% Seurat::DefaultAssay(obj)
  out <- tryCatch(SeuratObject::LayerData(obj, assay = assay, layer = "data"),
                  error = function(e) NULL)
  if (is.null(out) || !length(out))
    out <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  out
}

xs_ensure_normalized <- function(obj) {
  assay <- Seurat::DefaultAssay(obj)
  dat <- if ("data" %in% SeuratObject::Layers(obj[[assay]]))
    tryCatch(SeuratObject::LayerData(obj, assay = assay, layer = "data"),
                  error = function(e) NULL)
    else NULL
  if (is.null(dat) || !length(dat) || !all(dim(dat) > 0L))
    obj <- Seurat::NormalizeData(obj, assay = assay, verbose = FALSE)
  obj
}

xs_qc_metrics <- function(obj) {
  md <- obj[[]]
  out <- data.frame(
    cell = rownames(md),
    transcripts = md$nCount_Xenium %||% md$transcript_count,
    genes = md$nFeature_Xenium,
    percent_mito = if ("percent_mito" %in% names(md)) md$percent_mito else NA_real_,
    volume = if ("volume" %in% names(md)) md$volume else NA_real_,
    solidity = if ("solidity" %in% names(md)) md$solidity else NA_real_,
    DAPI_raw = if ("DAPI_raw" %in% names(md)) as.numeric(md$DAPI_raw) else NA_real_,
    PolyT_raw = if ("PolyT_raw" %in% names(md)) as.numeric(md$PolyT_raw) else NA_real_,
    center_x = md$center_x,
    center_y = md$center_y,
    stringsAsFactors = FALSE
  )
  for (field in intersect(c("sample", "condition", "accession"), names(md)))
    out[[field]] <- md[[field]]
  out
}

xs_filter_qc <- function(ds, min_counts = 10, min_features = 3,
                         max_counts = Inf, min_volume = 0,
                         max_volume = Inf, min_solidity = 0,
                         max_features = Inf, max_mito = Inf) {
  obj <- ds$raw_object
  md <- obj[[]]
  keep <- md$nCount_Xenium >= min_counts & md$nFeature_Xenium >= min_features &
    md$nCount_Xenium <= max_counts & md$nFeature_Xenium <= max_features
  if ("percent_mito" %in% names(md) && any(is.finite(md$percent_mito)))
    keep <- keep & (is.na(md$percent_mito) | md$percent_mito <= max_mito)
  if ("volume" %in% names(md))
    keep <- keep & md$volume >= min_volume & md$volume <= max_volume
  if ("solidity" %in% names(md))
    keep <- keep & (is.na(md$solidity) | md$solidity >= min_solidity)
  keep[is.na(keep)] <- FALSE
  if (sum(keep) < 20L)
    stop("QC thresholds retain fewer than 20 cells. Relax the filters.")
  ds$object <- subset(obj, cells = rownames(md)[keep])
  ds$qc_keep <- data.frame(cell = rownames(md), retained = keep)
  ds
}

xs_analysis_number <- function(value, label, lower, upper = .Machine$integer.max,
                                 whole = FALSE) {
  if (length(value) != 1L || !is.numeric(value) || is.complex(value) ||
      !is.null(dim(value)) || inherits(value, "integer64") || !is.finite(value) ||
      value < lower || value > upper || (whole && value != floor(value)))
    stop(label, " must be a finite ", if (whole) "integer " else "number ",
      "between ", lower, " and ", upper, ".")
  if (whole) as.integer(value) else value
}

xs_preprocess <- function(obj, method = "LogNormalize", nfeatures = 2000L,
                          npcs = 30L, scale_all = TRUE, progress = NULL,
                          integration = "none", batch_col = "sample") {
  report <- function(label) if (is.function(progress)) progress(label)
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c("LogNormalize", "SCTransform"))
    stop("Choose LogNormalize or SCTransform for preprocessing.")
  nfeatures <- xs_analysis_number(nfeatures, "Variable feature count", 3, whole = TRUE)
  npcs <- xs_analysis_number(npcs, "Principal component count", 2, whole = TRUE)
  if (!is.logical(scale_all) || length(scale_all) != 1L ||
      !is.null(dim(scale_all)) || is.na(scale_all))
    stop("The scale-all option must be TRUE or FALSE.")
  assay <- "Xenium"
  if (!assay %in% names(obj@assays)) stop("Preprocessing requires the Xenium count assay.")
  if (ncol(obj) < 3L || nrow(obj[[assay]]) < 3L)
    stop("PCA requires at least three cells and three measured genes. Load a larger dataset.")
  Seurat::DefaultAssay(obj) <- assay
  counts <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  totals <- Matrix::colSums(counts)
  if (any(!is.finite(totals)) || any(totals <= 0))
    stop("Preprocessing requires positive transcript counts in every cell. Apply QC to remove zero-count cells first.")
  selection_method <- "SCTransform residual variance"
  if (identical(method, "SCTransform")) {
    if (sum(Matrix::rowSums(counts) > 0) < 20L)
      stop("SCTransform needs a larger expressed gene panel for its model fit. Use LogNormalize for panels with fewer than 20 expressed genes.")
    report("Run SCTransform normalization")
    obj <- Seurat::SCTransform(
      obj, assay = assay, new.assay.name = "SCT", verbose = FALSE,
      clip.range = c(-10, 10), variable.features.n = min(nfeatures, nrow(obj))
    )
    Seurat::DefaultAssay(obj) <- "SCT"
    report("Select SCTransform variable genes")
  } else {
    report("Run LogNormalize")
    obj <- Seurat::NormalizeData(obj, assay = assay, verbose = FALSE)
    variances <- xs_row_variances(SeuratObject::LayerData(obj, assay = assay, layer = "data"))
    usable <- names(variances)[is.finite(variances) & variances > .Machine$double.eps]
    if (length(usable) < 3L)
      stop("PCA requires at least three genes with variable normalized expression. Check the panel and retained cells.")
    selection_method <- "Seurat VST"
    fallback_reason <- NULL
    if (sum(Matrix::rowSums(counts) > 0) < 20L) {
      fallback_reason <- "fewer than 20 expressed genes"
    } else {
      report("Select variable genes (VST)")
      selected <- tryCatch(Seurat::FindVariableFeatures(
        obj, assay = assay, selection.method = "vst",
        nfeatures = min(nfeatures, nrow(obj)), verbose = FALSE
      ), error = function(e) e)
      if (inherits(selected, "error")) {
        if (grepl("cannot allocate|out of memory|vector is too large", conditionMessage(selected),
                  ignore.case = TRUE)) stop(selected)
        fallback_reason <- paste("VST fitting failed:", conditionMessage(selected))
      } else {
        obj <- selected
        if (length(intersect(Seurat::VariableFeatures(obj), usable)) < 3L)
          fallback_reason <- "VST selected fewer than three variable genes"
      }
    }
    if (!is.null(fallback_reason)) {
      selection_method <- "Normalized-expression variance fallback"
      report("Select genes by normalized-expression variance")
      message("Using normalized-expression variance for feature selection (", fallback_reason, ").")
      ranked <- usable[order(variances[usable], decreasing = TRUE)]
      Seurat::VariableFeatures(obj) <- head(ranked, min(nfeatures, length(ranked)))
    }
    feats <- if (isTRUE(scale_all)) rownames(obj[[assay]]) else Seurat::VariableFeatures(obj)
    report(if (isTRUE(scale_all)) "Scale all targeted genes" else "Scale variable genes")
    obj <- Seurat::ScaleData(obj, assay = assay, features = feats, verbose = FALSE)
  }
  # Seurat drops unscaled or constant genes before PCA. Bound the rank by
  # the actual scaled features rather than the requested variable-gene count.
  scaled <- SeuratObject::LayerData(obj, assay = Seurat::DefaultAssay(obj), layer = "scale.data")
  scaled_vars <- if (inherits(scaled, "sparseMatrix")) xs_row_variances(scaled) else
    stats::setNames(matrixStats::rowVars(scaled), rownames(scaled))
  available <- names(scaled_vars)[is.finite(scaled_vars) & scaled_vars > .Machine$double.eps]
  feats <- intersect(Seurat::VariableFeatures(obj), available)
  if (length(feats) < 3L)
    stop("PCA requires at least three nonconstant scaled genes. Increase variable features, relax QC, or use LogNormalize.")
  pcmax <- min(npcs, length(feats) - 1L, ncol(obj) - 1L)
  report(paste("Run PCA with", pcmax, "components"))
  # Exact SVD avoids near-full-rank irlba problems on tiny inputs. Larger
  # matrices retain truncated PCA to keep time and memory bounded.
  use_exact <- min(length(feats), ncol(obj)) <= 20L
  obj <- Seurat::RunPCA(obj, features = feats, npcs = pcmax,
                        approx = !use_exact, verbose = FALSE)
  if (use_exact) {
    reduction <- obj[["pca"]]
    reduction@stdev <- head(reduction@stdev, pcmax)
    obj[["pca"]] <- reduction
  }
  obj@misc$xs_normalization <- method
  obj@misc$xs_feature_selection <- selection_method
  obj@misc$xs_pca_features <- feats
  # Optional sample integration (Harmony, CCA or RPCA; R/davis_methods.R):
  # clustering then uses the integrated reduction instead of "pca".
  obj <- davis_integrate(obj, integration %||% "none", batch_col %||% "sample", dims = pcmax,
                         progress = report)
  obj@misc$xs_integration <- list(method = integration %||% "none", batch_col = batch_col %||% "sample")
  obj
}

# Seurat FindClusters algorithms offered on Clustering and UMAP.
XS_CLUSTER_ALGORITHMS <- c("Louvain" = "1", "Louvain with multilevel refinement" = "2",
                           "Smart local moving (SLM)" = "3", "Leiden" = "4")

xs_cluster <- function(obj, dims = 20L, resolution = 0.3,
                       k = 20L, min_dist = 0.3, seed = 1234L,
                       progress = NULL, algorithm = 1L, sketch_cells = 0L) {
  report <- function(label) if (is.function(progress)) progress(label)
  dims <- xs_analysis_number(dims, "PC dimension count", 2, whole = TRUE)
  k <- xs_analysis_number(k, "Neighbor count", 2, whole = TRUE)
  resolution <- xs_analysis_number(resolution, "Clustering resolution", 0, upper = Inf)
  min_dist <- xs_analysis_number(min_dist, "UMAP minimum distance", 0, upper = 1)
  seed <- xs_analysis_number(seed, "Random seed", 0, whole = TRUE)
  if (ncol(obj) < 4L)
    stop("Clustering and two-dimensional UMAP require at least four cells. Load a larger dataset.")
  if (!"pca" %in% names(obj@reductions)) stop("Run preprocessing/PCA first.")
  algorithm <- as.integer(algorithm %||% 1L)
  if (identical(algorithm, 4L) && !requireNamespace("leidenbase", quietly = TRUE))
    stop("Leiden clustering needs the 'leidenbase' package; restart the app to install it or choose Louvain.")
  sketch_cells <- as.integer(sketch_cells %||% 0L)
  if (!is.na(sketch_cells) && sketch_cells > 0L && ncol(obj) > sketch_cells) {
    obj <- davis_sketch_cluster(obj, n_cells = sketch_cells, dims = dims, k = k, resolution = resolution,
                                algorithm = algorithm, min_dist = min_dist, seed = seed, progress = report)
    obj@misc$xs_clustering <- list(dims = seq_len(dims), k = k, resolution = resolution, min_dist = min_dist,
                                   seed = seed, algorithm = algorithm, sketch_cells = sketch_cells, reduction = "pca")
    return(obj)
  }
  reduction <- davis_reduction(obj)
  pca <- Seurat::Embeddings(obj, reduction)
  maxd <- ncol(pca)
  if (maxd < 2L || any(!is.finite(pca)))
    stop("Clustering requires at least two finite PCA dimensions. Rerun preprocessing/PCA.")
  use_dims <- seq_len(min(dims, maxd))
  k <- min(k, ncol(obj) - 1L)
  set.seed(seed)
  report(paste("Build neighbor graph with", k, "neighbors"))
  obj <- Seurat::FindNeighbors(obj, reduction = reduction, dims = use_dims,
                               k.param = k, verbose = FALSE)
  report(paste("Find clusters at resolution", resolution))
  obj <- Seurat::FindClusters(obj, resolution = resolution, algorithm = algorithm,
                              random.seed = seed, verbose = FALSE)
  report("Run UMAP embedding")
  obj <- Seurat::RunUMAP(obj, reduction = reduction, dims = use_dims,
                         n.neighbors = k, min.dist = min_dist,
                         seed.use = seed, verbose = FALSE)
  report("Publish cluster and UMAP coordinates")
  obj@misc$xs_clustering <- list(dims = use_dims, k = k, resolution = resolution,
    min_dist = min_dist, seed = seed, algorithm = algorithm, sketch_cells = 0L, reduction = reduction)
  obj
}

# Seurat FindAllMarkers tests offered on Markers and DE (as in VisiumFlow).
XS_MARKER_TESTS <- c("Wilcoxon rank sum" = "wilcox", "Wilcoxon (limma implementation)" = "wilcox_limma",
                     "Likelihood-ratio (bimod)" = "bimod", "ROC" = "roc", "Student's t-test" = "t",
                     "Logistic regression (LR)" = "LR", "MAST" = "MAST")

xs_find_markers <- function(obj, only_positive = TRUE, min_pct = 0.1,
                            logfc = 0.25, max_cells = 1000L,
                            group_by = "seurat_clusters", test = "wilcox") {
  test <- test %||% "wilcox"
  if (!test %in% XS_MARKER_TESTS) stop("Unknown marker test '", test, "'.")
  if (identical(test, "MAST") && !requireNamespace("MAST", quietly = TRUE))
    stop("The MAST test needs the 'MAST' Bioconductor package; restart the app to install it or choose another test.")
  if (identical(test, "wilcox_limma") && !requireNamespace("limma", quietly = TRUE))
    stop("The limma Wilcoxon test needs the 'limma' package.")
  md <- obj[[]]
  if (!group_by %in% names(md)) stop(if (identical(group_by, "xs_cell_type"))
    "Run Cell Annotation first to find markers of annotated cell types." else "Run clustering first.")
  labels <- as.character(md[[group_by]])
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("Every cell needs a non-empty label in the selected grouping.")
  if (length(unique(labels)) < 2L) stop("At least two clusters or cell types are needed to find markers.")
  obj <- xs_ensure_normalized(obj)
  Seurat::Idents(obj) <- factor(labels, levels = xs_natural_levels(labels))
  ans <- Seurat::FindAllMarkers(
    obj, only.pos = only_positive, min.pct = min_pct,
    logfc.threshold = logfc, max.cells.per.ident = max_cells,
    test.use = test, verbose = FALSE
  )
  # FindAllMarkers already includes the true gene symbol. Its row names may
  # have suffixes to make repeated gene/cluster results unique.
  if (!"gene" %in% names(ans)) ans$gene <- rownames(ans)
  rownames(ans) <- NULL
  if (nrow(ans)) ans$group_by <- group_by
  ans
}

xs_condition_de <- function(obj, group_col = "condition", ident_1 = "Treatment",
                            ident_2 = "Control", cluster = NULL,
                            min_pct = 0.1, logfc = 0.1, cluster_col = "seurat_clusters") {
  md <- obj[[]]
  if (!group_col %in% names(md)) stop("Condition column is not available.")
  if (identical(as.character(ident_1), as.character(ident_2)))
    stop("Select two different condition levels for comparison.")
  obj <- xs_ensure_normalized(obj)
  if (!is.null(cluster) && nzchar(cluster) && cluster != "All cells") {
    if (!cluster_col %in% names(md)) stop("The selected cluster labels are not available.")
    keep <- rownames(md)[as.character(md[[cluster_col]]) == as.character(cluster)]
    if (length(keep) < 20L) stop("The selected cluster or cell type has fewer than 20 cells.")
    obj <- subset(obj, cells = keep)
  }
  Seurat::Idents(obj) <- factor(obj[[group_col, drop = TRUE]])
  if (!all(c(ident_1, ident_2) %in% levels(Seurat::Idents(obj))))
    stop("Both selected condition levels must be present.")
  ans <- Seurat::FindMarkers(
    obj, ident.1 = ident_1, ident.2 = ident_2,
    min.pct = min_pct, logfc.threshold = logfc,
    test.use = "wilcox", verbose = FALSE
  )
  ans$gene <- rownames(ans)
  ans$contrast <- rep(paste(ident_1, "vs", ident_2), nrow(ans))
  rownames(ans) <- NULL
  ans[order(ans$p_val_adj, -abs(ans$avg_log2FC)), , drop = FALSE]
}

xs_parse_signatures <- function(text) {
  lines <- trimws(strsplit(text %||% "", "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines)]
  out <- lapply(lines, function(z) {
    sp <- strsplit(z, ":", fixed = TRUE)[[1]]
    if (length(sp) < 2L) return(NULL)
    list(name = trimws(sp[[1]]),
         genes = trimws(unlist(strsplit(paste(sp[-1], collapse = ":"),
                                        "[,;]"))))
  })
  out <- Filter(function(z) !is.null(z) && nzchar(z$name) && length(z$genes), out)
  stats::setNames(lapply(out, `[[`, "genes"), vapply(out, `[[`, "", "name"))
}

xs_annotate_signatures <- function(obj, signatures) {
  if (!length(signatures)) stop("Enter at least one 'Cell type: GENE1, GENE2' signature.")
  # The annotation tab promises normalized-expression scores even if the user
  # has not visited preprocessing. Keep this scoring copy separate from the
  # analysis object, and preserve the sparse expression matrix.
  mat <- xs_get_data(xs_ensure_normalized(obj))
  if (!any(vapply(signatures, function(gs) any(gs %in% rownames(mat)), logical(1))))
    stop("No signature genes match the panel. Use the dataset's exact, case-sensitive gene symbols and species-appropriate signatures.")
  scores <- vapply(signatures, function(gs) {
    use <- intersect(gs, rownames(mat))
    if (!length(use)) return(rep(NA_real_, ncol(mat)))
    Matrix::colMeans(mat[use, , drop = FALSE])
  }, numeric(ncol(mat)))
  if (is.null(dim(scores))) scores <- matrix(scores, ncol = 1L)
  colnames(scores) <- names(signatures)
  scores[is.na(scores)] <- -Inf
  best <- max.col(scores, ties.method = "first")
  labs <- colnames(scores)[best]
  no_signal <- apply(scores, 1, function(x) all(!is.finite(x)) || max(x) <= 0)
  labs[no_signal] <- "Unassigned"
  obj$xs_cell_type <- factor(labs)
  obj@misc$xs_signature_scores <- scores
  obj
}

xs_knn_index <- function(coords, k = 20L, sample = NULL) {
  coords <- as.matrix(coords)
  if (nrow(coords) < 3L || any(!is.finite(coords)))
    stop("Spatial neighbors require at least three cells with finite coordinates.")
  if (is.null(sample)) sample <- rep("sample_1", nrow(coords))
  if (length(sample) != nrow(coords) || anyNA(sample) || any(!nzchar(as.character(sample))))
    stop("Every cell must have a valid sample label for spatial analysis.")
  groups <- split(seq_len(nrow(coords)), as.character(sample), drop = TRUE)
  if (any(lengths(groups) < 3L))
    stop("Each sample needs at least three cells for spatial neighbor analysis.")
  if (length(k) != 1L || !is.finite(k)) stop("Neighbor count must be finite.")
  k <- max(2L, min(as.integer(k), min(lengths(groups)) - 1L))
  out <- matrix(NA_integer_, nrow = nrow(coords), ncol = k)
  for (ii in groups) {
    local <- FNN::get.knn(coords[ii, , drop = FALSE], k = k)$nn.index
    out[ii, ] <- matrix(ii[as.vector(local)], nrow = length(ii), ncol = k)
  }
  out
}

xs_moran <- function(obj, k = 12L, permutations = 99L,
                     max_genes = 500L, seed = 1234L, progress = NULL) {
  report <- function(frac, label) if (is.function(progress)) progress(frac, label)
  if (length(max_genes) != 1L || !is.finite(max_genes) || max_genes < 1)
    stop("Select at least one gene for Moran's I.")
  if (length(permutations) != 1L || !is.finite(permutations) || permutations < 0)
    stop("The permutation count must be a non-negative integer.")
  md <- obj[[]]
  coords <- cbind(md$center_x, md$center_y)
  sample_ids <- if ("sample" %in% names(md)) as.character(md$sample) else
    rep("sample_1", nrow(md))
  report(0.05, "Build per-sample spatial neighbors")
  idx <- xs_knn_index(coords, k, sample_ids)
  sample_cells <- split(seq_len(nrow(md)), sample_ids, drop = TRUE)
  report(0.15, "Normalize expression and select panel genes")
  mat <- xs_get_data(xs_ensure_normalized(obj))
  if (nrow(mat) > max_genes) {
    vars <- xs_row_variances(mat)
    mat <- mat[order(vars, decreasing = TRUE)[seq_len(as.integer(max_genes))], , drop = FALSE]
  }
  mat <- as.matrix(mat)
  moran_one <- function(x) {
    z <- x
    for (ii in sample_cells) z[ii] <- x[ii] - mean(x[ii])
    den <- sum(z^2)
    if (!is.finite(den) || den == 0) return(NA_real_)
    sum(z * rowSums(matrix(z[idx], nrow = nrow(idx)))) / (ncol(idx) * den)
  }
  obs <- apply(mat, 1, moran_one)
  report(0.25, "Calculate observed Moran's I")
  permutations <- max(0L, as.integer(permutations))
  p <- rep(NA_real_, length(obs))
  if (permutations > 0L) {
    set.seed(seed)
    for (g in seq_len(nrow(mat))) {
      if (is.function(progress) && (g == 1L || g %% 10L == 0L || g == nrow(mat)))
        progress(0.25 + 0.70 * g / nrow(mat),
          paste("Moran's I permutations: gene", g, "of", nrow(mat)))
      if (!is.finite(obs[g])) next
      null <- replicate(permutations, {
        shuffled <- mat[g, ]
        for (ii in sample_cells) shuffled[ii] <- sample(mat[g, ii])
        moran_one(shuffled)
      })
      p[g] <- (1 + sum(abs(null) >= abs(obs[g]), na.rm = TRUE)) /
        (permutations + 1)
    }
  }
  data.frame(gene = rownames(mat), moran_i = obs, p_value = p,
             fdr = p.adjust(p, "BH"), mean_expression = rowMeans(mat),
             stringsAsFactors = FALSE)[order(obs, decreasing = TRUE), ]
}

xs_build_niches <- function(obj, group_by = "seurat_clusters", k = 20L,
                            niches = 5L, seed = 1234L) {
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("Grouping column is not available.")
  groups <- xs_valid_groups(md[[group_by]])
  sample_ids <- if ("sample" %in% names(md)) md$sample else NULL
  idx <- xs_knn_index(cbind(md$center_x, md$center_y), k, sample_ids)
  lev <- levels(groups)
  comp <- matrix(vapply(lev, function(z)
    rowMeans(matrix(groups[idx] == z, nrow = nrow(idx))), numeric(nrow(idx))),
    nrow = nrow(idx), ncol = length(lev))
  colnames(comp) <- lev
  distinct <- nrow(unique(as.data.frame(comp)))
  if (distinct < 2L)
    stop("All cells have the same neighborhood composition; at least two distinct compositions are needed for niches.")
  niches <- max(2L, min(as.integer(niches), nrow(comp) - 1L, distinct))
  set.seed(seed)
  km <- stats::kmeans(comp, centers = niches, nstart = 20, iter.max = 100, algorithm = "Lloyd")
  obj$xs_niche <- factor(km$cluster)
  list(object = obj, composition = comp, centers = km$centers,
       group_by = group_by)
}

xs_trajectory <- function(obj, root_cluster, k = 15L, seed = 1234L) {
  if (!"umap" %in% names(obj@reductions)) stop("Run clustering/UMAP first.")
  emb <- Seurat::Embeddings(obj, "umap")
  md <- obj[[]]
  cl <- as.character(md$seurat_clusters)
  roots <- which(cl == as.character(root_cluster))
  if (!length(roots)) stop("The selected root cluster has no cells.")
  set.seed(seed)
  if (length(roots) > 20L) roots <- sample(roots, 20L)
  idx <- xs_knn_index(emb, k)
  from <- rep(seq_len(nrow(idx)), ncol(idx))
  to <- as.vector(idx)
  ed <- unique(t(apply(cbind(from, to), 1, sort)))
  w <- sqrt(rowSums((emb[ed[, 1], , drop = FALSE] -
                       emb[ed[, 2], , drop = FALSE])^2))
  g <- igraph::graph_from_edgelist(ed, directed = FALSE)
  igraph::E(g)$weight <- w
  dd <- igraph::distances(g, v = as.character(roots),
                          to = as.character(seq_len(nrow(emb))), weights = w)
  pt <- if (is.null(dim(dd))) dd else apply(dd, 2, min)
  finite <- is.finite(pt)
  # Disconnected components are not late endpoints of the root trajectory.
  pt[!finite] <- NA_real_
  if (any(finite))
    pt[finite] <- (pt[finite] - min(pt[finite])) /
      max(diff(range(pt[finite])), .Machine$double.eps)
  obj$xs_pseudotime <- as.numeric(pt)
  obj$xs_trajectory_reachable <- finite
  obj
}

XS_LR_PAIRS <- data.frame(
  ligand = c("TGFB1", "TGFB2", "EGF", "HBEGF", "VEGFA", "VEGFB", "PDGFA",
             "PDGFB", "CXCL12", "CXCL9", "CXCL10", "CCL2", "CCL5", "IL6",
             "IL1B", "TNF", "WNT5A", "DLL1", "JAG1", "KITLG", "FGF2",
             "BMP2", "SEMA3A", "ANGPT1"),
  receptor = c("TGFBR1", "TGFBR2", "EGFR", "EGFR", "KDR", "FLT1", "PDGFRA",
               "PDGFRB", "CXCR4", "CXCR3", "CXCR3", "CCR2", "CCR5", "IL6R",
               "IL1R1", "TNFRSF1A", "FZD5", "NOTCH1", "NOTCH2", "KIT", "FGFR1",
               "BMPR1A", "PLXNA1", "TEK"),
  pathway = c("TGFb", "TGFb", "EGF", "EGF", "VEGF", "VEGF", "PDGF", "PDGF",
              "Chemokine", "Chemokine", "Chemokine", "Chemokine", "Chemokine",
              "Interleukin", "Interleukin", "TNF", "WNT", "NOTCH", "NOTCH",
              "KIT", "FGF", "BMP", "SEMA", "ANGPT"),
  stringsAsFactors = FALSE
)

xs_valid_groups <- function(labels) {
  labels <- as.character(labels)
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("Every cell must have a non-empty grouping label for this analysis.")
  factor(labels, levels = xs_natural_levels(labels))
}

xs_row_variances <- function(mat) {
  if (ncol(mat) < 2L) stop("At least two cells are needed to estimate expression variance.")
  means <- Matrix::rowMeans(mat)
  vars <- (Matrix::rowMeans(mat^2) - means^2) * ncol(mat) / (ncol(mat) - 1L)
  stats::setNames(pmax(as.numeric(vars), 0), rownames(mat))
}

xs_match_panel_symbols <- function(symbols, genes) {
  # Exact matches take precedence. Case-only matching accommodates mouse
  # capitalization; ambiguous case collisions are never resolved arbitrarily.
  result <- genes[match(symbols, genes)]
  upper <- toupper(genes)
  unique_case <- !duplicated(upper) & !duplicated(upper, fromLast = TRUE)
  missing <- is.na(result)
  result[missing] <- genes[unique_case][match(toupper(symbols[missing]), upper[unique_case])]
  result
}

xs_lr_scores <- function(obj, group_by = "seurat_clusters", pairs = XS_LR_PAIRS,
                         k = 12L) {
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("Grouping column is not available.")
  gr <- xs_valid_groups(md[[group_by]])
  if (!all(c("ligand", "receptor") %in% names(pairs)))
    stop("The pair table must contain ligand and receptor columns.")
  if (anyNA(pairs$ligand) || anyNA(pairs$receptor) ||
      any(!nzchar(trimws(pairs$ligand))) || any(!nzchar(trimws(pairs$receptor))))
    stop("Ligand and receptor names must not be missing or empty.")
  if (!"pathway" %in% names(pairs)) pairs$pathway <- "custom"
  mat <- xs_get_data(xs_ensure_normalized(obj))
  pairs$ligand <- xs_match_panel_symbols(as.character(pairs$ligand), rownames(mat))
  pairs$receptor <- xs_match_panel_symbols(as.character(pairs$receptor), rownames(mat))
  pairs <- unique(pairs[!is.na(pairs$ligand) & !is.na(pairs$receptor), , drop = FALSE])
  if (!nrow(pairs)) return(data.frame(note =
    "No ligand-receptor pairs overlap the targeted gene panel."))
  mat <- mat[unique(c(pairs$ligand, pairs$receptor)), , drop = FALSE]
  lev <- levels(gr)
  avg <- matrix(vapply(lev, function(z) Matrix::rowMeans(mat[, gr == z, drop = FALSE]),
                numeric(nrow(mat))), nrow = nrow(mat),
                dimnames = list(rownames(mat), lev))
  sample_ids <- if ("sample" %in% names(md)) md$sample else NULL
  idx <- xs_knn_index(cbind(md$center_x, md$center_y), k, sample_ids)
  adj <- matrix(0, length(lev), length(lev), dimnames = list(lev, lev))
  for (i in seq_len(nrow(idx))) {
    a <- as.integer(gr[i]); b <- as.integer(gr[idx[i, ]])
    for (bb in b) adj[a, bb] <- adj[a, bb] + 1
  }
  adj <- adj / pmax(rowSums(adj), 1)
  ans <- lapply(seq_len(nrow(pairs)), function(i) {
    expand <- expand.grid(source = lev, target = lev, stringsAsFactors = FALSE)
    li <- avg[pairs$ligand[i], expand$source]
    re <- avg[pairs$receptor[i], expand$target]
    ai <- adj[cbind(match(expand$source, lev), match(expand$target, lev))]
    transform(expand, ligand = pairs$ligand[i], receptor = pairs$receptor[i],
              pathway = pairs$pathway[i], ligand_mean = li, receptor_mean = re,
              spatial_adjacency = ai, score = li * re * ai)
  })
  ans <- do.call(rbind, ans)
  ans[order(ans$score, decreasing = TRUE), ]
}

xs_gene_network <- function(obj, n_genes = 30L, threshold = 0.35) {
  if (length(n_genes) != 1L || !is.finite(n_genes) || n_genes < 2)
    stop("Select at least two genes for a co-expression network.")
  if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0 || threshold > 1)
    stop("The correlation threshold must be between zero and one.")
  mat <- xs_get_data(xs_ensure_normalized(obj))
  vars <- xs_row_variances(mat)
  vars <- vars[is.finite(vars) & vars > .Machine$double.eps]
  if (length(vars) < 2L) stop("At least two genes must have variable expression.")
  genes <- names(sort(vars, decreasing = TRUE))[seq_len(min(as.integer(n_genes), length(vars)))]
  mat <- as.matrix(mat[genes, , drop = FALSE])
  cr <- stats::cor(t(mat[genes, , drop = FALSE]), method = "spearman")
  cr[lower.tri(cr, diag = TRUE)] <- NA
  ij <- which(abs(cr) >= threshold, arr.ind = TRUE)
  if (!nrow(ij)) return(data.frame(source = character(), target = character(),
                                   correlation = numeric()))
  out <- data.frame(source = rownames(cr)[ij[, 1]], target = colnames(cr)[ij[, 2]],
                    correlation = cr[ij], stringsAsFactors = FALSE)
  out[order(abs(out$correlation), decreasing = TRUE), , drop = FALSE]
}

xs_enrich_go <- function(genes, species = "human", ontology = "BP", universe = NULL) {
  if (is.null(universe) || !length(universe))
    stop("GO enrichment requires the measured gene panel as its background universe.")
  genes <- intersect(unique(genes), unique(universe))
  if (!length(genes)) stop("No selected marker genes overlap the measured panel.")
  pkg <- if (identical(species, "mouse")) "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace("clusterProfiler", quietly = TRUE) ||
      !requireNamespace(pkg, quietly = TRUE))
    stop("clusterProfiler and the selected organism annotation package are required.")
  org <- getExportedValue(pkg, pkg)
  x <- clusterProfiler::enrichGO(
    gene = unique(genes), OrgDb = org, keyType = "SYMBOL",
    ont = ontology, universe = unique(universe),
    pAdjustMethod = "BH", readable = TRUE
  )
  as.data.frame(x)
}

xs_palette <- function(n) grDevices::hcl.colors(max(1, n), "Dynamic")

xs_umap_plot <- function(obj, group_by = "seurat_clusters", feature = NULL,
                         split_by = NULL, title = NULL, point_size = 0.7, labels = FALSE) {
  if (!"umap" %in% names(obj@reductions)) return(NULL)
  emb <- Seurat::Embeddings(obj, "umap")
  if (ncol(emb) < 2L)
    stop("The UMAP reduction must contain at least two dimensions.")
  # Reduction keys are not guaranteed to be UMAP_ across Seurat versions or
  # imported objects (for example, they may be umap_ or ALT_). Standardize a
  # plotting copy instead of referring to hard-coded embedding column names.
  xy <- data.frame(xs_dim_1 = emb[, 1], xs_dim_2 = emb[, 2],
                   row.names = rownames(emb), check.names = FALSE)
  md <- obj[[]][rownames(emb), , drop = FALSE]
  axis_names <- colnames(emb)[1:2]
  if (!is.null(split_by) && nzchar(split_by)) {
    if (!split_by %in% names(md)) stop("The selected UMAP split field is not available.")
    split_values <- as.character(md[[split_by]])
    if (anyNA(split_values) || any(!nzchar(trimws(split_values))))
      stop("Every cell needs a non-empty value in the selected UMAP split field.")
    xy$xs_split <- factor(split_values, levels = xs_natural_levels(split_values))
  }
  continuous <- !is.null(feature) && (feature %in% rownames(obj) ||
    (feature %in% names(md) && is.numeric(md[[feature]])))
  if (continuous) {
    xy$value <- if (feature %in% rownames(obj))
      as.numeric(xs_get_data(obj)[feature, rownames(emb)]) else md[[feature]]
    p <- ggplot(xy, aes(x = xs_dim_1, y = xs_dim_2, color = value)) +
      geom_point(size = point_size, alpha = 0.85) +
      scale_color_viridis_c() + labs(color = feature)
  } else {
    if (!group_by %in% names(md)) {
      group_by <- if ("seurat_clusters" %in% names(md)) "seurat_clusters" else
        if ("orig.ident" %in% names(md)) "orig.ident" else
          stop("No requested grouping column is available for the UMAP plot.")
    }
    xy$value <- factor(md[[group_by]], levels = xs_natural_levels(md[[group_by]]))
    p <- ggplot(xy, aes(x = xs_dim_1, y = xs_dim_2, color = value)) +
      geom_point(size = point_size, alpha = 0.85) +
      scale_color_manual(values = xs_palette(nlevels(xy$value))) +
      labs(color = group_by)
  }
  if (isTRUE(labels) && !continuous) {
    by <- c("value", intersect("xs_split", names(xy)))
    lab <- stats::aggregate(xy[c("xs_dim_1", "xs_dim_2")], xy[by], stats::median)
    p <- p + ggrepel::geom_label_repel(data = lab, aes(xs_dim_1, xs_dim_2, label = value),
      inherit.aes = FALSE, color = "#182635", fill = "white", alpha = .85, size = 3,
      seed = 1234, max.overlaps = Inf, min.segment.length = 0)
  }
  if ("xs_split" %in% names(xy))
    p <- p + facet_wrap(~xs_split, scales = "fixed")
  p + coord_equal() + theme_classic(base_size = 12) +
    labs(title = title %||% "UMAP", x = axis_names[1], y = axis_names[2])
}

xs_spatial_plot <- function(ds, obj = ds$object, group_by = "seurat_clusters",
                            feature = NULL, channel = NULL, show_image = TRUE,
                            image_opacity = 0.65, point_size = 0.8,
                            show_boundaries = FALSE, border_size = 0.12,
                            crop = NULL, molecule_genes = NULL,
                            molecule_max = 10000L, dark = FALSE,
                            title = NULL) {
  md <- obj[[]]
  cells <- rownames(md)
  df <- data.frame(cell = cells, x = md$center_x, y = md$center_y,
                   stringsAsFactors = FALSE)
  if ("sample" %in% names(md)) df$sample <- factor(md$sample)
  continuous <- !is.null(feature) && (feature %in% rownames(obj) ||
    (feature %in% names(md) && is.numeric(md[[feature]])))
  if (continuous) df$value <- if (feature %in% rownames(obj))
    as.numeric(xs_get_data(obj)[feature, cells]) else as.numeric(md[[feature]])
  else {
    group_by <- if (group_by %in% names(md)) group_by else
      if ("seurat_clusters" %in% names(md)) "seurat_clusters" else "orig.ident"
    df$value <- factor(md[[group_by]])
  }
  bg <- if (dark) "#07111f" else "white"
  fg <- if (dark) "#e6edf7" else "#17212b"
  p <- ggplot()
  context_images <- ds$context_images %||% list()
  channels <- c(names(ds$images), names(context_images))
  if (length(channel) != 1L || is.na(channel) || !channel %in% channels)
    channel <- if (length(channels)) channels[1] else NULL
  context_drawn <- FALSE
  if (show_image && length(context_images) && channel %in% names(context_images)) {
    rr <- context_images[[channel]]$data
    if (!is.null(rr) && nrow(rr)) {
      if ("sample" %in% names(rr) && "sample" %in% names(df)) {
        rr <- rr[as.character(rr$sample) %in% levels(df$sample), , drop = FALSE]
        rr$sample <- factor(rr$sample, levels = levels(df$sample))
      }
    }
    if (!is.null(rr) && nrow(rr)) {
      if (!all(c("tile_width", "tile_height") %in% names(rr))) {
        rr$tile_width <- ave(rr$x, rr$sample %||% rep("sample_1", nrow(rr)),
                             FUN = function(x) min(diff(sort(unique(x))), na.rm = TRUE))
        rr$tile_height <- ave(rr$y, rr$sample %||% rep("sample_1", nrow(rr)),
                              FUN = function(x) min(diff(sort(unique(x))), na.rm = TRUE))
      }
      p <- p + geom_tile(data = rr,
                         aes(x = x, y = y, fill = value,
                             width = tile_width, height = tile_height),
                         inherit.aes = FALSE, alpha = image_opacity) +
        scale_fill_viridis_c(option = "magma", limits = c(0, 1),
                             guide = "none", na.value = bg)
      context_drawn <- TRUE
    }
  }
  if (show_image && length(ds$images) && channel %in% names(ds$images)) {
    im <- ds$images[[channel]]
    ex <- ds$extents[[channel]]
    rr <- xs_image_opacity_raster(im$raster, image_opacity)
    p <- p + annotation_raster(rr, ex$xmin, ex$xmax, ex$ymin, ex$ymax,
                               interpolate = TRUE)
  }
  b <- ds$boundaries
  uses_fill <- FALSE
  boundary_cells <- character()
  if (show_boundaries && !is.null(b)) {
    if (inherits(b, "sf")) {
      bi <- which(b$cell %in% cells)
      b <- sf::st_sf(cell = b$cell[bi], geometry = sf::st_geometry(b)[bi])
    } else if (all(c("cell", "x", "y") %in% names(b))) {
      b <- b[b$cell %in% cells, , drop = FALSE]
    } else stop("Boundary data must contain cell IDs and valid polygon coordinates.")
    uses_fill <- nrow(b) > 0L
  }
  if (uses_fill) {
    if (context_drawn) {
      if (!requireNamespace("ggnewscale", quietly = TRUE))
        stop("Drawing boundaries over a context raster requires package 'ggnewscale'.")
      p <- p + ggnewscale::new_scale_fill()
    }
    if (inherits(b, "sf")) {
      # Reconstruct explicitly after subsetting. On some sf/Seurat version
      # combinations, `[.sf` leaves the geometry list without its sfc class.
      # Building a fresh sf object keeps the geometry column valid.
      b$value <- df$value[match(b$cell, df$cell)]
      if ("sample" %in% names(df)) b$sample <- df$sample[match(b$cell, df$cell)]
      p <- p + geom_sf(data = b, aes(fill = value), color = fg,
                       linewidth = border_size, alpha = 0.75, inherit.aes = FALSE, show.legend = TRUE)
    } else if (all(c("cell", "x", "y") %in% names(b))) {
      b$value <- df$value[match(b$cell, df$cell)]
      if ("sample" %in% names(df)) b$sample <- df$sample[match(b$cell, df$cell)]
      p <- p + geom_polygon(data = b, aes(x, y, group = cell, fill = value),
                            color = fg, linewidth = border_size, alpha = 0.75, show.legend = TRUE)
    }
    boundary_cells <- unique(b$cell)
  }
  # Boundary files may cover only a z-plane/ROI or have been preview-capped.
  # Keep every other retained cell visible instead of silently dropping it.
  points <- df[!df$cell %in% boundary_cells, , drop = FALSE]
  if (nrow(points)) {
    p <- p + geom_point(data = points, aes(x, y, color = value),
                        size = point_size, alpha = 0.9, show.legend = TRUE)
  }
  if (continuous) {
    value_limits <- if (any(is.finite(df$value))) range(df$value, na.rm = TRUE) else c(0, 1)
    if (uses_fill) p <- p + scale_fill_viridis_c(option = "magma", na.value = "grey60",
      limits = value_limits) +
      labs(fill = feature)
    if (nrow(points)) p <- p + scale_color_viridis_c(option = "magma", na.value = "grey60",
      limits = value_limits) +
      labs(color = feature)
  } else {
    lev <- levels(factor(df$value))
    pal <- stats::setNames(xs_palette(length(lev)), lev)
    if (uses_fill) p <- p + scale_fill_manual(values = pal, limits = lev, drop = FALSE, na.value = "grey60") +
      labs(fill = group_by)
    if (nrow(points)) p <- p + scale_color_manual(values = pal, limits = lev, drop = FALSE, na.value = "grey60") +
      labs(color = group_by)
  }
  has_crop <- !is.null(crop) && length(crop) > 0L
  if (has_crop && (!is.numeric(crop) || length(crop) != 4L || any(!is.finite(crop))))
    stop("Enter four finite numeric coordinates for the crop.")
  if (has_crop && (crop[1] >= crop[2] || crop[3] >= crop[4]))
    stop("Crop minimum coordinates must be smaller than maximum coordinates.")
  if (!is.null(ds$molecules) && length(molecule_genes)) {
    mm <- ds$molecules[ds$molecules$gene %in% molecule_genes, , drop = FALSE]
    mm <- mm[is.finite(mm$x) & is.finite(mm$y), , drop = FALSE]
    if (has_crop) mm <- mm[mm$x >= crop[1] & mm$x <= crop[2] &
      mm$y >= crop[3] & mm$y <= crop[4], , drop = FALSE]
    if (nrow(mm)) {
      if (!requireNamespace("ggnewscale", quietly = TRUE))
        stop("Molecule overlays require the 'ggnewscale' package.")
      if (length(molecule_max) != 1L || !is.finite(molecule_max) || molecule_max < 1)
        stop("The molecule preview limit must be at least one.")
      # Deterministic thinning keeps redraws and individual/bulk exports equal
      # and does not change the RNG state used by other analyses.
      if (nrow(mm) > molecule_max) mm <- mm[unique(as.integer(round(
        seq(1, nrow(mm), length.out = as.integer(molecule_max))))), , drop = FALSE]
      p <- p + ggnewscale::new_scale_color()
      p <- p + geom_point(data = mm, aes(x, y, color = gene), inherit.aes = FALSE,
                          shape = 4, stroke = 0.35, size = 0.6, alpha = 0.75) +
        scale_color_manual(
          values = stats::setNames(xs_palette(length(unique(mm$gene))),
                                   sort(unique(mm$gene))), name = "Molecules")
    }
  }
  use_sf <- uses_fill && inherits(b, "sf")
  multi_sample <- "sample" %in% names(df) && nlevels(df$sample) > 1L &&
    !length(ds$images)
  if (multi_sample) {
    # Identical axes and a fixed aspect preserve distances in microns across
    # samples. Free XY scales can make physically different shapes look alike.
    p <- p + facet_wrap(~sample, scales = "fixed", nrow = 1)
  }
  xl <- if (has_crop) crop[1:2] else NULL
  yl <- if (has_crop) crop[3:4] else NULL
  p <- if (use_sf) p + coord_sf(xlim = xl, ylim = yl, expand = FALSE, datum = NA) else
    p + coord_fixed(xlim = xl, ylim = yl, expand = FALSE)
  p + theme_void(base_size = 12) +
    theme(plot.background = element_rect(fill = bg, color = NA),
          panel.background = element_rect(fill = bg, color = NA),
          plot.title = element_text(color = fg, face = "bold"),
          legend.text = element_text(color = fg),
          legend.title = element_text(color = fg),
          legend.background = element_rect(fill = bg, color = NA),
          strip.background = element_rect(fill = bg, color = fg, linewidth = 0.2),
          strip.text = element_text(color = fg, face = "bold")) +
    labs(title = title %||% if (continuous) paste("Spatial", feature) else
      paste("Spatial", group_by))
}

xs_qc_hist_plot <- function(obj) {
  z <- xs_qc_metrics(obj)
  ggplot(z, aes(transcripts)) +
    geom_histogram(bins = 50, fill = "#18a6a6", color = "white") +
    geom_vline(xintercept = stats::median(z$transcripts), color = "#e05263",
               linewidth = 1) +
    theme_classic(base_size = 12) +
    labs(title = "Transcripts per cell", x = "Transcripts", y = "Cells")
}

xs_qc_scatter_plot <- function(obj) {
  z <- xs_qc_metrics(obj)
  ggplot(z, aes(transcripts, genes, color = cell_area)) +
    geom_point(size = 0.8, alpha = 0.7) + scale_x_continuous(trans = "log1p") +
    scale_color_viridis_c(na.value = "#18a6a6") + theme_classic(base_size = 12) +
    labs(title = "Cell quality", x = "Transcripts (log1p; includes zero-count cells)",
         y = "Detected genes", color = "Cell area (µm²)")
}

xs_qc_violin_plot <- function(obj, show_points = FALSE) {
  md <- obj[[]]
  features <- intersect(c("nCount_Xenium", "nFeature_Xenium", "percent_mito",
                          "volume", "solidity", "DAPI_raw"), names(md))
  features <- features[vapply(md[features], function(x)
    is.numeric(x) && any(is.finite(x)), logical(1))]
  if (!length(features)) return(NULL)
  for (feature in features) obj[[feature]] <- as.numeric(md[[feature]])
  group <- if ("condition" %in% names(md)) "condition" else
    if ("sample" %in% names(md)) "sample" else "orig.ident"
  Seurat::VlnPlot(obj, features = features, group.by = group,
                  pt.size = if (isTRUE(show_points)) 0.15 else 0,
                  combine = TRUE, ncol = min(3L, length(features))) &
    theme_classic(base_size = 11) &
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

# Volcano: the shared SpatioProfiler style (R/davis_common.R; up red, down blue).
xs_marker_volcano <- function(markers, cluster = NULL) {
  if (is.null(markers) || !nrow(markers)) return(NULL)
  z <- markers
  if (!is.null(cluster) && "cluster" %in% names(z))
    z <- z[as.character(z$cluster) == as.character(cluster), , drop = FALSE]
  fc <- if ("avg_log2FC" %in% names(z)) "avg_log2FC" else
    xs_pick_col(names(z), c("avg_logFC", "log2FoldChange", "logFC"))
  pv <- if ("p_val_adj" %in% names(z)) "p_val_adj" else xs_pick_col(names(z), c("FDR", "padj", "p_val"))
  davis_volcano(z, logfc = fc, pval = pv, gene = "gene", lfc_cut = 0.25, p_cut = 0.05,
                title = paste("Marker volcano", cluster %||% "all clusters"),
                xlab = "Average log2 fold-change")
}

xs_niche_heatmap <- function(niche_result) {
  if (is.null(niche_result)) return(NULL)
  z <- as.data.frame(as.table(niche_result$centers))
  names(z) <- c("Niche", "Group", "Fraction")
  ggplot(z, aes(Group, Niche, fill = Fraction)) + geom_tile() +
    scale_fill_viridis_c() + theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Cell-type/cluster composition of spatial niches")
}

xs_network_plot <- function(edges, title = "Network", max_edges = 100L,
                            seed = 1234L) {
  if (is.null(edges) || !nrow(edges) || !all(c("source", "target") %in% names(edges)))
    return(NULL)
  z <- utils::head(edges, max_edges)
  g <- igraph::graph_from_data_frame(z, directed = FALSE)
  set.seed(seed)
  lay <- igraph::layout_with_fr(g)
  nodes <- data.frame(name = igraph::V(g)$name, x = lay[, 1], y = lay[, 2])
  ee <- igraph::as_data_frame(g, what = "edges")
  ee$x <- nodes$x[match(ee$from, nodes$name)]; ee$y <- nodes$y[match(ee$from, nodes$name)]
  ee$xend <- nodes$x[match(ee$to, nodes$name)]; ee$yend <- nodes$y[match(ee$to, nodes$name)]
  ggplot() +
    geom_segment(data = ee, aes(x, y, xend = xend, yend = yend),
                 color = "#8ba3b8", alpha = 0.6) +
    geom_point(data = nodes, aes(x, y), color = "#18a6a6", size = 4) +
    geom_text(data = nodes, aes(x, y, label = name), nudge_y = 0.08, size = 3) +
    theme_void() + labs(title = title)
}
