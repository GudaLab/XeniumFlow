# =============================================================================
# davis_methods.R  (shared by the imaging-based SpatioProfiler apps: XeniumFlow,
# CosmxFlow and MerscopeFlow)
#
# Analyses ported from VisiumFlow and TetonFlow so that all spatial
# single-cell apps offer them, written once against a Seurat object whose
# metadata holds the cell centroid (center_x, center_y) and the tissue section
# (sample):
#   davis_integrate()          Harmony / CCA / RPCA integration of samples
#   davis_sketch_cluster()     Seurat sketch clustering of very large data
#   davis_subcluster()         re-cluster selected clusters or cell types
#   davis_domains()            BANKSY (or built-in BANKSY-style) spatial domains
#   davis_activity()           pathway (PROGENy) and TF (CollecTRI/DoRothEA)
#                              activity with decoupleR, or Hallmark/own sets
#   davis_gradient()           expression versus distance to a region
#   davis_geary()              Geary's C spatial autocorrelation per gene
#   davis_ripley()             Besag's L function per cell group
#   davis_lr_screen()          spatial ligand-receptor screen (CellChatDB,
#                              built-in or custom pairs; from MerscopeFlow)
#   davis_export_percell()     AnnData (.h5ad), 10x matrices, cell table
#   davis_cell_snapshot()      before / after views (Doublet Review): UMAP and
#   davis_snapshot_plot()      tissue of a per-cell snapshot, coloured and
#   davis_snapshot_counts()    split by any grouping, and the cell counts
# Keep the copies identical: edit one, then copy it to the other apps.
# =============================================================================

`%davis_or%` <- function(x, y) if (is.null(x) || !length(x)) y else x

davis_need <- function(pkg, what) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(what, " needs the '", pkg, "' package. Restart the app to install it automatically, ",
         "or install it with ", if (pkg %in% c("Banksy", "SpatialExperiment", "decoupleR", "progeny",
         "dorothea", "UCell", "SingleCellExperiment", "SummarizedExperiment"))
           paste0("BiocManager::install('", pkg, "')") else paste0("install.packages('", pkg, "')"), ".",
         call. = FALSE)
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Coordinates, expression, neighbours and maps
# ---------------------------------------------------------------------------
davis_sp_coords <- function(obj) {
  md <- obj[[]]
  pick <- function(cands) { hit <- intersect(cands, names(md)); if (length(hit)) hit[[1]] else NA_character_ }
  xc <- pick(c("center_x", "x_centroid", "CenterX_global_px", "x"))
  yc <- pick(c("center_y", "y_centroid", "CenterY_global_px", "y"))
  if (is.na(xc) || is.na(yc)) stop("The object has no cell coordinates (center_x / center_y).")
  out <- data.frame(cell = rownames(md), x = as.numeric(md[[xc]]), y = as.numeric(md[[yc]]),
                    sample = if ("sample" %in% names(md)) as.character(md$sample) else "sample_1",
                    stringsAsFactors = FALSE)
  out$sample[is.na(out$sample) | !nzchar(out$sample)] <- "sample_1"
  out <- out[is.finite(out$x) & is.finite(out$y), , drop = FALSE]
  rownames(out) <- out$cell
  out
}

davis_join_layers <- function(obj, assay = Seurat::DefaultAssay(obj)) {
  a <- obj[[assay]]
  if (inherits(a, "Assay5") && (length(SeuratObject::Layers(a, search = "counts")) > 1L ||
                                length(SeuratObject::Layers(a, search = "data")) > 1L))
    obj[[assay]] <- SeuratObject::JoinLayers(a)
  obj
}

davis_has_data <- function(obj, assay = Seurat::DefaultAssay(obj)) {
  a <- obj[[assay]]
  if (!inherits(a, "Assay5")) return(length(SeuratObject::GetAssayData(a, layer = "data")) > 0L)
  "data" %in% SeuratObject::Layers(a)
}

davis_sp_expr <- function(obj, assay = Seurat::DefaultAssay(obj), cells = NULL) {
  obj <- davis_join_layers(obj, assay)
  m <- if (davis_has_data(obj, assay)) tryCatch(SeuratObject::LayerData(obj, assay = assay, layer = "data"),
                                                error = function(e) NULL) else NULL
  if (is.null(m) || !length(m)) {
    obj <- Seurat::NormalizeData(obj, assay = assay, verbose = FALSE)
    m <- SeuratObject::LayerData(obj, assay = assay, layer = "data")
  }
  if (!is.null(cells)) m <- m[, intersect(cells, colnames(m)), drop = FALSE]
  methods::as(m, "CsparseMatrix")
}

davis_row_vars <- function(m) {
  if (inherits(m, "sparseMatrix")) {
    n <- ncol(m); mu <- Matrix::rowMeans(m)
    stats::setNames(pmax(0, (Matrix::rowSums(m^2) - n * mu^2) / max(1, n - 1)), rownames(m))
  } else stats::setNames(apply(m, 1, stats::var), rownames(m))
}

davis_top_variable <- function(m, n = 2000L) {
  v <- davis_row_vars(m)
  names(sort(v[is.finite(v) & v > 0], decreasing = TRUE))[seq_len(min(n, sum(is.finite(v) & v > 0)))]
}

# k nearest neighbours within each tissue section: list(idx, dist), rows in
# the order of coords.
davis_knn <- function(coords, k = 15L) {
  davis_need("FNN", "Spatial neighbours")
  n <- nrow(coords)
  idx <- matrix(NA_integer_, n, k); dst <- matrix(NA_real_, n, k)
  for (rows in split(seq_len(n), coords$sample)) {
    kk <- min(k, length(rows) - 1L)
    if (kk < 1L) next
    nn <- FNN::get.knn(as.matrix(coords[rows, c("x", "y")]), k = kk)
    idx[rows, seq_len(kk)] <- matrix(rows[as.vector(nn$nn.index)], nrow = length(rows))
    dst[rows, seq_len(kk)] <- nn$nn.dist
  }
  list(idx = idx, dist = dst)
}

davis_sp_map <- function(coords, values, title = NULL, legend = NULL, point_size = 0.4, palette = NULL) {
  df <- data.frame(x = coords$x, y = coords$y, sample = coords$sample, value = values[coords$cell])
  p <- ggplot2::ggplot(df, ggplot2::aes(x, y, colour = value)) +
    ggplot2::geom_point(size = point_size, stroke = 0) +
    ggplot2::scale_y_reverse() + ggplot2::labs(x = NULL, y = NULL, colour = legend, title = title) +
    davis_theme(11) + ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
  p <- if (length(unique(df$sample)) > 1L) p + ggplot2::facet_wrap(~sample, scales = "free") else p + ggplot2::coord_fixed()
  if (is.numeric(df$value)) {
    p + ggplot2::scale_colour_viridis_c()
  } else {
    lv <- if (is.factor(df$value)) levels(df$value) else sort(unique(as.character(df$value)))
    p + ggplot2::scale_colour_manual(values = stats::setNames(palette %davis_or% davis_palette(length(lv)), lv)) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3)))
  }
}

davis_feature_maps <- function(coords, scores, ncol = 3L, title = NULL) {
  long <- do.call(rbind, lapply(colnames(scores), function(f)
    data.frame(x = coords$x, y = coords$y, feature = f, value = scores[coords$cell, f])))
  long$feature <- factor(long$feature, levels = colnames(scores))
  ggplot2::ggplot(long, ggplot2::aes(x, y, colour = value)) +
    ggplot2::geom_point(size = 0.3, stroke = 0) + ggplot2::coord_fixed() + ggplot2::scale_y_reverse() +
    ggplot2::facet_wrap(~feature, ncol = ncol) + ggplot2::scale_colour_viridis_c(name = "Score") +
    ggplot2::labs(x = NULL, y = NULL, title = title) + davis_theme(10) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
}

# Wilcoxon markers of each group against the rest (Seurat).
davis_group_markers <- function(obj, labels, max_cells = 2000L) {
  if (!davis_has_data(obj)) obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  Seurat::Idents(obj) <- factor(labels[colnames(obj)])
  out <- tryCatch(Seurat::FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25,
                                        max.cells.per.ident = max_cells, verbose = FALSE),
                  error = function(e) { message("Markers could not be computed: ", conditionMessage(e)); data.frame() })
  if (nrow(out) && !"gene" %in% names(out)) out$gene <- rownames(out)
  rownames(out) <- NULL
  out
}

# ---------------------------------------------------------------------------
# Sample integration (Normalization and PCA page)
# ---------------------------------------------------------------------------
# Adds a "harmony" or "integrated" reduction next to "pca" and returns the
# object; obj@misc$davis_reduction names the reduction clustering should use.
davis_integrate <- function(obj, method = c("none", "harmony", "cca", "rpca"), batch_col = "sample",
                            dims = 30L, progress = NULL) {
  method <- match.arg(method)
  report <- function(x) if (is.function(progress)) progress(x)
  obj@misc$davis_reduction <- "pca"
  obj@misc$davis_integration <- "none"
  if (method == "none") return(obj)
  md <- obj[[]]
  if (!batch_col %in% names(md)) stop("The batch column '", batch_col, "' is not in the cell metadata.")
  batches <- as.character(md[[batch_col]])
  if (length(unique(batches[!is.na(batches)])) < 2L)
    stop("Integration needs at least two values in '", batch_col, "'. Load several samples or choose another column.")
  pcs <- Seurat::Embeddings(obj, "pca")
  dims <- seq_len(min(as.integer(dims), ncol(pcs)))
  if (method == "harmony") {
    davis_need("harmony", "Harmony integration")
    report("Integrate samples with Harmony")
    emb <- harmony::RunHarmony(pcs[, dims, drop = FALSE], meta_data = data.frame(batch = batches, row.names = rownames(pcs)),
                               vars_use = "batch", verbose = FALSE)
    emb <- as.matrix(emb)
    if (nrow(emb) != nrow(pcs)) emb <- t(emb)
    rownames(emb) <- rownames(pcs); colnames(emb) <- paste0("harmony_", seq_len(ncol(emb)))
    obj[["harmony"]] <- Seurat::CreateDimReducObject(embeddings = emb, key = "harmony_",
                                                     assay = Seurat::DefaultAssay(obj))
    obj@misc$davis_reduction <- "harmony"
  } else {
    assay <- Seurat::DefaultAssay(obj)
    if (identical(assay, "SCT")) stop("CCA and RPCA integration work on LogNormalize data here; use Harmony with SCTransform.")
    report(paste("Integrate samples with", toupper(method)))
    feats <- intersect(rownames(Seurat::Loadings(obj, "pca")), rownames(obj[[assay]]))
    obj[[assay]] <- split(obj[[assay]], f = batches)
    fun <- if (method == "cca") Seurat::CCAIntegration else Seurat::RPCAIntegration
    k_weight <- min(100L, max(10L, min(table(batches)) - 1L))
    obj <- Seurat::IntegrateLayers(obj, method = fun, orig.reduction = "pca", new.reduction = "integrated",
                                   features = feats, dims = dims, k.weight = k_weight, verbose = FALSE)
    obj[[assay]] <- SeuratObject::JoinLayers(obj[[assay]])
    obj@misc$davis_reduction <- "integrated"
  }
  obj@misc$davis_integration <- paste(method, "by", batch_col)
  obj
}

davis_reduction <- function(obj) {
  r <- obj@misc$davis_reduction %davis_or% "pca"
  if (!r %in% names(obj@reductions)) "pca" else r
}

# ---------------------------------------------------------------------------
# Sketch clustering (Clustering and UMAP page)
# ---------------------------------------------------------------------------
# Clusters a leverage-score sketch of n cells and projects clusters and UMAP to
# every cell (Seurat v5 sketch workflow, Hao et al. 2024).
davis_sketch_cluster <- function(obj, n_cells = 50000L, dims = 20L, k = 20L, resolution = 0.5,
                                 algorithm = 1L, min_dist = 0.3, seed = 1234L, progress = NULL) {
  report <- function(x) if (is.function(progress)) progress(x)
  assay <- Seurat::DefaultAssay(obj)
  if (identical(assay, "SCT")) stop("Sketch clustering works on LogNormalize data; choose LogNormalize on Normalization and PCA.")
  n_cells <- as.integer(n_cells)
  if (ncol(obj) <= n_cells) stop("The data have ", ncol(obj), " cells, no more than the sketch size; use normal clustering.")
  set.seed(seed)
  report(paste("Sketch", n_cells, "representative cells (leverage score)"))
  # The sketch lives in a copy; the returned object keeps its own assay, its
  # full-data "pca" and gains only seurat_clusters and a projected "umap".
  sk <- Seurat::SketchData(obj, assay = assay, ncells = n_cells, method = "LeverageScore",
                           sketched.assay = "davis_sketch", seed = seed, verbose = FALSE)
  Seurat::DefaultAssay(sk) <- "davis_sketch"
  report("Variable genes, scaling and PCA of the sketch")
  sk <- Seurat::FindVariableFeatures(sk, nfeatures = min(2000L, nrow(sk)), verbose = FALSE)
  sk <- Seurat::ScaleData(sk, verbose = FALSE)
  npcs <- max(as.integer(dims), 10L)
  sk <- Seurat::RunPCA(sk, npcs = min(npcs, length(Seurat::VariableFeatures(sk)) - 1L, n_cells - 1L),
                       reduction.name = "pca.sketch", reduction.key = "PCsketch_", verbose = FALSE)
  use <- seq_len(min(as.integer(dims), ncol(Seurat::Embeddings(sk, "pca.sketch"))))
  report("Cluster the sketch")
  sk <- Seurat::FindNeighbors(sk, reduction = "pca.sketch", dims = use, k.param = k, verbose = FALSE)
  sk <- Seurat::FindClusters(sk, resolution = resolution, algorithm = algorithm, random.seed = seed, verbose = FALSE)
  sk <- Seurat::RunUMAP(sk, reduction = "pca.sketch", dims = use, n.neighbors = k, min.dist = min_dist,
                        return.model = TRUE, reduction.name = "umap.sketch", reduction.key = "UMAPsketch_",
                        seed.use = seed, verbose = FALSE)
  report("Project clusters and UMAP to every cell")
  before <- names(sk@reductions)
  sk <- Seurat::ProjectData(sk, assay = assay, full.reduction = "pca.sketch.full", sketched.assay = "davis_sketch",
                            sketched.reduction = "pca.sketch", umap.model = "umap.sketch", dims = use,
                            refdata = list(davis_sketch_cluster = "seurat_clusters"), verbose = FALSE)
  umap_name <- setdiff(names(sk@reductions), before)
  umap_name <- umap_name[grepl("umap", umap_name, ignore.case = TRUE)][1]
  if (is.na(umap_name)) stop("Seurat ProjectData did not return a projected UMAP.")
  cl <- as.character(sk$davis_sketch_cluster)[match(colnames(obj), colnames(sk))]
  emb <- Seurat::Embeddings(sk, umap_name)[colnames(obj), 1:2, drop = FALSE]
  colnames(emb) <- c("umap_1", "umap_2")
  rm(sk)
  lv <- sort(unique(as.integer(cl)))
  obj$seurat_clusters <- factor(cl, levels = as.character(lv))
  Seurat::Idents(obj) <- obj$seurat_clusters
  obj[["umap"]] <- Seurat::CreateDimReducObject(embeddings = emb, key = "umap_", assay = assay)
  obj@misc$davis_sketch <- list(cells = n_cells, dims = use, resolution = resolution, algorithm = algorithm)
  obj
}

# ---------------------------------------------------------------------------
# Subclustering
# ---------------------------------------------------------------------------
davis_subcluster <- function(obj, group_col, groups, method = "LogNormalize", nfeatures = 2000L,
                             npcs = 30L, dims = 20L, k = 20L, resolution = 0.5, algorithm = 1L,
                             min_dist = 0.3, seed = 1234L, find_markers = TRUE, progress = NULL) {
  report <- function(x) if (is.function(progress)) progress(x)
  md <- obj[[]]
  if (!group_col %in% names(md)) stop("The grouping '", group_col, "' is not in the cell metadata.")
  cells <- rownames(md)[as.character(md[[group_col]]) %in% as.character(groups)]
  if (length(cells) < 30L) stop("The selected groups hold ", length(cells), " cells; subclustering needs at least 30.")
  report(paste("Subset", length(cells), "cells"))
  sub <- subset(obj, cells = cells)
  counts_assay <- setdiff(names(sub@assays), c("SCT", "sketch", "davis_sketch"))[1]
  sub <- davis_join_layers(sub, counts_assay)
  Seurat::DefaultAssay(sub) <- counts_assay
  for (a in setdiff(names(sub@assays), counts_assay)) sub[[a]] <- NULL
  sub@reductions <- list(); sub@graphs <- list()
  # Drop the parent's scaled data so the subset is scaled on its own genes.
  if ("scale.data" %in% SeuratObject::Layers(sub[[counts_assay]]))
    sub[[counts_assay]]$scale.data <- NULL
  set.seed(seed)
  if (identical(method, "SCTransform")) {
    report("SCTransform the subset")
    sub <- Seurat::SCTransform(sub, assay = counts_assay, verbose = FALSE,
                               variable.features.n = min(nfeatures, nrow(sub)))
  } else {
    report("LogNormalize, variable genes and scaling")
    sub <- Seurat::NormalizeData(sub, verbose = FALSE)
    sub <- Seurat::FindVariableFeatures(sub, nfeatures = min(nfeatures, nrow(sub)), verbose = FALSE)
    sub <- Seurat::ScaleData(sub, verbose = FALSE)
  }
  feats <- Seurat::VariableFeatures(sub)
  pcmax <- max(2L, min(as.integer(npcs), length(feats) - 1L, ncol(sub) - 1L))
  report(paste("PCA with", pcmax, "components"))
  sub <- Seurat::RunPCA(sub, features = feats, npcs = pcmax, verbose = FALSE)
  use <- seq_len(min(as.integer(dims), pcmax))
  report("Neighbours, clusters and UMAP of the subset")
  sub <- Seurat::FindNeighbors(sub, dims = use, k.param = min(k, ncol(sub) - 1L), verbose = FALSE)
  sub <- Seurat::FindClusters(sub, resolution = resolution, algorithm = algorithm, random.seed = seed, verbose = FALSE)
  sub <- Seurat::RunUMAP(sub, dims = use, n.neighbors = min(k, ncol(sub) - 1L), min.dist = min_dist,
                         seed.use = seed, verbose = FALSE)
  sub$subcluster <- factor(paste0("S", as.character(sub$seurat_clusters)),
                           levels = paste0("S", levels(sub$seurat_clusters)))
  markers <- data.frame()
  if (isTRUE(find_markers) && nlevels(sub$subcluster) > 1L) {
    report("Markers of each subcluster")
    markers <- davis_group_markers(sub, stats::setNames(as.character(sub$subcluster), colnames(sub)))
  }
  label <- paste(paste(groups, collapse = "+"), as.character(sub$subcluster), sep = "_")
  list(object = sub, markers = markers, group_col = group_col, groups = groups,
       labels = stats::setNames(label, colnames(sub)))
}

# ---------------------------------------------------------------------------
# Spatial domains: BANKSY (Singhal et al. 2024) or a built-in BANKSY-style
# neighbourhood-augmented clustering
# ---------------------------------------------------------------------------
davis_domains <- function(obj, method = c("banksy", "builtin"), lambda = 0.8, k = 15L, npcs = 20L,
                          resolution = 0.5, integrate = TRUE, n_genes = 2000L, progress = NULL) {
  method <- match.arg(method)
  report <- function(x) if (is.function(progress)) progress(x)
  coords <- davis_sp_coords(obj)
  report("Normalized expression of variable genes")
  expr <- davis_sp_expr(obj, cells = coords$cell)
  hvg <- intersect(Seurat::VariableFeatures(obj), rownames(expr))
  if (length(hvg) < 50L) hvg <- davis_top_variable(expr, n_genes)
  X <- expr[utils::head(hvg, n_genes), coords$cell, drop = FALSE]
  lambda <- min(1, max(0, as.numeric(lambda)))
  if (method == "banksy") {
    davis_need("Banksy", "BANKSY"); davis_need("SpatialExperiment", "BANKSY")
    report(sprintf("BANKSY neighbourhood matrices (k_geom = %d, lambda = %.2f)", as.integer(k), lambda))
    se <- SpatialExperiment::SpatialExperiment(assays = list(normcounts = as.matrix(X)),
                                               spatialCoords = as.matrix(davis_stagger(coords)))
    SummarizedExperiment::colData(se)$davis_sample <- coords$sample
    se <- Banksy::computeBanksy(se, assay_name = "normcounts", compute_agf = FALSE, k_geom = as.integer(k))
    fa <- names(formals(Banksy::runBanksyPCA))
    args <- list(se = se, use_agf = FALSE, lambda = lambda, npcs = npcs, assay_name = "normcounts")
    if ("group" %in% fa && length(unique(coords$sample)) > 1L) args$group <- "davis_sample"
    if ("seed" %in% fa) args$seed <- 1000
    report("BANKSY PCA")
    se <- do.call(Banksy::runBanksyPCA, args[intersect(names(args), c("se", fa))])
    rd <- SingleCellExperiment::reducedDimNames(se)
    pcs <- SingleCellExperiment::reducedDim(se, rd[grepl("^PCA", rd)][1])
    rm(se)
  } else {
    report("Neighbourhood-augmented expression (built-in BANKSY-style)")
    Xs <- matrix(0, ncol(X), nrow(X), dimnames = list(colnames(X), rownames(X)))
    for (s in unique(coords$sample)) {
      rows <- which(coords$sample == s)
      m <- scale(as.matrix(Matrix::t(X[, rows, drop = FALSE]))); m[!is.finite(m)] <- 0
      Xs[rows, ] <- m
    }
    nn <- davis_knn(coords, k)
    sigma <- apply(nn$dist, 1, stats::median, na.rm = TRUE); sigma[!is.finite(sigma) | sigma <= 0] <- 1
    w <- exp(-(nn$dist^2) / (2 * sigma^2)); w[is.na(w)] <- 0
    n <- nrow(coords)
    keep <- !is.na(as.vector(nn$idx))
    W <- Matrix::sparseMatrix(i = rep(seq_len(n), ncol(nn$idx))[keep], j = as.vector(nn$idx)[keep],
                              x = as.vector(w)[keep], dims = c(n, n))
    rs <- Matrix::rowSums(W); rs[rs == 0] <- 1
    Xn <- as.matrix(Matrix::Diagonal(x = 1 / rs) %*% W %*% Xs)
    feats <- cbind(sqrt(1 - lambda) * Xs, sqrt(lambda) * Xn)
    npcs <- min(npcs, ncol(feats) - 1L, nrow(feats) - 1L)
    report("PCA")
    pcs <- if (requireNamespace("irlba", quietly = TRUE))
      irlba::prcomp_irlba(feats, n = npcs, center = TRUE, scale. = FALSE)$x else stats::prcomp(feats, rank. = npcs)$x
  }
  rownames(pcs) <- coords$cell
  if (isTRUE(integrate) && length(unique(coords$sample)) > 1L && requireNamespace("harmony", quietly = TRUE)) {
    report("Harmony across sections")
    out <- tryCatch(harmony::RunHarmony(pcs, meta_data = data.frame(s = coords$sample, row.names = coords$cell),
                                        vars_use = "s", verbose = FALSE), error = function(e) NULL)
    if (!is.null(out)) { out <- as.matrix(out); if (nrow(out) != nrow(pcs)) out <- t(out); rownames(out) <- rownames(pcs); pcs <- out }
  }
  report("Cluster domains")
  g <- Seurat::FindNeighbors(pcs, k.param = 20, verbose = FALSE, compute.SNN = TRUE)
  cl <- Seurat::FindClusters(g$snn, resolution = resolution, verbose = FALSE)
  dom <- as.integer(as.character(cl[[1]])) + 1L
  lv <- sort(unique(dom))
  domain <- factor(paste0("D", dom), levels = paste0("D", lv))
  names(domain) <- coords$cell
  domain
}

# Several sections side by side, so neighbours never cross sections.
davis_stagger <- function(coords) {
  xy <- as.matrix(coords[, c("x", "y")])
  off <- 0
  for (s in unique(coords$sample)) {
    r <- coords$sample == s
    xy[r, 1] <- xy[r, 1] - min(xy[r, 1]) + off
    off <- max(xy[r, 1]) + 10 * diff(range(coords$x)) + 1
  }
  colnames(xy) <- c("x", "y")
  xy
}

# ---------------------------------------------------------------------------
# Pathway and TF activity (decoupleR, Badia-i-Mompel et al. 2022)
# ---------------------------------------------------------------------------
davis_activity_network <- function(type, species) {
  organism <- if (identical(species, "mouse")) "mouse" else "human"
  if (identical(type, "progeny")) {
    if (requireNamespace("progeny", quietly = TRUE)) {
      e <- new.env(); nm <- if (organism == "mouse") "model_mouse_full" else "model_human_full"
      ok <- tryCatch({ utils::data(list = nm, package = "progeny", envir = e); TRUE }, error = function(err) FALSE)
      if (ok && exists(nm, envir = e)) {
        m <- get(nm, envir = e); m <- m[order(m$pathway, m$p.value), , drop = FALSE]
        m <- do.call(rbind, lapply(split(m, m$pathway), function(d) utils::head(d, 500)))
        return(data.frame(source = as.character(m$pathway), target = as.character(m$gene), mor = m$weight))
      }
    }
    if (requireNamespace("decoupleR", quietly = TRUE)) {
      p <- tryCatch(decoupleR::get_progeny(organism = organism, top = 500), error = function(e) NULL)
      if (!is.null(p)) return(data.frame(source = p$source, target = p$target, mor = p$weight))
    }
    stop("PROGENy needs the 'progeny' package (BiocManager::install('progeny')).")
  }
  if (identical(type, "tf")) {
    if (requireNamespace("decoupleR", quietly = TRUE)) {
      ct <- tryCatch(decoupleR::get_collectri(organism = organism, split_complexes = FALSE),
                     error = function(e) { message("CollecTRI could not be downloaded; using DoRothEA."); NULL })
      if (!is.null(ct) && nrow(ct)) return(data.frame(source = ct$source, target = ct$target, mor = ct$mor))
    }
    if (requireNamespace("dorothea", quietly = TRUE)) {
      e <- new.env(); nm <- if (organism == "mouse") "dorothea_mm" else "dorothea_hs"
      utils::data(list = nm, package = "dorothea", envir = e); d <- get(nm, envir = e)
      d <- d[d$confidence %in% c("A", "B", "C"), , drop = FALSE]
      return(data.frame(source = d$tf, target = d$target, mor = d$mor))
    }
    stop("TF activity needs decoupleR with internet access (CollecTRI) or the 'dorothea' package.")
  }
  stop("Unknown network type: ", type)
}

# Univariate linear model per source: the decoupleR ulm statistic.
davis_ulm <- function(expr, net, minsize = 5L) {
  net <- net[net$target %in% rownames(expr), , drop = FALSE]
  sizes <- table(net$source); sources <- names(sizes)[sizes >= minsize]
  if (!length(sources)) stop("No pathway or TF has at least ", minsize, " target genes in this panel.")
  genes <- rownames(expr)
  W <- matrix(0, length(genes), length(sources), dimnames = list(genes, sources))
  sel <- net$source %in% sources
  W[cbind(match(net$target[sel], genes), match(net$source[sel], sources))] <- net$mor[sel]
  n <- length(genes); Wc <- scale(W, center = TRUE, scale = FALSE); ssw <- colSums(Wc^2)
  out <- matrix(0, ncol(expr), length(sources), dimnames = list(colnames(expr), sources))
  for (ch in split(seq_len(ncol(expr)), ceiling(seq_len(ncol(expr)) / 5000))) {
    X <- as.matrix(expr[, ch, drop = FALSE]); Xc <- sweep(X, 2, colMeans(X))
    b <- crossprod(Xc, Wc) / rep(ssw, each = length(ch))
    sse <- pmax(colSums(Xc^2) - (b^2) * rep(ssw, each = length(ch)), 1e-12)
    out[ch, ] <- b / sqrt(sse / (n - 2) / rep(ssw, each = length(ch)))
  }
  out
}

davis_activity <- function(obj, type = c("progeny", "tf", "hallmark", "custom"), species = "human",
                           method = "ulm", genes_text = "", gene_sets = NULL, max_features = 50L,
                           progress = NULL) {
  type <- match.arg(type)
  report <- function(x) if (is.function(progress)) progress(x)
  report("Normalized expression")
  expr <- davis_sp_expr(obj)
  if (type %in% c("progeny", "tf")) {
    report(if (type == "progeny") "PROGENy pathway footprints" else "TF regulons (CollecTRI / DoRothEA)")
    net <- davis_activity_network(type, species)
    shared <- intersect(unique(net$target), rownames(expr))
    if (length(shared) < 20L)
      stop("Only ", length(shared), " network target genes are in this panel; activity scores need at least 20. ",
           "Check the species, or use Hallmark / your own gene sets.")
    report(paste("Score activities with", if (requireNamespace("decoupleR", quietly = TRUE)) paste("decoupleR", method) else "the built-in ULM"))
    if (requireNamespace("decoupleR", quietly = TRUE)) {
      fun <- switch(method, mlm = decoupleR::run_mlm, wmean = decoupleR::run_wmean, decoupleR::run_ulm)
      res <- do.call(rbind, lapply(split(colnames(expr), ceiling(seq_len(ncol(expr)) / 10000)), function(ch) {
        r <- fun(mat = as.matrix(expr[, ch, drop = FALSE]), network = net, .source = "source",
                 .target = "target", .mor = "mor", minsize = 5)
        if ("statistic" %in% names(r) && identical(method, "wmean")) r <- r[r$statistic == "norm_wmean", , drop = FALSE]
        r
      }))
      scores <- tapply(res$score, list(res$condition, res$source), function(x) x[1])
      scores <- scores[colnames(expr), , drop = FALSE]
      label <- paste("decoupleR", method, "score")
    } else {
      scores <- davis_ulm(expr, net); label <- "ULM t-score (built-in)"
    }
  } else {
    sets <- if (type == "custom") {
      g <- unique(trimws(unlist(strsplit(genes_text %davis_or% "", "[,;\n\r\t ]+")))); g <- g[nzchar(g)]
      if (length(g) < 2L) stop("Type at least two genes for your signature.")
      list(My_signature = g)
    } else gene_sets
    if (is.null(sets) || !length(sets)) stop("No Hallmark gene sets are available for ", species, ".")
    sets <- lapply(sets, function(g) intersect(g, rownames(expr)))
    sets <- sets[lengths(sets) >= 2L]
    if (!length(sets)) stop("No gene set has at least two genes in this panel.")
    report(paste("Score", length(sets), "gene sets"))
    if (requireNamespace("UCell", quietly = TRUE)) {
      scores <- UCell::ScoreSignatures_UCell(matrix = expr, features = sets, chunk.size = 2000, ncores = 1)
      colnames(scores) <- sub("_UCell$", "", colnames(scores)); label <- "UCell score"
    } else {
      scores <- vapply(sets, function(g) { m <- as.matrix(expr[g, , drop = FALSE]); colMeans(t(scale(t(m))), na.rm = TRUE) },
                       numeric(ncol(expr)))
      rownames(scores) <- colnames(expr); label <- "Mean scaled expression"
    }
  }
  scores <- as.matrix(scores); scores[!is.finite(scores)] <- 0
  # Keep the most variable activities (TF scores can have several hundred).
  max_features <- as.integer(max_features %davis_or% 50L)
  if (is.finite(max_features) && max_features > 0L && ncol(scores) > max_features) {
    v <- apply(scores, 2, stats::var)
    scores <- scores[, names(sort(v, decreasing = TRUE))[seq_len(max_features)], drop = FALSE]
  }
  list(scores = scores, label = label, type = type)
}

davis_activity_heatmap <- function(scores, groups, label = "Score", group_label = "Group", max_features = 40L) {
  groups <- as.character(groups[rownames(scores)])
  means <- rowsum(scores, groups) / as.vector(table(groups)[rownames(rowsum(scores, groups))])
  v <- apply(scores, 2, stats::var)
  show <- if (ncol(means) > max_features) names(sort(v, decreasing = TRUE))[seq_len(max_features)] else colnames(means)
  z <- scale(means[, show, drop = FALSE]); z[!is.finite(z)] <- 0
  ord <- if (ncol(z) > 2L) stats::hclust(stats::dist(t(z)))$order else seq_len(ncol(z))
  long <- data.frame(group = rep(rownames(z), ncol(z)), activity = factor(rep(colnames(z), each = nrow(z)),
                     levels = colnames(z)[ord]), z = as.vector(z))
  list(plot = ggplot2::ggplot(long, ggplot2::aes(activity, group, fill = z)) + ggplot2::geom_tile(colour = "white") +
         ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", name = "Scaled\nmean") +
         ggplot2::labs(x = NULL, y = group_label, title = paste("Mean activity per group (", label, ")", sep = "")) +
         davis_theme(11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)),
       table = data.frame(group = rownames(means), cells = as.vector(table(groups)[rownames(means)]),
                          round(means, 4), check.names = FALSE, row.names = NULL))
}

# ---------------------------------------------------------------------------
# Spatial gradients: expression against distance to a region
# ---------------------------------------------------------------------------
davis_gradient <- function(obj, group_col, anchors, max_dist = 500, n_bins = 10L, n_genes = 1000L,
                           top_n = 6L, progress = NULL) {
  report <- function(x) if (is.function(progress)) progress(x)
  md <- obj[[]]
  if (!group_col %in% names(md)) stop("The grouping '", group_col, "' is not in the cell metadata.")
  if (!length(anchors)) stop("Choose the group(s) that define the region.")
  coords <- davis_sp_coords(obj)
  groups <- stats::setNames(as.character(md[[group_col]]), rownames(md))[coords$cell]
  if (!any(groups %in% anchors)) stop("None of the chosen groups is present.")
  report("Distance of every cell to the region (within its section)")
  dist <- stats::setNames(rep(NA_real_, nrow(coords)), coords$cell)
  for (s in unique(coords$sample)) {
    r <- which(coords$sample == s); inside <- groups[r] %in% anchors
    if (!any(inside)) next
    dist[r[inside]] <- 0
    if (any(!inside)) {
      nn <- FNN::get.knnx(as.matrix(coords[r[inside], c("x", "y")]), as.matrix(coords[r[!inside], c("x", "y")]), k = 1)
      dist[r[!inside]] <- nn$nn.dist[, 1]
    }
  }
  outside <- names(dist)[is.finite(dist) & dist > 0 & dist <= max_dist]
  if (length(outside) < 30L)
    stop("Fewer than 30 cells lie within ", max_dist, " units of the region. Increase the maximum distance.")
  set.seed(5)
  test <- if (length(outside) > 50000L) sample(outside, 50000L) else outside
  report(paste("Spearman trend of each gene with distance (", length(test), " cells)"))
  expr <- davis_sp_expr(obj)
  genes <- davis_top_variable(expr[, test, drop = FALSE], n_genes)
  d_rank <- rank(dist[test]); n <- length(test)
  r <- numeric(length(genes))
  for (ch in split(seq_along(genes), ceiling(seq_along(genes) / 200))) {
    R <- t(apply(as.matrix(expr[genes[ch], test, drop = FALSE]), 1, rank))
    r[ch] <- as.vector(stats::cor(t(R), d_rank))
  }
  r[!is.finite(r)] <- 0
  t_stat <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12))
  p <- 2 * stats::pt(-abs(t_stat), df = n - 2)
  res <- data.frame(gene = genes, spearman_r = round(r, 4), p_value = p, fdr = stats::p.adjust(p, "BH"),
                    direction = ifelse(r > 0, "Increases away from the region", "Decreases away from the region"))
  res <- res[order(res$fdr, -abs(res$spearman_r)), , drop = FALSE]; rownames(res) <- NULL
  breaks <- seq(0, max_dist, length.out = n_bins + 1L)
  inside_cells <- names(dist)[is.finite(dist) & dist == 0]
  if (length(inside_cells) > 20000L) inside_cells <- sample(inside_cells, 20000L)
  cells <- c(inside_cells, test)
  bin <- ifelse(dist[cells] == 0, 0, (breaks[-1] + breaks[-length(breaks)])[cut(dist[cells], breaks, include.lowest = TRUE, labels = FALSE)] / 2)
  top <- utils::head(res$gene, top_n)
  prof <- do.call(rbind, lapply(top, function(g) {
    v <- as.numeric(expr[g, cells]); m <- tapply(v, bin, mean)
    data.frame(gene = g, distance = as.numeric(names(m)), expression = as.numeric(m))
  }))
  profile_plot <- ggplot2::ggplot(prof, ggplot2::aes(distance, expression, colour = gene)) +
    ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_manual(values = davis_palette(length(top))) +
    ggplot2::labs(x = "Distance to the region (0 = inside)", y = "Mean normalized expression",
                  title = "Genes that change most with distance to the region", colour = NULL) + davis_theme(12)
  map <- davis_sp_map(coords, pmin(dist, max_dist), title = "Distance to the region", legend = "Distance")
  list(distance = dist, table = res, profile_plot = profile_plot, map = map, group_col = group_col, anchors = anchors)
}

# ---------------------------------------------------------------------------
# Geary's C and Ripley's L
# ---------------------------------------------------------------------------
# Geary's C per gene on the k-nearest-neighbour graph of each section
# (C < 1: positive autocorrelation), with a permutation P value.
davis_geary <- function(obj, k = 12L, permutations = 99L, max_genes = 500L, seed = 1234L, progress = NULL) {
  coords <- davis_sp_coords(obj)
  nn <- davis_knn(coords, k)$idx
  expr <- davis_sp_expr(obj, cells = coords$cell)
  if (nrow(expr) > max_genes) expr <- expr[davis_top_variable(expr, max_genes), , drop = FALSE]
  mat <- as.matrix(expr)
  sections <- split(seq_len(nrow(coords)), coords$sample)
  geary_one <- function(x) {
    z <- x; for (ii in sections) z[ii] <- x[ii] - mean(x[ii])
    den <- sum(z^2); if (!is.finite(den) || den == 0) return(NA_real_)
    nb <- matrix(x[nn], nrow = nrow(nn)); w <- sum(!is.na(nb))
    ((length(x) - 1) * sum((x - nb)^2, na.rm = TRUE)) / (2 * w * den)
  }
  obs <- apply(mat, 1, geary_one)
  p <- rep(NA_real_, length(obs))
  if (permutations > 0L) {
    set.seed(seed)
    for (g in seq_len(nrow(mat))) {
      if (is.function(progress) && (g == 1L || g %% 10L == 0L)) progress(g / nrow(mat), paste("Geary's C permutations: gene", g, "of", nrow(mat)))
      if (!is.finite(obs[g])) next
      null <- replicate(permutations, { s <- mat[g, ]; for (ii in sections) s[ii] <- sample(mat[g, ii]); geary_one(s) })
      p[g] <- (1 + sum(null <= obs[g], na.rm = TRUE)) / (permutations + 1)
    }
  }
  out <- data.frame(gene = rownames(mat), geary_c = obs, p_value = p, fdr = stats::p.adjust(p, "BH"),
                    mean_expression = rowMeans(mat))
  out[order(out$geary_c), , drop = FALSE]
}

# Besag's L(r) - r for each cell group in each section, with the 95% envelope
# of randomly relabelled cells (L - r > envelope: the group is clustered).
davis_ripley <- function(obj, group_col, radii = NULL, n_sim = 19L, max_cells = 20000L, seed = 1234L) {
  md <- obj[[]]
  if (!group_col %in% names(md)) stop("The grouping '", group_col, "' is not in the cell metadata.")
  coords <- davis_sp_coords(obj)
  grp <- as.character(md[coords$cell, group_col])
  set.seed(seed)
  lfun <- function(xy, r, area) {
    n <- nrow(xy); if (n < 3L) return(rep(NA_real_, length(r)))
    nn <- FNN::get.knn(xy, k = min(n - 1L, 200L))$nn.dist
    vapply(r, function(rr) sqrt(area * sum(nn <= rr) / (pi * n * (n - 1))), numeric(1))
  }
  rows <- list()
  for (s in unique(coords$sample)) {
    ii <- which(coords$sample == s)
    if (length(ii) > max_cells) ii <- sample(ii, max_cells)
    xy <- as.matrix(coords[ii, c("x", "y")])
    area <- diff(range(xy[, 1])) * diff(range(xy[, 2]))
    r <- radii %davis_or% seq(0, 0.1 * sqrt(area), length.out = 11)[-1]
    for (g in sort(unique(grp[ii]))) {
      m <- grp[ii] == g
      if (sum(m) < 10L) next
      obs <- lfun(xy[m, , drop = FALSE], r, area) - r
      sims <- vapply(seq_len(n_sim), function(i) lfun(xy[sample(nrow(xy), sum(m)), , drop = FALSE], r, area) - r,
                     numeric(length(r)))
      sims <- matrix(sims, nrow = length(r))
      rows[[length(rows) + 1L]] <- data.frame(sample = s, group = g, cells = sum(m), radius = r, L_minus_r = obs,
                                              envelope_low = apply(sims, 1, min), envelope_high = apply(sims, 1, max))
    }
  }
  if (!length(rows)) stop("No group has at least 10 cells in a section.")
  do.call(rbind, rows)
}

davis_ripley_plot <- function(tab) {
  ggplot2::ggplot(tab, ggplot2::aes(radius, L_minus_r, colour = group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = envelope_low, ymax = envelope_high, fill = group), alpha = 0.12, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "#777777") +
    ggplot2::facet_wrap(~sample, scales = "free") +
    ggplot2::scale_colour_manual(values = davis_palette(length(unique(tab$group)))) +
    ggplot2::scale_fill_manual(values = davis_palette(length(unique(tab$group))), guide = "none") +
    ggplot2::labs(x = "Radius", y = "L(r) - r", colour = NULL,
                  title = "Ripley's L: above the band = clustered, below = dispersed") + davis_theme(12)
}

# ---------------------------------------------------------------------------
# Spatial ligand-receptor screen (ported from MerscopeFlow R/lr_database.R)
# ---------------------------------------------------------------------------
# A fast, panel-aware screen beside CellChat: score = mean ligand in the source
# group x mean receptor in the target group x how often the two groups are
# spatial neighbours. Complexes use the geometric mean of their subunits. It is
# a screening score, without CellChat probabilities or significance tests.
DAVIS_LR_CATEGORIES <- c("All protein interactions", "Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact")
DAVIS_LR_PAIRS <- data.frame(
  ligand = c("TGFB1", "TGFB2", "EGF", "HBEGF", "VEGFA", "VEGFB", "PDGFA", "PDGFB", "CXCL12", "CXCL9",
             "CXCL10", "CCL2", "CCL5", "IL6", "IL1B", "TNF", "WNT5A", "DLL1", "JAG1", "KITLG", "FGF2",
             "BMP2", "SEMA3A", "ANGPT1"),
  receptor = c("TGFBR1", "TGFBR2", "EGFR", "EGFR", "KDR", "FLT1", "PDGFRA", "PDGFRB", "CXCR4", "CXCR3",
               "CXCR3", "CCR2", "CCR5", "IL6R", "IL1R1", "TNFRSF1A", "FZD5", "NOTCH1", "NOTCH2", "KIT",
               "FGFR1", "BMPR1A", "PLXNA1", "TEK"),
  pathway = c("TGFb", "TGFb", "EGF", "EGF", "VEGF", "VEGF", "PDGF", "PDGF", "Chemokine", "Chemokine",
              "Chemokine", "Chemokine", "Chemokine", "Interleukin", "Interleukin", "TNF", "WNT", "NOTCH",
              "NOTCH", "KIT", "FGF", "BMP", "SEMA", "ANGPT"),
  stringsAsFactors = FALSE)

davis_lr_catalog <- function(source = c("cellchatdb", "builtin", "custom"), species = "mouse",
                             category = "All protein interactions", pairs = NULL) {
  source <- match.arg(source)
  species <- if (identical(species, "human")) "human" else "mouse"
  complexes <- list(); version <- "SpatioProfiler curated list"
  if (source == "cellchatdb") {
    davis_need("CellChat", "CellChatDB ligand-receptor pairs")
    env <- new.env(parent = emptyenv()); name <- paste0("CellChatDB.", species)
    utils::data(list = name, package = "CellChat", envir = env)
    db <- env[[name]]; raw <- db$interaction
    keep <- if (category == "All protein interactions") raw$annotation %in% DAVIS_LR_CATEGORIES[-1] else raw$annotation %in% category
    pairs <- data.frame(interaction = raw$interaction_name[keep], ligand = raw$ligand[keep], receptor = raw$receptor[keep],
                        pathway = raw$pathway_name[keep], category = raw$annotation[keep], stringsAsFactors = FALSE)
    subunits <- grep("^subunit", names(db$complex), value = TRUE)
    complexes <- stats::setNames(lapply(seq_len(nrow(db$complex)), function(i) {
      z <- as.character(unlist(db$complex[i, subunits, drop = FALSE], use.names = FALSE))
      unique(trimws(z[!is.na(z) & nzchar(trimws(z))]))
    }), rownames(db$complex))
    version <- paste("CellChat", as.character(utils::packageVersion("CellChat")))
  } else if (source == "builtin") {
    pairs <- DAVIS_LR_PAIRS; category <- "Curated pairs"
  } else {
    if (is.null(pairs)) stop("Upload a CSV with ligand and receptor columns first.")
    version <- "User-provided CSV"; category <- "Custom pairs"
  }
  names(pairs) <- tolower(names(pairs))
  if (!is.data.frame(pairs) || !nrow(pairs) || !all(c("ligand", "receptor") %in% names(pairs)))
    stop("The pair table needs at least one row and ligand and receptor columns.")
  pairs$ligand <- trimws(as.character(pairs$ligand)); pairs$receptor <- trimws(as.character(pairs$receptor))
  pairs <- pairs[nzchar(pairs$ligand) & nzchar(pairs$receptor), , drop = FALSE]
  if (!"pathway" %in% names(pairs)) pairs$pathway <- "Custom"
  pairs$pathway[is.na(pairs$pathway) | !nzchar(pairs$pathway)] <- "Unspecified"
  if (!"interaction" %in% names(pairs)) pairs$interaction <- paste(pairs$ligand, pairs$receptor, sep = "_")
  if (!"category" %in% names(pairs)) pairs$category <- category
  list(pairs = unique(pairs[, c("interaction", "ligand", "receptor", "pathway", "category")]),
       complexes = complexes, source = source, species = species, version = version, category = category)
}

davis_lr_screen <- function(obj, group_col = "seurat_clusters", source = "builtin", species = "mouse",
                            category = "All protein interactions", pairs = NULL, k = 12L, min_cells = 10L,
                            progress = NULL) {
  report <- function(v, x) if (is.function(progress)) progress(v, x)
  report(.05, paste("Load ligand-receptor pairs:", source))
  catalog <- davis_lr_catalog(source, species, category, pairs)
  md <- obj[[]]
  if (!group_col %in% names(md)) stop("The grouping '", group_col, "' is not in the cell metadata.")
  coords <- davis_sp_coords(obj)
  gr <- as.character(md[coords$cell, group_col]); gr[is.na(gr) | !nzchar(gr)] <- "Unassigned"
  counts <- table(gr); lev <- names(counts)[counts >= min_cells]
  if (!length(lev)) stop("No cell group has at least ", min_cells, " cells.")
  report(.15, "Match ligands, receptors and complex subunits to the panel")
  expr <- davis_sp_expr(obj, cells = coords$cell)
  genes <- rownames(expr); up <- toupper(genes)
  ent <- unique(c(catalog$pairs$ligand, catalog$pairs$receptor))
  need <- stats::setNames(lapply(ent, function(e) if (e %in% names(catalog$complexes)) catalog$complexes[[e]] else e), ent)
  mapped <- lapply(need, function(z) genes[match(toupper(z), up)])
  ok <- vapply(mapped, function(z) length(z) > 0L && !anyNA(z), logical(1))
  audit <- catalog$pairs
  audit$panel_supported <- unname(ok[audit$ligand] & ok[audit$receptor])
  supported <- audit[audit$panel_supported, , drop = FALSE]
  report(.3, sprintf("The panel supports %d of %d pairs", nrow(supported), nrow(audit)))
  if (!nrow(supported)) stop("None of the ", nrow(audit), " ligand-receptor pairs is fully measured in this panel. ",
                             "Check the organism or use your own pairs.")
  used <- unique(c(supported$ligand, supported$receptor))
  sub <- expr[unique(unlist(mapped[used])), , drop = FALSE]
  avg <- vapply(lev, function(g) Matrix::rowMeans(sub[, gr == g, drop = FALSE]), numeric(nrow(sub)))
  avg <- matrix(avg, nrow = nrow(sub), dimnames = list(rownames(sub), lev))
  ent_avg <- lapply(stats::setNames(used, used), function(e) {
    x <- avg[mapped[[e]], , drop = FALSE]
    if (nrow(x) == 1L) as.numeric(x[1, ]) else exp(colMeans(log(pmax(x, 1e-12))))
  })
  report(.5, "Spatial adjacency of the cell groups (within each section)")
  nn <- davis_knn(coords, k)$idx
  all_lev <- sort(unique(gr)); gi <- match(gr, all_lev)
  adj <- matrix(0, length(all_lev), length(all_lev), dimnames = list(all_lev, all_lev))
  nb <- matrix(gi[nn], nrow = nrow(nn))
  for (j in seq_len(ncol(nb))) {
    ok_j <- !is.na(nb[, j])
    adj <- adj + table(factor(gi[ok_j], levels = seq_along(all_lev)), factor(nb[ok_j, j], levels = seq_along(all_lev)))
  }
  adj <- unclass(adj); dimnames(adj) <- list(all_lev, all_lev)
  adj <- adj / pmax(rowSums(adj), 1)
  grid <- expand.grid(source = lev, target = lev, stringsAsFactors = FALSE)
  ai <- adj[cbind(match(grid$source, all_lev), match(grid$target, all_lev))]
  report(.7, sprintf("Score %d interactions for %d group pairs", nrow(supported), nrow(grid)))
  out <- do.call(rbind, lapply(seq_len(nrow(supported)), function(i) {
    p <- supported[i, ]
    li <- ent_avg[[p$ligand]][match(grid$source, lev)]; re <- ent_avg[[p$receptor]][match(grid$target, lev)]
    data.frame(grid, interaction = p$interaction, ligand = p$ligand, receptor = p$receptor, pathway = p$pathway,
               category = p$category, ligand_mean = li, receptor_mean = re, spatial_adjacency = ai, score = li * re * ai)
  }))
  out <- out[out$score > 0, , drop = FALSE]
  out <- out[order(out$score, decreasing = TRUE), , drop = FALSE]; rownames(out) <- NULL
  attr(out, "coverage") <- audit
  attr(out, "settings") <- data.frame(database = catalog$source, version = catalog$version, organism = catalog$species,
    category = catalog$category, grouping = group_col, neighbours = k, minimum_cells = min_cells,
    pairs = nrow(audit), supported_pairs = nrow(supported), groups = length(lev),
    note = "Screening score (ligand x receptor x spatial adjacency); not CellChat probabilities")
  out
}

DAVIS_LR_STYLES <- c("Bubble" = "bubble", "Group-pair heatmap" = "heatmap", "Ranked bar" = "bar",
                     "Circle network of group pairs" = "circle", "Pathway contributions" = "contribution")

davis_lr_plot <- function(tab, style = c("bubble", "heatmap", "bar", "circle", "contribution"), top_n = 30L,
                          pathway = NULL) {
  style <- match.arg(style)
  if (length(pathway) == 1L && nzchar(pathway) && !identical(pathway, "All"))
    tab <- tab[tab$pathway == pathway, , drop = FALSE]
  if (!nrow(tab)) return(davis_notice_plot("No interaction has a positive score."))
  sub_title <- "Ligand x receptor x spatial adjacency; a screen, not causal inference"
  if (style == "heatmap") {
    agg <- stats::aggregate(score ~ source + target, data = tab, FUN = sum)
    return(ggplot2::ggplot(agg, ggplot2::aes(target, source, fill = score)) + ggplot2::geom_tile(colour = "white") +
      ggplot2::scale_fill_viridis_c(name = "Summed\nscore") +
      ggplot2::labs(x = "Receiving group (receptor)", y = "Sending group (ligand)",
                    title = "Ligand-receptor screen: summed score per group pair", subtitle = sub_title) +
      davis_theme(11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  }
  if (style == "contribution") {
    one <- length(pathway) == 1L && nzchar(pathway) && !identical(pathway, "All")
    cat_ <- if (one) paste(tab$ligand, "->", tab$receptor) else tab$pathway
    agg <- stats::aggregate(tab$score, list(category = cat_), sum)
    names(agg)[2] <- "score"
    agg <- utils::head(agg[order(agg$score, decreasing = TRUE), , drop = FALSE], top_n)
    agg$category <- factor(agg$category, levels = rev(agg$category))
    return(ggplot2::ggplot(agg, ggplot2::aes(score, category, fill = score)) + ggplot2::geom_col() +
      ggplot2::scale_fill_viridis_c(guide = "none") +
      ggplot2::labs(x = "Summed score", y = NULL, subtitle = sub_title,
                    title = if (one) paste(pathway, "ligand-receptor contributions") else "Pathway contributions") +
      davis_theme(11))
  }
  if (style == "circle") {
    edges <- stats::aggregate(tab$score, list(source = tab$source, target = tab$target), sum)
    names(edges)[3] <- "score"
    edges <- utils::head(edges[order(edges$score, decreasing = TRUE), , drop = FALSE], max(top_n, 10L))
    nodes <- sort(unique(c(edges$source, edges$target)))
    th <- seq(0, 2 * pi, length.out = length(nodes) + 1L)[seq_along(nodes)]
    pos <- data.frame(name = nodes, x = cos(th), y = sin(th))
    edges$x <- pos$x[match(edges$source, nodes)]; edges$y <- pos$y[match(edges$source, nodes)]
    edges$xend <- pos$x[match(edges$target, nodes)]; edges$yend <- pos$y[match(edges$target, nodes)]
    loops <- edges$source == edges$target
    pos$self <- vapply(nodes, function(n) sum(edges$score[loops & edges$source == n]), numeric(1))
    pal <- stats::setNames(davis_palette(length(nodes)), nodes)
    p <- ggplot2::ggplot()
    if (any(!loops))
      p <- p + ggplot2::geom_curve(data = edges[!loops, , drop = FALSE],
        ggplot2::aes(x, y, xend = xend, yend = yend, linewidth = score, colour = source), curvature = 0.25,
        alpha = 0.65, arrow = grid::arrow(length = grid::unit(0.12, "inches"), type = "closed"))
    p + ggplot2::geom_point(data = pos, ggplot2::aes(x, y, fill = name, size = pmax(self, 0)), shape = 21, colour = "#333333") +
      ggplot2::geom_text(data = pos, ggplot2::aes(x * 1.18, y * 1.18, label = name), size = 3.4) +
      ggplot2::scale_colour_manual(values = pal, guide = "none") + ggplot2::scale_fill_manual(values = pal, guide = "none") +
      ggplot2::scale_linewidth_continuous(range = c(0.3, 3), name = "Summed score") +
      ggplot2::scale_size_continuous(range = c(4, 12), name = "Within-group score") +
      ggplot2::coord_equal(xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4)) +
      ggplot2::labs(title = "Ligand-receptor screen: group-pair network", subtitle = sub_title) +
      ggplot2::theme_void(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
  } else {
    top <- utils::head(tab, top_n)
    top$pair <- paste(top$source, "->", top$target)
    if (style == "bar") {
      lab <- paste0(top$interaction, " (", top$pair, ")")
      top$label <- factor(lab, levels = rev(unique(lab)))
      return(ggplot2::ggplot(top, ggplot2::aes(score, label, fill = pathway)) + ggplot2::geom_col() +
        ggplot2::scale_fill_manual(values = davis_palette(length(unique(top$pathway)))) +
        ggplot2::labs(x = "Screen score", y = NULL, fill = "Pathway", title = "Top ligand-receptor interactions",
                      subtitle = sub_title) + davis_theme(11))
    }
    ggplot2::ggplot(top, ggplot2::aes(pair, interaction, size = spatial_adjacency, colour = score)) +
      ggplot2::geom_point() + ggplot2::scale_colour_viridis_c(name = "Score") +
      ggplot2::scale_size_continuous(name = "Spatial\nadjacency", range = c(1.5, 7)) +
      ggplot2::labs(x = "Sending -> receiving group", y = NULL, title = "Top ligand-receptor interactions",
                    subtitle = sub_title) +
      davis_theme(11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
}

# ---------------------------------------------------------------------------
# Per-cell export: AnnData (.h5ad), 10x matrices and a cell table
# ---------------------------------------------------------------------------
.davis_h5_u8 <- function() { t <- hdf5r::H5T_STRING$new(size = Inf); invisible(t$set_cset(hdf5r::h5const$H5T_CSET_UTF8)); t }
.davis_h5_attr <- function(obj, name, value, array = FALSE) {
  if (is.character(value) && length(value) == 1L && !isTRUE(array))
    obj$create_attr(name, robj = value, dtype = .davis_h5_u8(), space = hdf5r::H5S$new(type = "scalar"))
  else if (is.character(value)) obj$create_attr(name, robj = value, dtype = .davis_h5_u8())
  else if (length(value) == 1L) obj$create_attr(name, robj = value, space = hdf5r::H5S$new(type = "scalar"))
  else obj$create_attr(name, robj = value)
  invisible(obj)
}
.davis_h5_enc <- function(obj, type, version) { .davis_h5_attr(obj, "encoding-type", type); .davis_h5_attr(obj, "encoding-version", version) }
.davis_h5_group <- function(parent, name, type = "dict", version = "0.1.0") { g <- parent$create_group(name); .davis_h5_enc(g, type, version); g }
.davis_h5_array <- function(parent, name, x) {
  if (is.matrix(x)) { storage.mode(x) <- "double"; d <- parent$create_dataset(name, robj = t(x), chunk_dims = "auto", gzip_level = 4L) }
  else { if (is.integer(x) && anyNA(x)) x <- as.double(x); d <- parent$create_dataset(name, robj = x) }
  .davis_h5_enc(d, "array", "0.2.0"); d$close(); invisible(NULL)
}
.davis_h5_strings <- function(parent, name, x) {
  d <- parent$create_dataset(name, robj = as.character(x), dtype = .davis_h5_u8()); .davis_h5_enc(d, "string-array", "0.2.0"); d$close()
}
.davis_h5_categorical <- function(parent, name, x) {
  lev <- if (is.factor(x)) levels(x) else sort(unique(stats::na.omit(as.character(x))))
  g <- .davis_h5_group(parent, name, "categorical", "0.2.0"); .davis_h5_attr(g, "ordered", 0L)
  codes <- match(as.character(x), lev) - 1L; codes[is.na(codes)] <- -1L
  .davis_h5_array(g, "codes", as.integer(codes)); .davis_h5_strings(g, "categories", if (length(lev)) lev else character(0))
  g$close()
}
# HDF5 object names cannot hold "/" (it separates groups: a metadata column
# such as "Area/um2" made hdf5r fail with "H5Lexists ... component not found")
# nor be empty; such names are made safe and unique.
.davis_h5_names <- function(x) {
  x <- as.character(x)
  bad <- is.na(x) | !nzchar(trimws(x))
  x[bad] <- paste0("column_", which(bad))
  x <- gsub("/", "_", x, fixed = TRUE)
  x[x %in% c("_index", ".", "..")] <- paste0(x[x %in% c("_index", ".", "..")], "_column")
  make.unique(x, sep = "_")
}
.davis_h5_dataframe <- function(parent, name, df, index) {
  names(df) <- .davis_h5_names(names(df))
  g <- .davis_h5_group(parent, name, "dataframe", "0.2.0")
  .davis_h5_attr(g, "_index", "_index"); .davis_h5_attr(g, "column-order", names(df), array = TRUE)
  .davis_h5_strings(g, "_index", index)
  for (k in names(df)) {
    v <- df[[k]]
    if (!is.numeric(v) && all(is.na(v))) v <- rep(NA_real_, length(v))
    if (is.numeric(v)) .davis_h5_array(g, k, as.numeric(v))
    else .davis_h5_categorical(g, k, if (is.logical(v)) ifelse(v, "True", "False") else v)
  }
  g$close()
}
# A genes x cells dgCMatrix is the CSR matrix of cells x genes.
.davis_h5_csr <- function(parent, name, m) {
  m <- methods::as(m, "CsparseMatrix")
  g <- .davis_h5_group(parent, name, "csr_matrix", "0.1.0")
  .davis_h5_attr(g, "shape", as.integer(c(ncol(m), nrow(m))), array = TRUE)
  for (k in c("data", "indices", "indptr")) {
    v <- switch(k, data = as.numeric(m@x), indices = as.integer(m@i), indptr = as.integer(m@p))
    d <- g$create_dataset(k, robj = v, chunk_dims = if (length(v) > 1000L) "auto" else NULL,
                          gzip_level = if (length(v) > 1000L) 4L else 0L)
    d$close()
  }
  g$close()
}

davis_write_h5ad <- function(path, data, counts = NULL, obs, var, obsm = list()) {
  davis_need("hdf5r", "The AnnData export")
  if (file.exists(path)) unlink(path)
  f <- hdf5r::H5File$new(path, mode = "w")
  on.exit(try(f$close_all(), silent = TRUE), add = TRUE)
  .davis_h5_enc(f, "anndata", "0.1.0")
  .davis_h5_csr(f, "X", data)
  .davis_h5_dataframe(f, "obs", obs, colnames(data))
  .davis_h5_dataframe(f, "var", var, rownames(data))
  g <- .davis_h5_group(f, "layers"); if (!is.null(counts)) .davis_h5_csr(g, "counts", counts); g$close()
  names(obsm) <- .davis_h5_names(names(obsm))
  g <- .davis_h5_group(f, "obsm"); for (k in names(obsm)) .davis_h5_array(g, k, obsm[[k]]); g$close()
  for (k in c("varm", "obsp", "varp", "uns")) .davis_h5_group(f, k)$close()
  invisible(path)
}

davis_write_10x <- function(dir, counts) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  Matrix::writeMM(methods::as(counts, "CsparseMatrix"), file.path(dir, "matrix.mtx"))
  utils::write.table(data.frame(rownames(counts), rownames(counts), "Gene Expression"), file.path(dir, "features.tsv"),
                     sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  writeLines(colnames(counts), file.path(dir, "barcodes.tsv"))
  for (f in c("matrix.mtx", "features.tsv", "barcodes.tsv")) {
    src <- file.path(dir, f)
    con <- gzfile(paste0(src, ".gz"), "wb"); writeLines(readLines(src), con); close(con); unlink(src)
  }
  invisible(dir)
}

# formats: any of "h5ad", "10x", "table", "seurat". Writes into dir and
# returns the files written.
davis_export_percell <- function(obj, dir, formats = c("h5ad", "10x", "table"), app = "DAVis", progress = NULL) {
  report <- function(f, x) if (is.function(progress)) progress(f, x)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  skip <- c("SCT", "sketch", "davis_sketch")
  assay <- Seurat::DefaultAssay(obj)
  if (assay %in% skip) assay <- setdiff(names(obj@assays), skip)[1] %davis_or% assay
  obj <- davis_join_layers(obj, assay)
  counts <- SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  data <- tryCatch(davis_sp_expr(obj, assay = assay), error = function(e) counts)
  md <- obj[[]][colnames(counts), , drop = FALSE]
  md <- md[, vapply(md, function(v) is.atomic(v) && !is.complex(v), logical(1)), drop = FALSE]
  files <- character()
  if ("table" %in% formats) {
    report(0.1, "Cell table")
    tab <- data.frame(cell = rownames(md), md, check.names = FALSE)
    for (r in intersect(c("umap", "pca", "harmony"), names(obj@reductions))) {
      e <- Seurat::Embeddings(obj, r)[rownames(md), seq_len(min(2L, ncol(Seurat::Embeddings(obj, r)))), drop = FALSE]
      tab <- cbind(tab, stats::setNames(as.data.frame(e), paste0(toupper(r), "_", seq_len(ncol(e)))))
    }
    f <- file.path(dir, "cell_table.csv"); utils::write.csv(tab, f, row.names = FALSE, na = ""); files <- c(files, f)
  }
  if ("10x" %in% formats) {
    report(0.35, "10x matrices (counts)")
    d10 <- file.path(dir, "filtered_feature_bc_matrix"); davis_write_10x(d10, counts)
    files <- c(files, list.files(d10, full.names = TRUE))
  }
  if ("h5ad" %in% formats) {
    report(0.6, "AnnData (.h5ad)")
    obsm <- list()
    co <- tryCatch(davis_sp_coords(obj), error = function(e) NULL)
    if (!is.null(co) && all(colnames(counts) %in% co$cell)) obsm$spatial <- as.matrix(co[colnames(counts), c("x", "y")])
    for (r in intersect(c("umap", "pca", "harmony"), names(obj@reductions)))
      obsm[[paste0("X_", r)]] <- Seurat::Embeddings(obj, r)[colnames(counts), , drop = FALSE]
    f <- file.path(dir, paste0(app, "_cells.h5ad"))
    davis_write_h5ad(f, data = data[rownames(counts), colnames(counts)], counts = counts, obs = md,
                     var = data.frame(gene = rownames(counts), row.names = rownames(counts)), obsm = obsm)
    files <- c(files, f)
  }
  if ("seurat" %in% formats) {
    report(0.85, "Seurat object (.rds)")
    f <- file.path(dir, paste0(app, "_object.rds")); saveRDS(obj, f, compress = FALSE); files <- c(files, f)
  }
  writeLines(c(paste(app, "per-cell export"), paste("Written:", format(Sys.time())),
               sprintf("%d cells x %d genes (assay %s)", ncol(counts), nrow(counts), assay), "",
               paste("  ", basename(files))), file.path(dir, "manifest.txt"))
  report(1, "Per-cell export ready")
  c(files, file.path(dir, "manifest.txt"))
}

# ---------------------------------------------------------------------------
# Before / after views (Doublet Review)
# ---------------------------------------------------------------------------
# A per-cell snapshot (groupings, UMAP and tissue coordinates) is kept instead
# of a second copy of the object, so the "before removal" views cost little
# memory. `cols`: grouping columns to keep; `extra`: named list of per-cell
# vectors (named by cell) added as columns (doublet call, score).
davis_cell_snapshot <- function(obj, cols = NULL, extra = NULL) {
  md <- obj[[]]
  cols <- intersect(unique(c("seurat_clusters", "sample", "condition", cols)), names(md))
  snap <- data.frame(cell = colnames(obj), stringsAsFactors = FALSE)
  for (cl in cols) snap[[cl]] <- md[[cl]][match(snap$cell, rownames(md))]
  if (!"sample" %in% names(snap)) snap$sample <- "sample_1"
  red <- intersect(c("umap", "umap.sketch", "UMAP"), names(obj@reductions))
  if (length(red)) {
    um <- Seurat::Embeddings(obj, red[[1]])
    snap$umap_1 <- um[match(snap$cell, rownames(um)), 1]
    snap$umap_2 <- um[match(snap$cell, rownames(um)), 2]
  }
  co <- tryCatch(davis_sp_coords(obj), error = function(e) NULL)
  if (!is.null(co)) {
    snap$x <- co$x[match(snap$cell, co$cell)]
    snap$y <- co$y[match(snap$cell, co$cell)]
  }
  for (nm in names(extra)) {
    v <- extra[[nm]]
    snap[[nm]] <- if (!is.null(names(v))) v[snap$cell] else v
  }
  rownames(snap) <- snap$cell
  snap
}

davis_natural_levels <- function(x) {
  if (is.factor(x)) return(levels(droplevels(x)))
  u <- unique(as.character(x[!is.na(x)]))
  num <- suppressWarnings(as.numeric(u))
  if (length(u) && !anyNA(num)) return(u[order(num)])
  sort(u)
}

# UMAP ("umap") or tissue ("spatial") of a snapshot, coloured by `color_by`
# and split by `split_by` ("none" for one panel). Tissue sections are always
# drawn in panels of their own, so sections never overlap.
davis_snapshot_plot <- function(snap, kind = c("umap", "spatial"), color_by = "seurat_clusters",
                                split_by = "none", title = NULL, labels = NULL) {
  kind <- match.arg(kind)
  if (is.null(snap) || !nrow(snap)) return(NULL)
  xy <- if (kind == "umap") c("umap_1", "umap_2") else c("x", "y")
  if (!all(xy %in% names(snap))) {
    stop(if (kind == "umap") "Run Clustering and UMAP first: the cells have no UMAP." else "The cells have no tissue coordinates.")
  }
  if (is.null(color_by) || !color_by %in% names(snap)) color_by <- intersect(c("seurat_clusters", "sample"), names(snap))[1]
  df <- data.frame(a = snap[[xy[1]]], b = snap[[xy[2]]], value = snap[[color_by]],
                   sample = as.character(snap$sample), stringsAsFactors = FALSE)
  split_on <- !is.null(split_by) && !identical(split_by, "none") && split_by %in% names(snap)
  df$split <- if (split_on) as.character(snap[[split_by]]) else ""
  df <- df[is.finite(df$a) & is.finite(df$b), , drop = FALSE]
  n <- nrow(df)
  size <- if (n > 2e5) 0.05 else if (n > 5e4) 0.15 else if (n > 1e4) 0.4 else 1
  nice <- function(x) {
    lab <- if (!is.null(labels) && x %in% labels) names(labels)[match(x, labels)] else x
    if (is.null(lab) || !nzchar(lab)) x else lab
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(a, b, colour = value)) +
    ggplot2::geom_point(size = size, stroke = 0) +
    ggplot2::labs(title = title, colour = nice(color_by),
                  x = if (kind == "umap") "UMAP 1" else NULL, y = if (kind == "umap") "UMAP 2" else NULL) +
    davis_theme(11)
  if (kind == "spatial") {
    p <- p + ggplot2::scale_y_reverse() +
      ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank())
    multi <- length(unique(df$sample)) > 1L
    if (split_on && !identical(split_by, "sample")) {
      p <- p + ggplot2::facet_wrap(if (multi) ggplot2::vars(split, sample) else ggplot2::vars(split), scales = "free")
    } else if (multi || split_on) {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(sample), scales = "free")
    } else {
      p <- p + ggplot2::coord_fixed()
    }
  } else if (split_on) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(split))
  }
  if (is.numeric(df$value)) {
    p + ggplot2::scale_colour_viridis_c()
  } else {
    lv <- davis_natural_levels(df$value)
    df_levels <- factor(as.character(df$value), levels = lv)
    p$data$value <- df_levels
    p + ggplot2::scale_colour_manual(values = stats::setNames(davis_palette(length(lv)), lv), drop = FALSE) +
      ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3)))
  }
}

# Cells per group before and after a removal (one row per sample and group)
davis_snapshot_counts <- function(before, after, group_by = "seurat_clusters", after_group_by = group_by) {
  if (is.null(before) || is.null(after)) return(NULL)
  key <- function(snap, col) {
    g <- if (col %in% names(snap)) as.character(snap[[col]]) else "all"
    paste(as.character(snap$sample), g, sep = "\r")
  }
  b <- table(key(before, group_by))
  a <- table(key(after, after_group_by))
  keys <- union(names(b), names(a))
  parts <- do.call(rbind, strsplit(keys, "\r", fixed = TRUE))
  out <- data.frame(sample = parts[, 1], group = parts[, 2],
                    cells_before = as.integer(b[keys]), cells_after = as.integer(a[keys]),
                    stringsAsFactors = FALSE)
  out$cells_before[is.na(out$cells_before)] <- 0L
  out$cells_after[is.na(out$cells_after)] <- 0L
  out$removed <- out$cells_before - out$cells_after
  out$percent_removed <- round(100 * out$removed / pmax(1L, out$cells_before), 2)
  names(out)[2] <- group_by
  out[order(out$sample, match(out[[2]], davis_natural_levels(c(before[[group_by]])))), , drop = FALSE]
}

# ---------------------------------------------------------------------------
# A saved Seurat object (from this app, another SpatioProfiler app or another tool)
# made usable by an imaging app: the counts assay renamed to `assay` (Xenium,
# Vizgen, CosMx), sample / condition filled in when missing and the cell
# centroids taken from the usual coordinate columns or the image's
# coordinates. Stops only when there are no counts or no positions.
# ---------------------------------------------------------------------------
davis_adopt_seurat <- function(obj, assay, label = assay) {
  if (!inherits(obj, "Seurat")) stop("The file does not hold a Seurat object.")
  assays <- names(obj@assays)
  if (!assay %in% assays) {
    has_counts <- function(a) {
      x <- obj[[a]]
      if (inherits(x, "Assay5")) any(grepl("^counts", SeuratObject::Layers(x))) else
        length(tryCatch(SeuratObject::GetAssayData(x, layer = "counts"), error = function(e) NULL)) > 0L
    }
    cand <- unique(c(SeuratObject::DefaultAssay(obj), assays))
    cand <- cand[!cand %in% c("SCT", "sketch", "davis_sketch") & vapply(cand, has_counts, logical(1))]
    if (!length(cand)) stop("The Seurat object has no assay with raw counts.")
    old <- cand[[1]]
    renamed <- tryCatch(do.call(SeuratObject::RenameAssays, c(list(obj), stats::setNames(list(assay), old), list(verbose = FALSE))),
                        error = function(e) tryCatch(SeuratObject::RenameAssays(obj, assay.name = old, new.assay.name = assay),
                                                     error = function(e2) NULL))
    if (is.null(renamed)) stop("The counts assay '", old, "' could not be used as the ", label, " assay.")
    obj <- renamed
    obj@misc$davis_adopted_assay <- old
  }
  md <- obj[[]]
  if (!"sample" %in% names(md)) obj$sample <- if ("orig.ident" %in% names(md)) as.character(md$orig.ident) else "sample_1"
  if (!"condition" %in% names(md)) obj$condition <- "Unspecified"
  if (!all(c("center_x", "center_y") %in% names(md)) ||
      !is.numeric(md$center_x) || any(!is.finite(md$center_x))) {
    pick <- function(c) { hit <- intersect(c, names(md)); if (length(hit)) hit[[1]] else NA_character_ }
    xc <- pick(c("x_centroid", "CenterX_global_px", "center_x", "x", "X", "Xum", "x_um"))
    yc <- pick(c("y_centroid", "CenterY_global_px", "center_y", "y", "Y", "Yum", "y_um"))
    xy <- NULL
    if (!is.na(xc) && !is.na(yc)) xy <- cbind(as.numeric(md[[xc]]), as.numeric(md[[yc]]))
    if (is.null(xy) && length(obj@images)) {
      co <- tryCatch(do.call(rbind, lapply(names(obj@images), function(im) {
        z <- SeuratObject::GetTissueCoordinates(obj, image = im)
        if (!"cell" %in% names(z)) z$cell <- rownames(z)
        z[, c("cell", intersect(c("x", "imagecol"), names(z))[1], intersect(c("y", "imagerow"), names(z))[1])]
      })), error = function(e) NULL)
      if (!is.null(co)) {
        i <- match(colnames(obj), co$cell)
        xy <- cbind(as.numeric(co[[2]][i]), as.numeric(co[[3]][i]))
      }
    }
    if (is.null(xy) || all(!is.finite(xy))) stop("The Seurat object has no cell positions (center_x / center_y).")
    obj$center_x <- xy[, 1]; obj$center_y <- xy[, 2]
  }
  bad <- !is.finite(obj$center_x) | !is.finite(obj$center_y)
  if (any(bad)) {
    if (all(bad)) stop("The Seurat object has no valid cell positions.")
    obj <- subset(obj, cells = colnames(obj)[!bad])
  }
  obj
}
