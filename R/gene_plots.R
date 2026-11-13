# Flexible metadata grouping and gene-expression visualizations ----------------

xs_grouping_choices <- function(obj, min_levels = 1L, max_levels = 80L) {
  md <- obj[[]]
  usable <- names(md)[vapply(md, function(x) {
    if (!(is.factor(x) || is.character(x))) return(FALSE)
    z <- unique(as.character(x))
    z <- z[!is.na(z) & nzchar(trimws(z))]
    length(z) >= min_levels && length(z) <= max_levels
  }, logical(1))]
  labels <- c(
    seurat_clusters = "Seurat cluster",
    xs_cell_type = "Annotated cell type",
    xs_niche = "Spatial niche",
    condition = "Condition / experimental group",
    sample = "Sample / biological replicate",
    xs_sample_group = "Condition — sample",
    batch = "Batch", donor = "Donor", accession = "Accession"
  )
  ordered <- c(intersect(names(labels), usable), setdiff(usable, names(labels)))
  if (!length(ordered)) return(character())
  display <- ifelse(ordered %in% names(labels), labels[ordered], ordered)
  stats::setNames(ordered, unname(display))
}

xs_abundance_table <- function(obj, group_by = "seurat_clusters", split_by = NULL) {
  md <- obj[[]]
  if (!group_by %in% names(md)) return(NULL)
  group <- as.character(md[[group_by]])
  if (anyNA(group) || any(!nzchar(trimws(group))))
    stop("Every cell needs a non-empty value in the selected grouping field.")
  split <- if (!is.null(split_by) && nzchar(split_by)) {
    if (!split_by %in% names(md)) stop("The selected split field is not available.")
    as.character(md[[split_by]])
  } else rep("All cells", nrow(md))
  if (anyNA(split) || any(!nzchar(trimws(split))))
    stop("Every cell needs a non-empty value in the selected split field.")
  z <- as.data.frame(table(split = split, group = group), stringsAsFactors = FALSE)
  names(z)[3] <- "cells"
  z <- z[z$cells > 0L, , drop = FALSE]
  totals <- stats::setNames(tapply(z$cells, z$split, sum), unique(z$split))
  z$percent_within_split <- round(100 * z$cells / totals[z$split], 2)
  names(z)[1:2] <- c(if (!is.null(split_by) && nzchar(split_by)) split_by else "panel",
                     group_by)
  rownames(z) <- NULL
  z
}

xs_validate_genes <- function(obj, genes, max_genes = 12L) {
  genes <- unique(as.character(genes %||% character()))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (!length(genes)) stop("Select at least one gene.")
  if (length(genes) > max_genes)
    stop("Select no more than ", max_genes, " genes for one plot.")
  missing <- setdiff(genes, rownames(obj))
  if (length(missing)) stop("Selected genes are not present in the measured panel: ",
                            paste(missing, collapse = ", "))
  genes
}

xs_gene_expression_plot <- function(obj, genes, plot_type = "dot",
                                    group_by = "seurat_clusters",
                                    show_points = FALSE) {
  genes <- xs_validate_genes(obj, genes)
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("The selected gene-plot grouping field is unavailable.")
  labels <- as.character(md[[group_by]])
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("Every cell needs a non-empty label in the selected grouping field.")
  if (length(unique(labels)) < 1L) stop("The selected grouping field has no usable levels.")
  plot_type <- tolower(as.character(plot_type %||% "dot"))
  if (!plot_type %in% c("dot", "ridge", "feature", "violin"))
    stop("Gene plot type must be Dot, Ridge, Feature, or Violin.")
  obj <- xs_ensure_normalized(obj)
  obj[[group_by]] <- factor(labels, levels = xs_natural_levels(labels))
  if (plot_type == "dot") {
    return(Seurat::DotPlot(obj, features = genes, group.by = group_by) +
      ggplot2::theme_classic(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(title = paste("Gene expression by", group_by)))
  }
  if (plot_type == "ridge") {
    return(Seurat::RidgePlot(obj, features = genes, group.by = group_by,
                             ncol = min(3L, length(genes))) &
      ggplot2::theme_classic(base_size = 11))
  }
  if (plot_type == "feature") {
    return(Seurat::FeaturePlot(obj, features = genes, split.by = group_by,
      keep.scale = "all", order = TRUE, ncol = max(1L, length(unique(labels)))) &
      ggplot2::theme_classic(base_size = 10))
  }
  Seurat::VlnPlot(obj, features = genes, group.by = group_by,
    pt.size = if (isTRUE(show_points)) 0.15 else 0,
    combine = TRUE, ncol = min(3L, length(genes))) &
    ggplot2::theme_classic(base_size = 11) &
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

xs_two_level_de <- function(obj, group_by, ident_1, ident_2,
                            min_pct = 0, logfc = 0) {
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("The selected comparison grouping field is unavailable.")
  groups <- as.character(md[[group_by]])
  ident_1 <- as.character(ident_1); ident_2 <- as.character(ident_2)
  if (!nzchar(ident_1) || !nzchar(ident_2) || identical(ident_1, ident_2))
    stop("Choose two different, non-empty levels for the volcano comparison.")
  if (!all(c(ident_1, ident_2) %in% groups))
    stop("One or both selected comparison levels have no cells.")
  obj <- xs_ensure_normalized(obj)
  Seurat::Idents(obj) <- factor(groups)
  out <- Seurat::FindMarkers(obj, ident.1 = ident_1, ident.2 = ident_2,
    min.pct = min_pct, logfc.threshold = logfc, test.use = "wilcox", verbose = FALSE)
  out$gene <- rownames(out)
  out$group_by <- group_by
  out$ident_1 <- ident_1
  out$ident_2 <- ident_2
  rownames(out) <- NULL
  out[order(out$p_val_adj, -abs(out$avg_log2FC)), , drop = FALSE]
}

xs_gene_volcano_plot <- function(result, highlight_genes = character()) {
  if (is.null(result) || !nrow(result)) return(NULL)
  fc <- if ("avg_log2FC" %in% names(result)) "avg_log2FC" else
    xs_pick_col(names(result), c("avg_logFC", "log2FoldChange"))
  davis_volcano(result, logfc = fc, pval = "p_val_adj", gene = "gene",
                title = paste0(unique(result$ident_1)[1], " versus ", unique(result$ident_2)[1]),
                highlight = highlight_genes, xlab = "Average log2 fold-change")
}

# -----------------------------------------------------------------------------
# Cluster-based gene plots (VisiumFlow style): choose the grouping (Seurat
# clusters or annotated cell types), the clusters to show, and either the top N
# marker genes per cluster or a list of gene names; plot as dot, violin, ridge,
# feature (UMAP) or spatial (tissue) plots, optionally split by condition or
# sample. The percentage of cells expressing each gene is reported as a table.
# -----------------------------------------------------------------------------
XS_GENE_PLOT_LIMITS <- c(dot = 200L, violin = 24L, ridge = 24L, feature = 24L, spatial = 12L)

xs_parse_gene_list <- function(text) {
  g <- trimws(unlist(strsplit(as.character(text %||% ""), "[,;[:space:]]+")))
  unique(g[nzchar(g)])
}

# Genes for the plot. mode is "gene_name_list" or the number of top marker
# genes per cluster (1-10). Returns the genes, the entered names missing from
# the panel and a table saying where each gene came from.
xs_select_plot_genes <- function(obj, mode = "3", gene_text = "", markers = NULL,
                                 clusters = NULL) {
  panel <- rownames(obj)
  if (identical(as.character(mode), "gene_name_list")) {
    wanted <- xs_parse_gene_list(gene_text)
    if (!length(wanted)) stop("Enter one or more gene names, separated by commas, spaces or new lines.")
    hit <- panel[match(toupper(wanted), toupper(panel))]
    missing <- wanted[is.na(hit)]
    genes <- unique(hit[!is.na(hit)])
    if (!length(genes)) stop("None of the entered genes are in the measured panel: ",
                             paste(head(missing, 20), collapse = ", "))
    return(list(genes = genes, missing = missing,
      source = data.frame(gene = genes, source = "User gene list", cluster = NA_character_,
                          avg_log2FC = NA_real_, p_val_adj = NA_real_, stringsAsFactors = FALSE)))
  }
  n_top <- suppressWarnings(as.integer(mode))
  if (!length(n_top) || is.na(n_top) || n_top < 1L) stop("Choose the number of genes per cluster (1-10) or a list of gene names.")
  if (is.null(markers) || !nrow(markers)) stop("No marker genes are available for this grouping.")
  m <- markers[!is.na(markers$avg_log2FC) & markers$avg_log2FC > 0 & markers$gene %in% panel, , drop = FALSE]
  if (length(clusters)) m <- m[as.character(m$cluster) %in% as.character(clusters), , drop = FALSE]
  if (!nrow(m)) stop("No positive marker genes were found for the selected clusters.")
  levels <- xs_natural_levels(m$cluster)
  top <- do.call(rbind, lapply(levels, function(cl) {
    x <- m[as.character(m$cluster) == cl, , drop = FALSE]
    x <- x[order(-x$avg_log2FC, x$p_val_adj), , drop = FALSE]
    head(x, n_top)
  }))
  genes <- unique(top$gene)
  list(genes = genes, missing = character(),
       source = data.frame(gene = top$gene, source = paste0("Top ", n_top, " marker(s) of cluster"),
         cluster = as.character(top$cluster), avg_log2FC = round(top$avg_log2FC, 4),
         p_val_adj = formatC(top$p_val_adj, format = "g", digits = 4), stringsAsFactors = FALSE))
}

# Cells of the selected clusters, with the grouping as an ordered factor.
xs_gene_plot_object <- function(obj, group_by = "seurat_clusters", clusters = NULL) {
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("The selected grouping is not available. Run clustering or Cell Annotation first.")
  labels <- as.character(md[[group_by]])
  if (anyNA(labels) || any(!nzchar(trimws(labels))))
    stop("Every cell needs a non-empty label in the selected grouping.")
  all_levels <- xs_natural_levels(labels)
  clusters <- intersect(all_levels, as.character(clusters %||% character()))
  if (!length(clusters)) clusters <- all_levels
  if (length(clusters) < length(all_levels)) {
    obj <- subset(obj, cells = rownames(md)[labels %in% clusters])
    labels <- as.character(obj[[group_by, drop = TRUE]])
  }
  obj <- xs_ensure_normalized(obj)
  obj[[group_by]] <- factor(labels, levels = clusters)
  Seurat::Idents(obj) <- group_by
  obj
}

# Percentage of cells expressing each gene and mean normalized expression, per
# cluster (and per condition/sample when split).
xs_gene_expression_table <- function(obj, genes, group_by = "seurat_clusters", split_by = "") {
  md <- obj[[]]
  genes <- intersect(genes, rownames(obj))
  if (!length(genes)) return(NULL)
  obj <- xs_ensure_normalized(obj)
  dat <- SeuratObject::LayerData(obj, layer = "data")[genes, , drop = FALSE]
  group <- as.character(md[[group_by]])
  if (nzchar(split_by %||% "") && split_by %in% names(md))
    group <- paste(group, as.character(md[[split_by]]), sep = " | ")
  lev <- unique(group[order(match(as.character(md[[group_by]]), xs_natural_levels(md[[group_by]])))])
  f <- factor(group, levels = lev)
  # cell-by-group indicator (also works for a single group)
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)))
  n <- Matrix::colSums(ind)
  expressed <- as.matrix((dat > 0) %*% ind)
  total <- as.matrix(dat %*% ind)
  out <- do.call(rbind, lapply(seq_along(lev), function(j) data.frame(
    group = lev[j], gene = genes, cells = as.integer(n[j]),
    pct_expressing = round(100 * expressed[, j] / max(1, n[j]), 2),
    avg_expression = round(total[, j] / max(1, n[j]), 4), stringsAsFactors = FALSE)))
  if (nzchar(split_by %||% "") && split_by %in% names(md)) {
    parts <- do.call(rbind, strsplit(out$group, " | ", fixed = TRUE))
    out <- data.frame(cluster = parts[, 1], split = parts[, 2], out[, -1], stringsAsFactors = FALSE)
    names(out)[2] <- split_by
  } else names(out)[1] <- "cluster"
  rownames(out) <- NULL
  out
}

# Display height (pixels) of a cluster-based gene plot.
xs_gene_plot_height <- function(n_genes, plot_type = "dot", n_split = 1L, n_samples = 1L) {
  n_genes <- max(1L, as.integer(n_genes)); n_split <- max(1L, as.integer(n_split))
  h <- switch(plot_type,
    dot = 160 + 18 * n_genes,
    violin = 280 * ceiling(n_genes / min(4L, n_genes)),
    ridge = 280 * ceiling(n_genes / min(3L, n_genes)),
    feature = if (n_split > 1L) 300 * n_genes else 300 * ceiling(n_genes / min(4L, n_genes)),
    spatial = 650 * n_genes,
    560)
  as.integer(min(9000, max(450, h)))
}

xs_cluster_gene_plot <- function(ds, genes, plot_type = "dot", group_by = "seurat_clusters",
                                 clusters = NULL, split_by = "", show_points = FALSE) {
  plot_type <- match.arg(plot_type, names(XS_GENE_PLOT_LIMITS))
  obj <- xs_gene_plot_object(ds$object, group_by, clusters)
  genes <- intersect(genes, rownames(obj))
  if (!length(genes)) stop("None of the selected genes are in the measured panel.")
  genes <- head(genes, XS_GENE_PLOT_LIMITS[[plot_type]])
  split <- split_by %||% ""
  if (nzchar(split) && !split %in% names(obj[[]])) split <- ""
  label <- c(seurat_clusters = "Seurat clusters", xs_cell_type = "annotated cell types")[group_by]
  if (is.na(label)) label <- group_by
  if (plot_type == "dot") {
    gv <- group_by
    if (nzchar(split)) {
      md <- obj[[]]
      combo <- paste(as.character(md[[group_by]]), as.character(md[[split]]), sep = " | ")
      lev <- unlist(lapply(levels(obj[[group_by, drop = TRUE]]), function(l)
        paste(l, xs_natural_levels(md[[split]]), sep = " | ")))
      obj$xs_dot_group <- factor(combo, levels = intersect(lev, unique(combo)))
      gv <- "xs_dot_group"
    }
    return(Seurat::DotPlot(obj, features = genes, group.by = gv) + ggplot2::coord_flip() +
      ggplot2::theme_classic(base_size = 11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(title = paste("Gene expression by", label,
        if (nzchar(split)) paste("and", split) else ""), x = NULL, y = NULL))
  }
  if (plot_type == "violin") {
    return(Seurat::VlnPlot(obj, features = genes, group.by = group_by,
      split.by = if (nzchar(split)) split else NULL,
      pt.size = if (isTRUE(show_points)) 0.1 else 0, ncol = min(4L, length(genes))) &
      ggplot2::theme_classic(base_size = 10) &
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     legend.position = if (nzchar(split)) "right" else "none"))
  }
  if (plot_type == "ridge") {
    return(Seurat::RidgePlot(obj, features = genes, group.by = group_by,
      ncol = min(3L, length(genes))) & ggplot2::theme_classic(base_size = 10) &
      ggplot2::theme(legend.position = "none"))
  }
  if (plot_type == "feature") {
    if (!"umap" %in% names(obj@reductions)) stop("Run Clustering and UMAP first for feature plots.")
    return(Seurat::FeaturePlot(obj, features = genes, order = TRUE,
      split.by = if (nzchar(split)) split else NULL,
      ncol = if (nzchar(split)) NULL else min(4L, length(genes))) &
      ggplot2::theme_classic(base_size = 10))
  }
  # spatial: one row per gene, one panel per tissue section
  plots <- lapply(genes, function(g) xs_spatial_plot(ds, obj = obj, feature = g,
    show_image = TRUE, show_boundaries = FALSE, point_size = 0.5, title = g))
  patchwork::wrap_plots(plots, ncol = 1)
}
