# Shared display and dataset validation helpers.
xs_natural_levels <- function(x) {
  x <- unique(as.character(x)); x <- x[!is.na(x) & nzchar(trimws(x))]
  if (!length(x)) return(x)
  # Numeric cluster labels first; mixed names use natural sorting where available.
  n <- suppressWarnings(as.numeric(x))
  if (all(is.finite(n))) return(x[order(n, x)])
  if (requireNamespace("stringi", quietly = TRUE))
    return(stringi::stri_sort(x, numeric = TRUE))
  sort(x)
}

xs_notice_plot <- function(title, detail) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
    label = paste(strwrap(detail, 75), collapse = "\n"), size = 4, color = "#182635") +
    ggplot2::xlim(-1, 1) + ggplot2::ylim(-1, 1) + ggplot2::theme_void() +
    ggplot2::labs(title = title) + ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(color = "#182635"))
}

xs_resume_rds <- function(path, attach_example = TRUE) {
  saved <- readRDS(path)
  ds <- if (inherits(saved, "Seurat")) list(object = saved) else saved
  if (!is.list(ds) || !inherits(ds$object, "Seurat"))
    stop("This file must contain a Seurat object (saved from XeniumFlow Bulk Downloads, or any Seurat object with counts and cell positions).")
  # A Seurat object from another app or tool is accepted too: its counts
  # assay becomes the Xenium assay, sample / condition are filled in and the
  # cell positions are taken from the usual columns (R/davis_methods.R)
  ds$object <- davis_adopt_seurat(ds$object, "Xenium", "Xenium")
  obj <- ds$object
  md <- obj[[]]
  if (!all(c("sample", "condition", "center_x", "center_y") %in% names(md)))
    stop("Saved object lacks sample, condition or spatial coordinates.")
  if (!is.numeric(md$center_x) || !is.numeric(md$center_y) ||
      any(!is.finite(md$center_x)) || any(!is.finite(md$center_y)))
    stop("Saved object contains invalid coordinates.")
  if (isTRUE(attach_example) && !length(ds$images) &&
      file.exists(file.path(XS_EXAMPLE_DIR, "xenium_skin_example.rds"))) {
    example <- xs_load_condition_example()
    cells <- colnames(obj)
    if (all(cells %in% colnames(example$object)) &&
        isTRUE(all.equal(as.matrix(md[c("center_x", "center_y")]),
          as.matrix(example$object[[]][cells, c("center_x", "center_y")]),
          check.attributes = FALSE, tolerance = 1e-8))) {
      ds <- xs_subset_dataset(example, cells = cells)
      ds$object <- obj
    }
  }
  # Counts from the saved cells are the restart baseline; omitted QC cells cannot be restored.
  ds$raw_object <- Seurat::CreateSeuratObject(SeuratObject::LayerData(obj, assay = "Xenium", layer = "counts"),
    assay = "Xenium", meta.data = md)
  ds$raw_object <- xs_clear_generated_labels(ds$raw_object)
  stale <- grep("(^seurat_clusters$|_snn_res\\.)", names(ds$raw_object[[]]), value = TRUE)
  for (field in stale) ds$raw_object[[field]] <- NULL
  ds$raw_object@misc <- obj@misc[intersect(names(obj@misc),
    c("xs_qc", "xs_sample_manifest", "xs_species", "xs_import", "xs_source_cells", "xs_dataset_name"))]
  ds$images <- ds$images %||% list(); ds$extents <- ds$extents %||% list()
  ds$sample_manifest <- obj@misc$xs_sample_manifest %||% unique(md[c("sample", "condition")])
  ds$species <- obj@misc$xs_species %||% "mouse"
  ds$source <- paste("Resumed saved Xenium object:", basename(path))
  ds$loaded_at <- Sys.time()
  ds$example_note <- paste(format(ncol(obj), big.mark = ","), "saved cells retained without downsampling.")
  ds
}

xs_celltype_markers <- function(obj, min_pct = .1, logfc = .25) {
  if (!"xs_cell_type" %in% names(obj[[]])) stop("Annotate cell types first.")
  obj <- xs_ensure_normalized(obj)
  Seurat::Idents(obj) <- factor(obj$xs_cell_type, levels = xs_natural_levels(obj$xs_cell_type))
  if (nlevels(Seurat::Idents(obj)) < 2L) stop("At least two annotated cell types are required.")
  z <- Seurat::FindAllMarkers(obj, only.pos = TRUE, min.pct = min_pct,
    logfc.threshold = logfc, max.cells.per.ident = Inf, verbose = FALSE)
  if (nrow(z)) z$cell_type <- as.character(z$cluster)
  z
}

xs_celltype_heatmap <- function(obj, markers, top_n = 5L) {
  if (is.null(markers)) return(NULL)
  if (!nrow(markers)) return(xs_notice_plot("Cell-type markers", "No markers passed these thresholds."))
  ranked <- markers[order(markers$p_val_adj, -markers$avg_log2FC), , drop = FALSE]
  genes <- unique(unlist(lapply(split(ranked$gene, ranked$cell_type), head, n = top_n)))
  mat <- xs_get_data(obj)[intersect(genes, rownames(obj)), , drop = FALSE]
  groups <- factor(obj$xs_cell_type, levels = xs_natural_levels(obj$xs_cell_type))
  design <- Matrix::sparse.model.matrix(~ groups - 1)
  avg <- as.matrix(mat %*% design)
  avg <- sweep(avg, 2, as.numeric(table(groups)), "/")
  colnames(avg) <- levels(groups)
  scaled <- t(scale(t(avg))); scaled[!is.finite(scaled)] <- 0
  z <- as.data.frame(as.table(scaled), responseName = "z_score")
  names(z)[1:2] <- c("gene", "cell_type")
  ggplot2::ggplot(z, ggplot2::aes(cell_type, gene, fill = z_score)) +
    ggplot2::geom_tile() + ggplot2::scale_fill_gradient2(low = "#3468a1",
      mid = "white", high = "#c53c47", midpoint = 0) +
    ggplot2::theme_minimal() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(title = "Cell-type markers: mean normalized expression", x = NULL, y = NULL,
      caption = "All retained cells contribute to each cell-type mean; values scaled per gene.")
}

# Moran's I or Geary's C (method = "geary": the bars show 1 - C, so longer
# bars mean stronger spatial autocorrelation for both methods)
xs_autocorr_plot <- function(result, method = "moran", style = "bar", ds = NULL) {
  if (is.null(result)) return(NULL)
  if (!identical(method, "geary")) return(xs_moran_plot(result, style, ds))
  z <- result[is.finite(result$geary_c), , drop = FALSE]
  z$moran_i <- 1 - z$geary_c
  z <- z[order(-z$moran_i), , drop = FALSE]
  p <- xs_moran_plot(z, style, ds)
  if (!inherits(p, "ggplot") || identical(style, "spatial")) return(p)
  lab <- "1 - Geary's C"
  p + switch(style,
    significance = ggplot2::labs(x = lab, title = "Geary's C: spatial autocorrelation versus significance"),
    expression = ggplot2::labs(y = lab, title = "Geary's C: expression versus spatial autocorrelation"),
    ggplot2::labs(y = lab, title = "Top spatially autocorrelated genes (Geary's C)"))
}

xs_moran_plot <- function(result, style = "bar", ds = NULL, top_n = 30L) {
  if (is.null(result)) return(NULL)
  z <- head(result[is.finite(result$moran_i), , drop = FALSE], top_n)
  if (!nrow(z)) return(xs_notice_plot("Spatial statistics", "No finite Moran's I values."))
  if (style == "spatial") return(xs_spatial_plot(ds, feature = z$gene[1], show_image = FALSE,
    title = paste("Top spatially variable gene:", z$gene[1])))
  # Two more views from MerscopeFlow: effect versus significance and expression
  # versus autocorrelation (display only, no rerun).
  if (style %in% c("significance", "expression")) {
    z$significance <- -log10(pmax(z$fdr, 1e-300))
    p <- if (style == "significance")
      ggplot2::ggplot(z, ggplot2::aes(moran_i, significance, label = gene)) +
        ggplot2::labs(title = "Spatial autocorrelation versus significance", x = "Moran's I", y = "-log10 FDR") else
      ggplot2::ggplot(z, ggplot2::aes(mean_expression, moran_i, label = gene)) +
        ggplot2::labs(title = "Expression versus spatial autocorrelation", x = "Mean normalized expression", y = "Moran's I")
    p <- p + ggplot2::geom_point(colour = "#2c7fb8", size = 2.2) + davis_theme()
    return(if (requireNamespace("ggrepel", quietly = TRUE)) p + ggrepel::geom_text_repel(size = 3, max.overlaps = 30) else
      p + ggplot2::geom_text(size = 3, vjust = -0.6))
  }
  z$gene <- factor(z$gene, levels = rev(unique(z$gene)))
  p <- ggplot2::ggplot(z, ggplot2::aes(gene, moran_i, color = -log10(pmax(fdr, 1e-300))))
  p <- switch(style,
    dot = p + ggplot2::geom_point(size = 3),
    lollipop = p + ggplot2::geom_segment(ggplot2::aes(xend = gene, y = 0, yend = moran_i)) + ggplot2::geom_point(size = 3),
    p + ggplot2::geom_col(ggplot2::aes(fill = -log10(pmax(fdr, 1e-300)))))
  p + ggplot2::coord_flip() + ggplot2::scale_color_viridis_c() +
    ggplot2::scale_fill_viridis_c() + ggplot2::theme_classic() +
    ggplot2::labs(title = "Top spatially variable genes", x = NULL, y = "Moran's I",
      color = "-log10 FDR", fill = "-log10 FDR")
}

xs_assign_groups <- function(ds, mapping) {
  mapping <- as.data.frame(mapping, stringsAsFactors = FALSE)
  if (!all(c("sample", "condition") %in% names(mapping)) ||
      anyNA(mapping$sample) || anyDuplicated(mapping$sample) ||
      anyNA(mapping$condition) || any(!nzchar(trimws(mapping$condition))))
    stop("Use one row per sample and a non-empty condition for every sample.")
  samples <- unique(as.character(ds$raw_object$sample))
  if (!setequal(samples, as.character(mapping$sample))) stop("Mapping must contain exactly the loaded samples.")
  fields <- intersect(c("condition", "batch", "donor"), names(mapping))
  for (key in c("raw_object", "object")) {
    obj <- ds[[key]]
    for (field in fields) obj[[field]] <- as.character(mapping[[field]][match(obj$sample, mapping$sample)])
    obj$xs_sample_group <- paste(obj$condition, obj$sample, sep = " — ")
    obj@misc$xs_sample_manifest <- mapping
    ds[[key]] <- obj
  }
  ds$sample_manifest <- mapping
  ds
}

xs_pca_plot <- function(obj, group_by = "sample") {
  if (!"pca" %in% names(obj@reductions)) return(NULL)
  md <- obj[[]]
  if (!group_by %in% names(md)) group_by <- "orig.ident"
  obj[[group_by]] <- factor(md[[group_by]], levels = xs_natural_levels(md[[group_by]]))
  Seurat::DimPlot(obj, reduction = "pca", group.by = group_by, raster = FALSE) +
    ggplot2::theme_classic() + ggplot2::labs(title = paste("PCA by", group_by))
}

xs_enrichment_controls <- function(prefix, diagnostics = TRUE) {
  id <- function(x) paste0(prefix, "_", x)
  shiny::tagList(
    shiny::numericInput(id("marker_fdr"), "Marker adjusted-P cutoff (ORA)", .05, .000001, 1, .01),
    shiny::numericInput(id("p_cutoff"), "Enrichment nominal P cutoff", .05, .000001, 1, .01),
    shiny::numericInput(id("fdr_cutoff"), "Enrichment adjusted-P / FDR cutoff", .05, .000001, 1, .01),
    shiny::numericInput(id("min_size"), "Minimum panel genes per gene set", 3, 1, 10000),
    shiny::numericInput(id("max_size"), "Maximum panel genes per gene set", 500, 1, 50000),
    shiny::numericInput(id("min_pct"), "DE minimum expressing fraction", 0, 0, 1, .05),
    shiny::numericInput(id("max_cells"), "Cells per identity (0 = all)", 0, 0, 1000000),
    shiny::numericInput(id("max_terms"), "Maximum displayed terms per identity", 12, 1, 100),
    shiny::numericInput(id("seed"), "Random seed", 1234, 1, 2147483646),
    if (isTRUE(diagnostics)) shiny::verbatimTextOutput(id("diagnostics")))
}

xs_enrichment_settings <- function(input, prefix) {
  get <- function(x, default) input[[paste0(prefix, "_", x)]] %||% default
  cap <- get("max_cells", 0)
  list(padj_cutoff = get("marker_fdr", .05), pvalue_cutoff = get("p_cutoff", .05),
    fdr_cutoff = get("fdr_cutoff", .05),
    min_gs_size = get("min_size", 3), max_gs_size = get("max_size", 500),
    de_min_pct = get("min_pct", 0), max_cells_per_ident = if (cap > 0) cap else Inf,
    seed = get("seed", 1234))
}

xs_enrichment_diagnostics <- function(result) {
  if (is.null(result)) return(NULL)
  ids <- result$identities
  do.call(rbind, lapply(ids, function(id) {
    count <- if ("identity" %in% names(result$table)) sum(result$table$identity == id) else 0L
    err <- unname(result$errors[id]); if (!length(err) || is.na(err)) err <- ""
    data.frame(identity = id, enriched_terms = count,
      status = if (nzchar(err)) "failed" else if (count) "complete" else "no significant terms",
      detail = if (nzchar(err)) err else if (!count)
        "No terms meet the selected thresholds in the measured panel." else "",
      panel_genes = result$provenance$panel_genes, stringsAsFactors = FALSE)
  }))
}

xs_enrichment_safe_plot <- function(result, style = "dot", ...) {
  if (is.null(result)) return(NULL)
  if (!nrow(result$table)) return(xs_notice_plot("Enrichment diagnostics",
    paste(xs_enrichment_diagnostics(result)$detail, collapse = "\n")))
  tryCatch(xs_enrichment_plot(result, style = style, ...),
    error = function(e) xs_notice_plot(paste("Plot unavailable:", style), conditionMessage(e)))
}
