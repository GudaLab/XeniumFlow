# Xenium QC and independent per-section image panels.
xs_qc_metrics <- function(obj) {
  md <- obj[[]]
  out <- data.frame(cell = rownames(md), transcripts = md$nCount_Xenium,
    genes = md$nFeature_Xenium, center_x = md$center_x, center_y = md$center_y)
  for (field in c("percent_mito", "cell_area", "nucleus_area", "negative_control_pct",
                  "nucleus_area_fraction", "nuclear_transcript_fraction"))
    out[[field]] <- if (field %in% names(md)) as.numeric(md[[field]]) else NA_real_
  for (field in intersect(c("sample", "condition", "accession"), names(md))) out[[field]] <- md[[field]]
  out
}

xs_filter_qc <- function(ds, min_counts = 10, min_features = 3, max_counts = Inf,
  min_volume = 0, max_volume = Inf, min_solidity = 0, max_features = Inf,
  max_mito = 100, max_negative = 100) {
  values <- c(min_counts, min_features, max_counts, min_volume, max_volume, max_features, max_mito, max_negative)
  if (length(values) != 8L || anyNA(values) || any(values < 0) ||
      min_counts > max_counts || min_features > max_features || min_volume > max_volume)
    stop("QC bounds must be non-negative and minimums must not exceed maximums.")
  obj <- ds$raw_object; md <- obj[[]]
  fail <- data.frame(counts_low = md$nCount_Xenium < min_counts, counts_high = md$nCount_Xenium > max_counts,
    genes_low = md$nFeature_Xenium < min_features, genes_high = md$nFeature_Xenium > max_features)
  if ("cell_area" %in% names(md)) fail$cell_area <- !is.na(md$cell_area) &
    (md$cell_area < min_volume | md$cell_area > max_volume)
  if ("percent_mito" %in% names(md)) fail$mitochondrial <- !is.na(md$percent_mito) & md$percent_mito > max_mito
  if ("negative_control_pct" %in% names(md)) fail$negative_controls <- !is.na(md$negative_control_pct) & md$negative_control_pct > max_negative
  keep <- rowSums(fail) == 0
  if (sum(keep) < 20L) stop("QC retains fewer than 20 cells; relax thresholds.")
  obj$passes_QC <- keep
  ds$raw_object <- obj; ds$object <- subset(obj, cells = colnames(obj)[keep])
  ds$qc_keep <- data.frame(cell = rownames(md), retained = keep, fail)
  settings <- as.list(setNames(values, c("min_counts","min_genes","max_counts","min_cell_area","max_cell_area","max_genes","max_mito_pct","max_negative_pct")))
  ds$object@misc$xs_qc <- list(parameters = settings, evaluated = ncol(obj), retained = sum(keep),
    excluded_by_rule = colSums(fail), timestamp = as.character(Sys.time()))
  ds$raw_object@misc$xs_qc <- ds$object@misc$xs_qc
  ds
}

xs_qc_violin_plot <- function(obj, show_points = FALSE) {
  qc <- xs_qc_metrics(obj)
  fields <- intersect(c("transcripts", "genes", "cell_area", "negative_control_pct", "percent_mito"), names(qc))
  fields <- fields[vapply(qc[fields], function(x) any(is.finite(x)), logical(1))]
  long <- do.call(rbind, lapply(fields, function(f)
    data.frame(metric = f, value = qc[[f]], sample = qc$sample %||% "Sample")))
  p <- ggplot(long, aes(sample, value, fill = sample)) + geom_violin(scale = "width", na.rm = TRUE) +
    geom_boxplot(width = .12, outlier.shape = NA, na.rm = TRUE) +
    facet_wrap(~metric, scales = "free_y") + theme_classic() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none") +
    labs(x = NULL, y = NULL, title = "Xenium QC distributions (current cells)")
  if (show_points) p <- p + geom_point(position = position_jitter(width = .12, seed = 7), size = .2, alpha = .2)
  p
}

xs_spatial_plot_single <- xs_spatial_plot
# The section plots need only the cell metadata and the plotted gene. A light
# object (metadata plus the gene as a metadata column) avoids copying every
# assay layer and the raw object when the sections are split, which otherwise
# needs several hundred MB per figure on full-size Xenium data.
xs_spatial_plot_object <- function(obj, feature = NULL) {
  md <- obj[[]]
  if (length(feature) == 1L && !is.na(feature) && feature %in% rownames(obj) && !feature %in% names(md))
    md[[feature]] <- as.numeric(xs_get_data(obj)[feature, rownames(md)])
  n <- nrow(md)
  dummy <- Matrix::sparseMatrix(i = rep(1L, n), j = seq_len(n), x = rep(1, n), dims = c(2L, n),
                                dimnames = list(c("xsplotcells", "xsplotempty"), rownames(md)))
  out <- suppressWarnings(SeuratObject::CreateSeuratObject(dummy, assay = "xsplot"))
  out@meta.data <- md
  out@misc <- obj@misc
  out
}
xs_spatial_plot <- function(ds, obj = ds$object, group_by = "seurat_clusters", feature = NULL,
  channel = NULL, show_image = TRUE, image_opacity = .65, point_size = .8,
  show_boundaries = FALSE, border_size = NULL, crop = NULL, molecule_genes = NULL,
  molecule_max = 10000L, dark = FALSE, title = NULL, labels = FALSE, split_by = "") {
  ds$object <- xs_spatial_plot_object(obj, feature)
  ds$raw_object <- NULL
  if (!is.null(channel) && channel %in% names(ds$images) && !is.null(ds$images[[channel]]$sample))
    ds <- xs_subset_dataset(ds, sample = ds$images[[channel]]$sample)
  md <- ds$object[[]]
  samples <- if ("sample" %in% names(md)) unique(as.character(md$sample)) else "Sample"
  if (length(samples) > 8L) stop("Display up to eight sections at once; use the image selector or Interactive ROI sample selector.")
  value <- if (!is.null(feature) && feature %in% rownames(ds$object)) as.numeric(xs_get_data(ds$object)[feature, ]) else
    if (!is.null(feature) && feature %in% names(md) && is.numeric(md[[feature]])) md[[feature]] else NULL
  limits <- if (length(value)) range(value, finite = TRUE) else NULL
  groups <- if (group_by %in% names(md)) xs_natural_levels(md[[group_by]]) else NULL
  cols <- if (length(groups)) setNames(xs_palette(length(groups)), groups) else NULL
  sections <- if ("sample" %in% names(md)) split(md, as.character(md$sample)) else list(md)
  span_x <- max(vapply(sections, function(m) diff(range(m$center_x)), numeric(1)))
  span_y <- max(vapply(sections, function(m) diff(range(m$center_y)), numeric(1)))
  plots <- lapply(samples, function(s) {
    part <- if ("sample" %in% names(md)) xs_subset_dataset(ds, sample = s) else ds
    if (length(part$images) && is.null(channel)) ch <- names(part$images)[1] else ch <- channel
    cells <- part$object[[]]
    current_crop <- crop
    if (is.null(current_crop)) {
      xr <- range(cells$center_x); yr <- range(cells$center_y)
      half_x <- max(1, span_x*.53); half_y <- max(1, span_y*.53)
      current_crop <- c(mean(xr)+c(-half_x,half_x), mean(yr)+c(-half_y,half_y))
    }
    # Preserve visible fills in full-section views; recover detail on zoom.
    # An explicitly supplied border_size still overrides this display-only rule.
    if (!is.numeric(current_crop) || length(current_crop) != 4L || any(!is.finite(current_crop)))
      stop("Enter four finite numeric coordinates for the crop.")
    if (current_crop[1] >= current_crop[2] || current_crop[3] >= current_crop[4])
      stop("Crop minimum coordinates must be smaller than maximum coordinates.")
    current_border <- border_size %||% (.12 * min(1, 1000 / max(
      diff(current_crop[1:2]), diff(current_crop[3:4]))))
    p <- xs_spatial_plot_single(part, group_by = group_by, feature = feature, channel = ch,
      show_image = show_image, image_opacity = image_opacity, point_size = point_size,
      show_boundaries = show_boundaries, border_size = current_border, crop = current_crop,
      molecule_genes = molecule_genes, molecule_max = molecule_max, dark = dark,
      title = if (length(samples)>1) {
        if (nzchar(split_by) && split_by %in% names(cells))
          paste(s, paste(unique(cells[[split_by]]), collapse = ", "), sep = " — ") else s
      } else title)
    if (isTRUE(labels) && is.null(feature) && group_by %in% names(cells)) {
      lab <- stats::aggregate(cells[c("center_x", "center_y")],
        list(label = as.character(cells[[group_by]])), stats::median)
      lab <- lab[lab$center_x >= current_crop[1] & lab$center_x <= current_crop[2] &
        lab$center_y >= current_crop[3] & lab$center_y <= current_crop[4], , drop = FALSE]
      p <- p + ggrepel::geom_label_repel(data = lab, ggplot2::aes(center_x, center_y, label = label),
        inherit.aes = FALSE, size = 3, color = "#182635", fill = "white", alpha = .85,
        seed = 1234, max.overlaps = Inf, min.segment.length = 0, box.padding = .4)
    }
    # Common scales across sections. Molecules have their own separate scale.
    if (is.null(molecule_genes) || !length(molecule_genes)) {
      # Replace these scales deliberately without duplicate-scale messages.
      p$scales$scales <- Filter(function(scale)
        !any(scale$aesthetics %in% c("colour", "color", "fill")), p$scales$scales)
      if (!is.null(limits)) {
        # Collected horizontal color bars need space for full transcript-count
        # labels; the compact discrete legend keys otherwise squash the scale.
        value_guide <- if (length(samples) > 1L) ggplot2::guide_colorbar(
          barwidth = grid::unit(6, "cm"), barheight = grid::unit(.35, "cm"),
          direction = "horizontal", title.position = "top") else "colourbar"
        p <- p + scale_color_viridis_c(limits = limits, option = "magma", name = feature,
          guide = value_guide)
        if (show_boundaries) p <- p + scale_fill_viridis_c(limits = limits, option = "magma", name = feature,
          guide = value_guide)
      } else if (length(cols)) {
        p <- p + scale_color_manual(values = cols, limits = groups, drop = FALSE, name = group_by)
        if (show_boundaries) p <- p + scale_fill_manual(values = cols, limits = groups, drop = FALSE, name = group_by)
      }
    }
    p
  })
  if (length(plots) == 1L) plots[[1]] else {
    combined <- patchwork::wrap_plots(plots, ncol = min(2L,length(plots)), guides = "collect") +
      patchwork::plot_annotation(title = title %||% paste("Spatial", feature %||% group_by),
        caption = "Independent tissue sections; identical physical scale across panels.",
        theme = theme(plot.background = element_rect(fill = if (dark) "#07111f" else "white", color = NA),
          plot.title = element_text(color = if (dark) "#e6edf7" else "#17212b", face = "bold"),
          plot.caption = element_text(color = if (dark) "#e6edf7" else "#17212b")))
    combined & theme(legend.position = "bottom", legend.text = element_text(size = 9),
      legend.key.size = grid::unit(.35, "cm"), plot.title = element_text(size = 13))
  }
}

xs_roi_table <- function(obj, cells) {
  cells <- intersect(cells, colnames(obj))
  if (!length(cells)) return(NULL)
  data.frame(cell = cells, obj[[]][cells, , drop = FALSE], row.names = NULL, check.names = FALSE)
}

# Saved region labels (the xs_roi metadata column) -------------------------------
xs_roi_saved_labels <- function(obj) {
  md <- obj[[]]
  if (!"xs_roi" %in% names(md)) return(character())
  lab <- unique(as.character(md$xs_roi))
  xs_natural_levels(lab[!is.na(lab) & nzchar(lab) & lab != "Unassigned"])
}

xs_roi_default_group <- function(md) {
  for (g in c("xs_cell_type", "seurat_clusters", "sample")) if (g %in% names(md)) return(g)
  names(md)[1]
}

# One row per labelled cell: region, section, cluster/cell type and position.
xs_roi_saved_cells <- function(obj) {
  labels <- xs_roi_saved_labels(obj)
  if (!length(labels)) return(NULL)
  md <- obj[[]]
  keep <- as.character(md$xs_roi) %in% labels
  md <- md[keep, , drop = FALSE]
  cols <- intersect(c("sample", "condition", "seurat_clusters", "xs_cell_type", "center_x",
    "center_y", "cell_area", "nCount_Xenium", "nFeature_Xenium"), names(md))
  out <- data.frame(cell = rownames(md), region = as.character(md$xs_roi),
    md[, cols, drop = FALSE], row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  if ("xs_cell_type" %in% names(out)) names(out)[names(out) == "xs_cell_type"] <- "cell_type"
  out[order(match(out$region, labels), out$cell), , drop = FALSE]
}

# Cells per region and group (cluster, cell type, ...) with percentages.
xs_roi_composition <- function(obj, group_by = NULL) {
  labels <- xs_roi_saved_labels(obj)
  if (!length(labels)) return(NULL)
  md <- obj[[]]
  group_by <- if (length(group_by) == 1L && group_by %in% names(md)) group_by else xs_roi_default_group(md)
  md <- md[as.character(md$xs_roi) %in% labels, , drop = FALSE]
  tab <- as.data.frame(table(region = factor(as.character(md$xs_roi), labels),
    group = factor(as.character(md[[group_by]]), xs_natural_levels(md[[group_by]]))),
    stringsAsFactors = FALSE)
  names(tab)[3] <- "cells"
  tab <- tab[tab$cells > 0, , drop = FALSE]
  totals <- tapply(tab$cells, tab$region, sum)
  tab$region_cells <- as.integer(totals[tab$region])
  tab$percent_of_region <- round(100 * tab$cells / tab$region_cells, 2)
  sections <- tapply(as.character(md$sample %||% rep("Sample", nrow(md))), as.character(md$xs_roi),
    function(x) paste(unique(x), collapse = ", "))
  tab$sections <- unname(sections[tab$region])
  data.frame(region = tab$region, grouping = group_by, group = tab$group, cells = tab$cells,
    region_cells = tab$region_cells, percent_of_region = tab$percent_of_region,
    sections = tab$sections, stringsAsFactors = FALSE)
}

# Sections that contain saved regions: all cells in grey, labelled cells by region.
xs_roi_saved_map <- function(obj, point_size = 0.5) {
  labels <- xs_roi_saved_labels(obj)
  if (!length(labels)) return(NULL)
  md <- obj[[]]
  md$sample <- if ("sample" %in% names(md)) as.character(md$sample) else "Sample"
  md$region <- as.character(md$xs_roi)
  sections <- unique(md$sample[md$region %in% labels])
  md <- md[md$sample %in% sections, , drop = FALSE]
  bg <- md[!md$region %in% labels, , drop = FALSE]
  if (nrow(bg) > 150000L) bg <- bg[unique(round(seq(1, nrow(bg), length.out = 150000L))), , drop = FALSE]
  fg <- md[md$region %in% labels, , drop = FALSE]
  fg$region <- factor(fg$region, labels)
  bg$sample <- factor(bg$sample, sections); fg$sample <- factor(fg$sample, sections)
  ggplot() +
    geom_point(data = bg, aes(center_x, center_y), color = "grey85", size = point_size * .6) +
    geom_point(data = fg, aes(center_x, center_y, color = region), size = point_size) +
    scale_color_manual(values = stats::setNames(xs_palette(length(labels)), labels), name = "Region",
      drop = FALSE) +
    guides(color = guide_legend(override.aes = list(size = 3))) +
    facet_wrap(~sample, scales = "fixed", ncol = min(2L, length(sections))) +
    coord_fixed() + theme_classic(base_size = 12) +
    theme(strip.background = element_rect(fill = "white", color = "#17212b", linewidth = .2),
      strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold")) +
    labs(title = "Saved regions of interest", x = "X (µm)", y = "Y (µm)")
}

xs_roi_composition_plot <- function(obj, group_by = NULL) {
  tab <- xs_roi_composition(obj, group_by)
  if (is.null(tab) || !nrow(tab)) return(NULL)
  lev <- xs_natural_levels(tab$group)
  tab$group <- factor(tab$group, lev)
  tab$region <- factor(tab$region, xs_roi_saved_labels(obj))
  totals <- unique(tab[c("region", "region_cells")])
  ggplot(tab, aes(region, percent_of_region, fill = group)) +
    geom_col(width = .75, color = "white", linewidth = .2) +
    geom_text(data = totals, aes(region, 102, label = paste0("n=", region_cells)), inherit.aes = FALSE,
      vjust = 0, size = 3.2) +
    scale_fill_manual(values = stats::setNames(xs_palette(length(lev)), lev),
      name = gsub("_", " ", if (identical(tab$grouping[1], "xs_cell_type")) "cell type" else tab$grouping[1])) +
    scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = if (length(levels(tab$region)) > 4) 35 else 0,
      hjust = if (length(levels(tab$region)) > 4) 1 else .5), plot.title = element_text(face = "bold")) +
    labs(title = "Composition of saved regions", x = "Region", y = "Cells in region (%)")
}

xs_roi_ui <- function() {
  xs_analysis_page("roi", stages = character(),
    settings = xs_settings_box("Selection",
      selectInput("roi_sample", "Tissue section", character()),
      selectInput("roi_group", "Color by", character()),
      selectizeInput("roi_gene", "Or color by gene", choices = c("None" = ""), options = list(maxItems = 1)),
      checkboxInput("roi_show_image", "Show registered morphology", TRUE),
      numericInput("roi_display_limit", "Maximum interactive cells", 50000, 100, 100000, 1000),
      xs_help("Use box or lasso selection in the toolbar. Hover for cell details. The view shows a deterministic subset above the display limit; selected IDs always refer to displayed cells."),
      textInput("roi_label", "Region label", "ROI_1"),
      xs_run_button("label_roi", "Save region label", "tag"),
      xs_secondary_button("clear_roi", "Clear selection", "eraser"),
      verbatimTextOutput("roi_status"),
      tags$hr(),
      tags$h4("Saved regions"),
      xs_help("Saved region labels are stored in the 'xs_roi' metadata column, can be used for coloring and grouping on other pages, and are included in Bulk Downloads (Interactive_ROI folder)."),
      selectInput("roi_comp_group", "Region composition by", character()),
      selectInput("roi_remove_label", "Saved region", character()),
      xs_secondary_button("remove_roi", "Remove this region label", "trash")),
    results = tagList(
      xs_box_kind(box(width = 12, title = "Spatial canvas", status = "warning", solidHeader = TRUE,
        collapsible = TRUE,
        xs_help("Interactive view: use the plot toolbar to zoom, pan, select and save a snapshot."),
        plotly::plotlyOutput("roi_canvas", height = 650)), "figure"),
      xs_plot_box_ui("roi_export", "Selected cells in spatial context", 500),
      xs_plot_box_ui("roi_umap", "Selected cells in UMAP", 450),
      xs_table_box_ui("roi_cells", "Selected cell metadata"),
      xs_plot_box_ui("roi_saved_map", "Saved regions in tissue", 550),
      xs_plot_box_ui("roi_saved_comp", "Saved region composition", 450),
      xs_table_box_ui("roi_saved_summary", "Saved region composition table"),
      xs_table_box_ui("roi_saved_cells", "Saved region cells")))
}

xs_roi_server <- function(input, output, session, rv, registry, shared) {
  selected <- shiny::reactiveVal(character())
  observe({ rv$roi_selection <- selected() })
  # A new dataset clears the selection; edits of the current one (for example
  # a saved region label) do not. observeEvent fires on every change of
  # rv$dataset, so compare the load time explicitly.
  loaded_at <- NULL
  observeEvent(rv$dataset$loaded_at, {
    if (!identical(loaded_at, rv$dataset$loaded_at)) selected(character())
    loaded_at <<- rv$dataset$loaded_at
  }, ignoreNULL = TRUE)
  # The selection refers to the displayed cells, which change only with the
  # section and the display limit (not with the coloring).
  observeEvent(list(input$roi_sample, input$roi_display_limit), selected(character()), ignoreInit = TRUE)
  observe({
    req(rv$dataset)
    obj <- rv$dataset$object; md <- obj[[]]
    samples <- unique(as.character(md$sample))
    updateSelectInput(session, "roi_sample", choices = samples,
      selected = if (length(isolate(input$roi_sample)) == 1L && isolate(input$roi_sample) %in% samples) isolate(input$roi_sample) else samples[1])
    groups <- names(md)[vapply(md, function(x) (is.character(x) || is.factor(x)) && length(unique(x)) < 100, logical(1))]
    old <- isolate(input$roi_group)
    updateSelectInput(session, "roi_group", choices = groups,
      selected = if (length(old) == 1L && old %in% groups) old else if ("seurat_clusters" %in% groups) "seurat_clusters" else "sample")
    updateSelectizeInput(session, "roi_gene", choices = c("None" = "", rownames(obj)),
      selected = isolate(input$roi_gene) %||% "", server = TRUE)
    comp <- setdiff(groups, c("xs_roi", "orig.ident"))
    old_comp <- isolate(input$roi_comp_group)
    updateSelectInput(session, "roi_comp_group", choices = comp,
      selected = if (length(old_comp) == 1L && old_comp %in% comp) old_comp else xs_roi_default_group(md))
    saved <- xs_roi_saved_labels(obj)
    updateSelectInput(session, "roi_remove_label", choices = saved,
      selected = if (length(saved)) { o <- isolate(input$roi_remove_label); if (length(o) == 1L && o %in% saved) o else saved[length(saved)] } else character())
    selected(intersect(isolate(selected()), colnames(obj)))
  })
  output$roi_canvas <- plotly::renderPlotly({
    req(rv$dataset, input$roi_sample)
    ds <- xs_subset_dataset(rv$dataset, sample = input$roi_sample)
    md <- ds$object[[]]
    cap <- max(100L, min(100000L, as.integer(input$roi_display_limit %||% 50000)))
    if (nrow(md)>cap) md <- md[unique(round(seq(1,nrow(md),length.out=cap))), , drop = FALSE]
    md$cell <- rownames(md)
    gene <- input$roi_gene %||% ""
    md$value <- if (nzchar(gene) && gene %in% rownames(ds$object)) as.numeric(xs_get_data(ds$object)[gene, md$cell]) else
      factor(md[[input$roi_group %||% "sample"]])
    md$hover <- paste0("Cell: ", md$cell, "<br>Section: ", input$roi_sample,
      "<br>Value: ", md$value, "<br>Transcripts: ", md$nCount_Xenium)
    p <- plotly::plot_ly(md, x=~center_x, y=~center_y, key=~cell, color=~value,
      text=~hover, hoverinfo="text", type="scattergl", mode="markers",
      marker=list(size=4, opacity=.8), source="xs_roi")
    images <- list()
    if (isTRUE(input$roi_show_image) && length(ds$images)) {
      im <- ds$images[[1]]; ex <- ds$extents[[1]]
      # Raster rows in the analysis object run bottom-to-top; restore image file order.
      tmp <- tempfile(fileext=".png")
      raster <- im$raster[nrow(im$raster):1, , drop=FALSE]
      magick::image_write(magick::image_read(raster), tmp, format="png")
      uri <- base64enc::dataURI(file=tmp,mime="image/png"); unlink(tmp)
      images <- list(list(source=uri, xref="x", yref="y", x=ex$xmin, y=ex$ymin,
        sizex=ex$xmax-ex$xmin, sizey=ex$ymax-ex$ymin, xanchor="left", yanchor="top",
        sizing="stretch", opacity=.7, layer="below"))
    }
    p <- plotly::layout(p, dragmode="lasso", images=images,
      xaxis=list(title="X (µm)", range=range(md$center_x)),
      yaxis=list(title="Y (µm)", range=rev(range(md$center_y)), scaleanchor="x"),
      paper_bgcolor="white", plot_bgcolor="white", uirevision=input$roi_sample)
    p <- plotly::event_register(p, "plotly_selected")
    plotly::config(p, displaylogo = FALSE,
      toImageButtonOptions = list(format = "jpeg", filename = "XeniumFlow_ROI", width = 1600, height = 1000))
  })
  observeEvent(if (identical(input$tabs, "roi")) plotly::event_data("plotly_selected", source="xs_roi") else NULL, {
    event <- plotly::event_data("plotly_selected", source="xs_roi")
    if (!is.null(event$key)) selected(intersect(as.character(event$key), colnames(rv$dataset$object)))
  })
  observeEvent(input$clear_roi, selected(character()))
  observeEvent(input$label_roi, {
    req(rv$dataset)
    cells <- intersect(selected(), colnames(rv$dataset$object))
    label <- trimws(input$roi_label %||% "")
    if (!length(cells) || !nzchar(label)) {
      showNotification("Select cells and enter a region label.", type="warning"); return()
    }
    ds <- rv$dataset
    for (field in c("object", "raw_object")) {
      obj <- ds[[field]]
      labels <- if ("xs_roi" %in% names(obj[[]])) as.character(obj$xs_roi) else rep("Unassigned",ncol(obj))
      labels[match(cells,colnames(obj))] <- label; obj$xs_roi <- labels; ds[[field]] <- obj
    }
    rv$dataset <- ds
    xs_log(shared, session, paste("Saved ROI", label, "for",length(cells),"cells"))
    showNotification(paste0("Saved region '", label, "' (", length(cells), " cells)."), type = "message")
    # suggest the next label
    if (grepl("_[0-9]+$", label)) updateTextInput(session, "roi_label",
      value = sub("[0-9]+$", as.integer(sub(".*_", "", label)) + 1L, label))
  })
  observeEvent(input$remove_roi, {
    req(rv$dataset)
    label <- input$roi_remove_label %||% ""
    if (!nzchar(label) || !label %in% xs_roi_saved_labels(rv$dataset$object)) {
      showNotification("No saved region is selected.", type = "warning"); return()
    }
    ds <- rv$dataset
    for (field in c("object", "raw_object")) {
      obj <- ds[[field]]
      if (!"xs_roi" %in% names(obj[[]])) next
      labels <- as.character(obj$xs_roi); labels[labels == label] <- "Unassigned"
      obj$xs_roi <- labels; ds[[field]] <- obj
    }
    rv$dataset <- ds
    xs_log(shared, session, paste("Removed ROI label", label))
  })
  output$roi_status <- renderText(paste(length(selected()),"cells selected"))
  xs_table_box_server("roi_cells", function() {
    if (is.null(rv$dataset)) return(NULL)
    xs_roi_table(rv$dataset$object, selected())
  }, registry, "ROI_selected_cells", "Interactive_ROI")
  xs_plot_box_server("roi_export", function() {
    if (is.null(rv$dataset) || !length(selected())) return(NULL)
    # only the selected cells are drawn: the raw counts are not needed
    ds <- rv$dataset; ds$raw_object <- NULL
    ds <- xs_subset_dataset(ds, cells=selected())
    xs_spatial_plot(ds, group_by=input$roi_group %||% "sample", show_boundaries=TRUE)
  }, registry, "ROI_spatial", "Interactive_ROI")
  xs_plot_box_server("roi_umap", function() {
    if (is.null(rv$dataset) || !length(selected()) || !"umap" %in% names(rv$dataset$object@reductions)) return(NULL)
    obj <- rv$dataset$object; xy <- Seurat::Embeddings(obj,"umap")
    tab <- data.frame(x=xy[,1], y=xy[,2], selected=rownames(xy) %in% selected())
    ggplot(tab,aes(x,y,color=selected))+geom_point(size=.6)+theme_classic()+
      scale_color_manual(values=c("grey80","#e05263"))+labs(title="Selected spatial cells in UMAP",x="UMAP 1",y="UMAP 2")
  }, registry, "ROI_UMAP", "Interactive_ROI")
  # Saved regions do not depend on the current selection, so they are always
  # part of the Interactive_ROI folder of Bulk Downloads once a label is saved.
  xs_plot_box_server("roi_saved_map", function() {
    if (is.null(rv$dataset)) return(NULL)
    xs_roi_saved_map(rv$dataset$object)
  }, registry, "ROI_saved_regions_map", "Interactive_ROI", 10, 8)
  xs_plot_box_server("roi_saved_comp", function() {
    if (is.null(rv$dataset)) return(NULL)
    xs_roi_composition_plot(rv$dataset$object, input$roi_comp_group)
  }, registry, "ROI_saved_region_composition", "Interactive_ROI", 9, 6)
  xs_table_box_server("roi_saved_summary", function() {
    if (is.null(rv$dataset)) return(NULL)
    xs_roi_composition(rv$dataset$object, input$roi_comp_group)
  }, registry, "ROI_saved_region_composition", "Interactive_ROI")
  xs_table_box_server("roi_saved_cells", function() {
    if (is.null(rv$dataset)) return(NULL)
    xs_roi_saved_cells(rv$dataset$object)
  }, registry, "ROI_saved_region_cells", "Interactive_ROI")
}
