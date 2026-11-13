xs_auto_plot_size <- function(p, width = 9, height = 7, dpi = 300) {
  dims <- attr(p, "xs_export_dims")
  if (length(dims) == 2L) { width <- dims[1]; height <- dims[2] } else {
    if (inherits(p, "patchwork")) {
      count <- length(p$patches$plots) + 1L
      nc <- p$patches$layout$ncol
      if (!length(nc) || is.na(nc)) nc <- min(3L, ceiling(sqrt(count)))
      width <- max(width, nc * 4.2); height <- max(height, ceiling(count/nc) * 3.8)
    } else if (inherits(p, "ggplot")) {
      layout <- tryCatch(ggplot2::ggplot_build(p)$layout$layout, error = function(e) NULL)
      if (!is.null(layout)) {
        width <- max(width, max(layout$COL) * 4.2)
        height <- max(height, max(layout$ROW) * 3.8)
      }
      d <- p$data
      if (is.data.frame(d)) {
        field <- intersect(c("Description", "gene", "label", "direction"), names(d))
        if (length(field)) height <- max(4, 2.5 + .26 * length(unique(d[[field[1]]])))
      }
    }
  }
  dims <- pmin(38, pmax(4, c(width, height)))
  # Preserve aspect ratio while obeying the shared raster safety budget.
  if (prod(ceiling(dims * dpi)) > 49e6) dims <- dims * sqrt(48e6 / prod(dims * dpi))
  dims
}

xs_snapshot_registry <- function(registry) {
  list(plots = lapply(registry$plots, function(it) {
    it$plot <- tryCatch(it$fun(), error = function(e) e)
    if (is.null(it$plot)) it["plot"] <- list(NULL)
    it$fun <- NULL; it
  }), tables = lapply(registry$tables, function(it) {
    it["data"] <- list(tryCatch(it$fun(), error = function(e) e))
    it$fun <- NULL; it
  }))
}

xs_add_export_variants <- function(registry, ds, input, results) {
  if (is.null(ds)) return(registry)
  obj <- ds$object; md <- obj[[]]
  add <- function(key, page, fun, width = 10, height = 8) {
    registry$plots[[key]] <<- list(page = page, fun = fun, width = width, height = height)
  }
  groups <- intersect(c("seurat_clusters", "xs_cell_type"), names(md))
  for (group in groups) for (split in c("", intersect(c("condition", "sample"), names(md))))
    for (labels in c(FALSE, TRUE)) local({
      g <- group; s <- split; lab <- labels
      suffix <- paste(g, if (nzchar(s)) paste0("split_", s) else "all",
        if (lab) "with_labels" else "without_labels", sep = "_")
      add(paste0("UMAP_", suffix), "Embedding_Variants",
        function() xs_umap_plot(obj, group_by = g, split_by = s, labels = lab))
      add(paste0("Spatial_", suffix), "Spatial_Variants",
        function() xs_spatial_plot(ds, group_by = g, split_by = s, labels = lab, dark = FALSE))
    })
  # genes of the last generated gene plot (at most 12 for the style variants)
  genes <- head(intersect(results$gene_plot$genes %||% input$gene_plot_genes %||% character(),
                          rownames(obj)), 12L)
  if (length(genes)) for (group in intersect(c("seurat_clusters", "condition", "xs_cell_type"), names(md)))
    for (style in c("dot", "ridge", "feature", "violin")) local({
      g <- group; st <- style
      add(paste("Gene", st, g, sep = "_"), "Gene_Plot_Variants",
        function() xs_gene_expression_plot(obj, genes, st, g))
    })
  if (!is.null(results$gene_de)) add("Gene_volcano_selected_comparison", "Gene_Plot_Variants",
    function() xs_gene_volcano_plot(results$gene_de, genes))
  if (is.null(results$gene_de) && length(input$gene_group_by) == 1L &&
      input$gene_group_by %in% names(md) && length(input$gene_ident_1) == 1L &&
      length(input$gene_ident_2) == 1L && input$gene_ident_1 != input$gene_ident_2 &&
      all(c(input$gene_ident_1, input$gene_ident_2) %in% as.character(md[[input$gene_group_by]]))) {
    cache <- new.env(parent = emptyenv())
    get_de <- function() {
      if (is.null(cache$result)) cache$result <- xs_two_level_de(obj,
        input$gene_group_by, input$gene_ident_1, input$gene_ident_2)
      cache$result
    }
    key <- paste("Gene_volcano", input$gene_group_by, input$gene_ident_1, "vs", input$gene_ident_2, sep = "_")
    add(key, "Gene_Plot_Variants", function() xs_gene_volcano_plot(get_de(), genes))
    registry$tables[[paste0(key, "_DE")]] <- list(page = "Gene_Plot_Variants", fun = get_de)
  }
  # Doublet Review: UMAP and tissue before / after the removal, every colouring
  for (when in c("before", "after")) local({
    w <- when
    snap <- results[[paste0("doublet_", w)]]
    if (is.null(snap)) return(NULL)
    colours <- intersect(c("doublet_call", "removal", "seurat_clusters", "xs_cluster_before_removal",
                           "xs_cell_type", "sample", "condition"), names(snap))
    for (cb in colours) for (sp in c("none", intersect("condition", names(snap)))) for (kind in c("umap", "spatial")) local({
      c1 <- cb; s1 <- sp; k <- kind
      add(paste(if (k == "umap") "UMAP" else "Tissue", w, "removal", c1, if (s1 == "none") "all" else paste0("split_", s1), sep = "_"),
          "Doublet_Review", function() davis_snapshot_plot(snap, k, c1, s1,
            title = paste(if (k == "umap") "UMAP" else "Tissue", w, "doublet removal")))
    })
  })
  for (style in c("bar", "dot", "lollipop", "spatial")) local({
    st <- style
    if (!is.null(results$moran)) add(paste0("Moran_", st), "Spatial_Statistics",
      function() xs_moran_plot(results$moran, st, ds))
  })
  # every significant CellChat signaling pathway (the page shows one at a time)
  if (!is.null(results$lr$cellchat)) for (pathway in results$lr$pathways$pathway) local({
    pw <- pathway; r <- results$lr; label <- !identical(input$lr_pathway_label, "FALSE")
    page <- "Cell_Cell_Communication_Pathways"
    views <- list(spatial = function() xs_cellchat_spatial_plot(r, pw),
      circle = function() xs_cellchat_pathway_circle(r, pw, label),
      chord = function() xs_cellchat_chord_plot(r, pw),
      heatmap = function() xs_cellchat_heatmap_plot(r, pw),
      hierarchy = function() xs_cellchat_hierarchy_plot(r, pw),
      bubble = function() xs_cellchat_bubble_plot(r, pw),
      contribution = function() xs_cellchat_contribution_plot(r, pw),
      gene_expression = function() xs_cellchat_expression_plot(r, pw))
    for (v in names(views)) add(paste("CellChat", pw, v, sep = "_"), page, views[[v]], 9, 8)
    registry$tables[[paste("CellChat", pw, "interactions", sep = "_")]] <<- list(page = page,
      fun = function() xs_cellchat_pathway_interactions(r, pw))
  })
  for (field in c("enrichment", "gsea", "pathway")) local({
    result <- results[[field]]
    if (is.null(result)) return(NULL)
    page <- paste0(result$analysis, "_Variants")
    for (style in c("dot", "bar", "lollipop")) local({
      st <- style; add(paste(result$analysis, st, sep = "_"), page,
        function() xs_enrichment_safe_plot(result, st, obj = obj))
    })
    for (identity in xs_natural_levels(result$identities)) local({
      id <- identity
      for (style in c("emap", "cnet", "cnet_circular", "heat", "upset", "tree",
                      if (result$analysis == "GO_ORA") "goplot",
                      if (result$analysis == "GSEA") c("ridge", "gsea_table"))) local({
        st <- style; add(paste(result$analysis, id, st, sep = "_"), page,
          function() xs_enrichment_safe_plot(result, st, identity = id, obj = obj))
      })
      terms <- as.data.frame(result$results[[id]])
      if (nrow(terms)) for (term in as.character(terms$ID)) local({
        selected <- term
        for (style in c("box", if (result$analysis == "GSEA") "running")) local({
          st <- style
          add(paste(result$analysis, id, selected, st, sep = "_"), page,
            function() xs_enrichment_safe_plot(result, st, identity = id, term = selected, obj = obj))
        })
      })
    })
  })
  registry
}
