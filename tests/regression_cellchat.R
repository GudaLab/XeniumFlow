#!/usr/bin/env Rscript
# Cell-Cell Communication page (CellChat, VisiumFlow layout): analysis on a
# synthetic spatial fixture, every overview and pathway figure, the tables, the
# server flow (run, pathway selection, reset on a parameter change) and the
# Bulk Downloads folder. Synthetic data are validation fixtures, not biology.
source("global.R")
if (!xs_cellchat_available()) {
  message("SKIP: CellChat (version 2 or later) is not installed.")
  quit(save = "no", status = 0)
}
options(xs.jobs.synchronous = TRUE, xs.draw.strict = TRUE)
local({
  set.seed(7)
  n <- 960L
  lr_genes <- c("Ptn", "Sdc1", "Ncl", "Ptprz1", "Thbs1", "Cd47", "Sdc4", "Cdh1", "Mdk", "Lrp1")
  genes <- c(lr_genes, paste0("Gene", 1:40))
  cl <- rep(c("0", "1", "2", "3"), each = n / 4)
  mu <- matrix(1, length(genes), n, dimnames = list(genes, paste0("cell_", seq_len(n))))
  mu["Ptn", cl == "0"] <- 12; mu["Mdk", cl == "0"] <- 8
  mu[c("Sdc1", "Ncl", "Ptprz1", "Lrp1"), cl == "1"] <- 10
  mu[c("Thbs1"), cl == "2"] <- 12; mu[c("Cd47", "Sdc4"), cl == "0"] <- 9
  mu["Cdh1", cl %in% c("1", "2")] <- 10
  mu[c("Lrp1", "Sdc4", "Cd47"), cl == "3"] <- 9; mu["Mdk", cl == "3"] <- 6
  counts <- Matrix::Matrix(matrix(stats::rpois(length(mu), mu), nrow(mu), dimnames = dimnames(mu)), sparse = TRUE)
  # two sections with intermixed groups ~10 um apart
  sample <- rep(c("S1", "S2"), length.out = n)
  md <- data.frame(sample = sample, condition = ifelse(sample == "S1", "Control", "Treatment"),
    center_x = runif(n, 0, 300) + ifelse(sample == "S2", 2000, 0), center_y = runif(n, 0, 300),
    cell_area = 80, row.names = colnames(counts))
  obj <- Seurat::CreateSeuratObject(counts, assay = "Xenium", meta.data = md)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$seurat_clusters <- factor(cl)
  obj$xs_cell_type <- factor(unname(c("0" = "Fibroblast", "1" = "Epithelial", "2" = "Unassigned", "3" = "Endothelial")[cl]))

  message("[1/4] CellChat analysis and figures")
  r <- xs_cellchat_run(obj, "seurat_clusters", "mouse", contact_range = 20, min_cells = 5)
  stopifnot(inherits(r$cellchat, "CellChat"), length(r$pathways$pathway) >= 1L,
    nrow(r$interactions) > 0L, all(c("source", "target", "ligand", "receptor", "prob", "pval",
      "pathway_name") %in% names(r$interactions)),
    identical(levels(r$cellchat@idents), c("Cluster0", "Cluster1", "Cluster2", "Cluster3")))
  tmp <- tempfile("xs_cellchat_"); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  pw <- r$pathways$pathway[1]
  figures <- list(count = xs_cellchat_circle_plot(r, "count"), weight = xs_cellchat_circle_plot(r, "weight", FALSE),
    heatmap = xs_cellchat_heatmap_plot(r), roles = xs_cellchat_roles_plot(r), river = xs_cellchat_river_plot(r),
    spatial = xs_cellchat_spatial_plot(r, pw), circle = xs_cellchat_pathway_circle(r, pw),
    chord = xs_cellchat_chord_plot(r, pw), path_heatmap = xs_cellchat_heatmap_plot(r, pw),
    hierarchy = xs_cellchat_hierarchy_plot(r, pw), bubble = xs_cellchat_bubble_plot(r, pw),
    contribution = xs_cellchat_contribution_plot(r, pw), expression = xs_cellchat_expression_plot(r, pw))
  for (nm in names(figures)) {
    p <- figures[[nm]]
    stopifnot(!is.null(p))
    for (fmt in c("png", "pdf")) {
      f <- file.path(tmp, paste0(nm, ".", fmt))
      xs_save_plot(p, f, fmt, 7, 6, 72)
      stopifnot(file.exists(f), file.info(f)$size > 1000)
    }
  }
  stopifnot(inherits(figures$count, "xs_draw"), inherits(figures$roles, "xs_draw"),
    inherits(figures$bubble, "ggplot"), inherits(figures$spatial, "patchwork"),
    nrow(xs_cellchat_pathway_interactions(r, pw)) > 0L,
    all(xs_cellchat_pathway_interactions(r, pw)$pathway_name == pw))
  bad <- tryCatch(xs_cellchat_chord_plot(r, "NOT_A_PATHWAY"), error = conditionMessage)
  stopifnot(is.character(bad), grepl("not among the significant", bad))
  # annotated cell types leave out 'Unassigned'
  r2 <- xs_cellchat_run(obj, "xs_cell_type", "mouse", contact_range = 20, min_cells = 5)
  stopifnot(identical(levels(r2$cellchat@idents), c("Endothelial", "Epithelial", "Fibroblast")), r2$n_cells == 720L)

  message("[2/4] Server flow")
  Sys.setenv(XS_DAVIS_VISITOR_FILE = file.path(tmp, "visits.txt"))
  server <- source("server.R", local = TRUE)$value
  shiny::testServer(server, {
    rv$dataset <- list(object = obj, raw_object = obj, images = list(), extents = list(),
                       species = "mouse", loaded_at = Sys.time())
    session$setInputs(lr_group = "seurat_clusters", lr_exclude_unassigned = TRUE, lr_organism = "mouse",
      lr_thresh_pc = 0, lr_thresh_fc = 0, lr_thresh_p = 0.05, lr_mean_method = "truncatedMean",
      lr_trim = 0.1, lr_distance_use = "FALSE", lr_scale_distance = "0.1", lr_interaction_range = 250,
      lr_contact_dependent = "TRUE", lr_contact_range = 20, lr_min_cells = 5, lr_pattern_k = 2,
      lr_show_label = "TRUE", lr_pathway_label = "TRUE")
    session$flushReact()
    session$setInputs(run_lr = 1)
    session$flushReact()
    stopifnot(!is.null(rv$lr), length(rv$lr$pathways$pathway) >= 1L,
      identical(rv$lr_pathway$pathway, rv$lr$pathways$pathway[1]),
      identical(shared$stages$communication$state, "complete"))
    summary_html <- as.character(output$lr_summary$html)
    stopifnot(grepl("groups (Seurat clusters); CellChatDB mouse", summary_html, fixed = TRUE),
      grepl("significant signaling pathway", summary_html))
    keys <- names(Filter(function(x) identical(x$page, "Cell_Cell_Communication"), registry$plots))
    stopifnot(length(keys) == 13L)
    for (k in keys) stopifnot(!is.null(registry$plots[[k]]$fun()))
    stopifnot(nrow(registry$tables$CellChat_interactions$fun()) > 0L,
      nrow(registry$tables$CellChat_significant_pathways$fun()) >= 1L,
      nrow(registry$tables$CellChat_pathway_interactions$fun()) > 0L)
    last <- tail(rv$lr$pathways$pathway, 1)
    session$setInputs(lr_pathway = last, run_lr_pathway = 1)
    session$flushReact()
    stopifnot(identical(rv$lr_pathway$pathway, last),
      all(registry$tables$CellChat_pathway_interactions$fun()$pathway_name == last))

    message("[3/4] Bulk Downloads folder")
    zip_file <- file.path(tmp, "bulk.zip")
    reg <- list(plots = Filter(function(x) identical(x$page, "Cell_Cell_Communication"), registry$plots),
      tables = Filter(function(x) identical(x$page, "Cell_Cell_Communication"), registry$tables))
    reg <- xs_add_export_variants(reg, rv$dataset, input, rv)
    xs_build_bulk_zip(reg, "png", 7, 6, 72, zip_file, auto_size = TRUE)
    files <- zip::zip_list(zip_file)$filename
    log <- readLines(unz(zip_file, "EXPORT_LOG.txt"))
    stopifnot(!any(grepl("^SKIP (plot|table) CellChat", log)),
      all(paste0("Cell_Cell_Communication/", c("CellChat_interactions_count.png",
        "CellChat_signaling_roles.png", "CellChat_communication_patterns.png", "CellChat_pathway_chord.png",
        "CellChat_pathway_spatial.png", "CellChat_interactions.csv", "CellChat_significant_pathways.csv")) %in% files),
      any(grepl(paste0("^Cell_Cell_Communication_Pathways/CellChat_", last, "_chord.png$"), files)))

    message("[4/4] A changed parameter clears the result")
    session$setInputs(lr_contact_range = 30)
    session$flushReact()
    stopifnot(is.null(rv$lr), is.null(rv$lr_pathway),
      is.null(registry$plots$CellChat_interactions_count$fun()))
  })
  Sys.unsetenv("XS_DAVIS_VISITOR_FILE")
  message("PASS: CellChat cell-cell communication analysis, figures, server flow and bulk export")
})
