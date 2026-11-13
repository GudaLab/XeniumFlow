#!/usr/bin/env Rscript
source("global.R")
options(xs.jobs.synchronous = TRUE)
local({
  tmp <- tempfile("xs_revision_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  stopifnot(identical(xs_natural_levels(c("10", "2", "1", "0")), c("0", "1", "2", "10")))
  set.seed(18)
  genes <- c("Tgfb1", "Tgfbr1", paste0("G", 1:18))
  counts <- matrix(rpois(20 * 160, 4), nrow = 20,
    dimnames = list(genes, paste0("c", 1:160)))
  counts["Tgfb1", 81:160] <- 0; counts["Tgfbr1", 1:80] <- 0
  md <- data.frame(sample = rep(c("S1", "S2"), each = 80),
    condition = rep(c("Control", "Treatment"), each = 80),
    center_x = rep(1:80, 2), center_y = rnorm(160),
    cell_area = 100, row.names = colnames(counts))
  obj <- CreateSeuratObject(Matrix(counts, sparse = TRUE), assay = "Xenium", meta.data = md)
  obj$seurat_clusters <- factor(rep(c("0", "1", "10", "2"), 40))
  obj$xs_cell_type <- rep(c("Type A", "Type B"), 80)
  obj <- xs_ensure_normalized(obj)
  obj[["umap"]] <- CreateDimReducObject(matrix(rnorm(320), ncol = 2,
    dimnames = list(colnames(obj), c("UMAP_1", "UMAP_2"))), key = "UMAP_", assay = "Xenium")
  ds <- list(object = obj, raw_object = obj, images = list(), extents = list(),
    source = "Synthetic regression fixture", species = "mouse")
  invisible(ggplot_build(xs_qc_scatter_plot(obj)))
  qc_panels <- xs_spatial_plot(ds, feature = "nCount_Xenium", split_by = "condition")
  stopifnot(inherits(qc_panels, "patchwork"), length(qc_panels$patches$plots) == 1L)
  xs_save_plot(qc_panels, file.path(tmp, "both_QC_sections.jpg"), dpi = 72)
  for (lab in c(FALSE, TRUE)) {
    p <- xs_umap_plot(obj, split_by = "condition", labels = lab)
    stopifnot(nrow(ggplot_build(p)$data[[1]]) == 160L)
    xs_save_plot(xs_spatial_plot(ds, labels = lab), file.path(tmp, paste0("spatial", lab, ".jpg")), dpi = 72)
  }
  remap <- xs_assign_groups(ds, data.frame(sample = c("S1", "S2"), condition = c("Mock", "Treated")))
  stopifnot(all(remap$object$condition == remap$raw_object$condition), ncol(remap$object) == 160)
  lr <- xs_lr_scores(obj, pairs = data.frame(ligand = "Tgfb1", receptor = "Tgfbr1"), k = 5)
  stopifnot(all(lr$score == 0), all(c("sample", "condition") %in% names(lr)))
  positive <- lr; positive$score <- seq_len(nrow(positive))/10
  for (style in c("bar", "bubble", "heatmap", "circle", "roles", "pathway"))
    xs_save_plot(xs_lr_plot(positive, style), file.path(tmp, paste0(style, ".jpg")), dpi = 72)
  result <- structure(list(identities = "0", table = data.frame(), errors = c("0" = "No mapping"),
    provenance = list(panel_genes = 20)), class = "xs_enrichment_result")
  stopifnot(xs_enrichment_diagnostics(result)$status == "failed")
  xs_save_plot(xs_enrichment_safe_plot(result), file.path(tmp, "notice.jpg"), dpi = 72)
  reg <- xs_add_export_variants(list(plots = list(), tables = list()), ds,
    list(gene_plot_genes = c("G1", "G2")), list())
  stopifnot(sum(grepl("^UMAP_", names(reg$plots))) == 12L,
    sum(grepl("^Spatial_", names(reg$plots))) == 12L)
  # Test one labeled / split variant and every gene style at a small test resolution.
  keys <- names(reg$plots)[grepl("^Gene_|UMAP_seurat_clusters_split_sample_with_labels", names(reg$plots))]
  reg$plots <- reg$plots[keys]
  archive <- file.path(tmp, "variants.zip")
  xs_build_bulk_zip(reg, "jpg", 5, 4, 72, archive, auto_size = TRUE)
  members <- unzip(archive, list = TRUE)$Name
  stopifnot(sum(grepl("[.]jpg$", members)) == length(keys))
  stopifnot(prod(ceiling(xs_auto_plot_size(xs_lr_plot(positive), dpi = 1200)*1200)) <= 50e6)
  message("PASS: ordering, all-cell plots, grouping, LR sample isolation, six LR views, diagnostics, bulk variants")
})
