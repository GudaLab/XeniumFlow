#!/usr/bin/env Rscript
source("global.R")
dir.create("tests/artifacts/user_rds_review", recursive = TRUE, showWarnings = FALSE)
out <- "tests/artifacts/user_rds_review"
path <- "XS-DAVis_object_20261015.rds"
if (!file.exists(path)) stop("The supplied RDS fixture is required for this full-cell integration test.")
hash <- tools::md5sum(path)
ds <- xs_resume_rds(path)
stopifnot(ncol(ds$object) == 61207L, ncol(ds$raw_object) == 61207L, length(ds$images) >= 2L)
save_plot <- function(p, name) xs_save_plot(p, file.path(out, paste0(name, ".jpg")),
  width = 10, height = 7, dpi = 100)
save_plot(xs_qc_scatter_plot(ds$object), "QC_relationships")
save_plot(xs_pca_plot(ds$object), "PCA")
p <- xs_spatial_plot(ds, labels = TRUE)
stopifnot(inherits(p, "patchwork"), length(p$patches$plots) == 1L)
save_plot(p, "Both_samples_labeled")
save_plot(xs_spatial_plot(ds, labels = FALSE), "Both_samples_unlabeled")
n <- xs_build_niches(ds$object, "seurat_clusters", 20, 5)
stopifnot(nrow(n$composition) == 61207L)
save_plot(xs_niche_heatmap(n), "Niche_composition")
lr <- xs_lr_scores(ds$object, "seurat_clusters", xs_default_lr_pairs("mouse"), 12)
stopifnot(any(lr$score > 0), length(unique(lr$sample)) == 2L)
write.csv(lr, file.path(out, "LR_results.csv"), row.names = FALSE)
for (style in c("bar", "bubble", "heatmap", "circle", "roles", "pathway"))
  save_plot(xs_lr_plot(lr, style), paste0("LR_", style))
markers <- xs_celltype_markers(ds$object)
stopifnot(nrow(markers) > 0L, "cell_type" %in% names(markers))
write.csv(markers, file.path(out, "Annotated_markers.csv"), row.names = FALSE)
save_plot(xs_celltype_heatmap(ds$object, markers), "Annotated_marker_heatmap")
results <- list()
for (analysis in c("go_ora", "gsea", "kegg_ora")) {
  id <- if (analysis == "kegg_ora") "1" else "0"
  result <- xs_enrichment_run(ds$object, id, analysis = analysis, species = "mouse")
  stopifnot(!length(result$errors), nrow(result$table) > 0)
  stopifnot(all(result$table$p.adjust <= .05), all(result$table$pvalue <= .05))
  results[[analysis]] <- result
  write.csv(result$table, file.path(out, paste0(analysis, ".csv")), row.names = FALSE)
  for (style in c("dot", "bar", "lollipop", "emap", "cnet", "box",
      if (analysis == "gsea") c("ridge", "running"))) {
    p <- xs_enrichment_safe_plot(result, style, identity = id, obj = ds$object)
    save_plot(p, paste(analysis, style, sep = "_"))
  }
}
saveRDS(results, file.path(out, "enrichment_results.rds"))
cfg <- xs_example_download_config()
target <- tempfile("xs_archive_validation_"); dir.create(target)
xs_install_example_archive("dist/XS-DAVis_example_GSE310658.zip", file.path(target, "example"),
  cfg$sha256)
restored <- readRDS(file.path(target, "example", "xenium_skin_example.rds"))
stopifnot(ncol(restored$object) == 62074L, length(restored$images) >= 2L)
unlink(target, recursive = TRUE)
stopifnot(identical(tools::md5sum(path), hash))
write.csv(data.frame(check = c("RDS retained cells", "Original example cells", "Niche cells", "LR measured pairs", "Annotation marker rows"),
  value = c(ncol(ds$object), ncol(restored$object), nrow(n$composition),
    nrow(unique(lr[c("ligand", "receptor")])), nrow(markers))),
  file.path(out, "validation_counts.csv"), row.names = FALSE)
message("PASS: full saved RDS, two images, niches, LR, annotation markers, enrichment views, example ZIP")
