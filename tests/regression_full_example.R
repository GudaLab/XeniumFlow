#!/usr/bin/env Rscript
source("global.R")
ds <- xs_load_condition_example()
md <- ds$object[[]]
counts <- SeuratObject::LayerData(ds$object, assay="Xenium", layer="counts")
expected <- c(Mock=15932L, SspA_HDM=46142L)
stopifnot(ncol(counts)==sum(expected), ncol(ds$raw_object)==sum(expected),
  identical(as.integer(table(factor(md$sample, levels=names(expected)))), unname(expected)),
  all(ds$provenance$included_cells==ds$provenance$source_cells),
  all(ds$provenance$unknown_assigned_cell_ids==0))
for (i in seq_along(expected)) {
  sample <- names(expected)[i]
  prefix <- c("GSM9305563_Mock","GSM9305564_SH")[i]
  source <- data.table::fread(file.path("data/public_source",paste0(prefix,"_cell_boundaries.csv.gz")))
  source_ids <- sort(unique(source$cell_id))
  ii <- which(md$sample==sample)
  stopifnot(length(source_ids)==expected[[i]],
    setequal(source_ids,md$source_cell_id[ii]),
    setequal(paste0(sample,"_",source_ids),colnames(counts)[ii]))
  b <- ds$boundaries[ds$boundaries$sample==sample,]
  stopifnot(nrow(b)==nrow(source),setequal(b$cell,colnames(counts)[ii]))
  cells <- read.csv(file.path(XS_EXAMPLE_DIR,sample,"cells.csv"))
  observed <- Matrix::colSums(counts[,ii,drop=FALSE])
  target <- cells$assigned_q20_transcripts[match(md$source_cell_id[ii],cells$cell_id)]
  report <- ds$provenance[ds$provenance$sample==sample,]
  stopifnot(identical(as.numeric(observed),as.numeric(target)),
    sum(observed)==report$assigned_gene_q20_transcripts,
    sum(observed==0)==report$zero_count_cells)
  im <- jsonlite::fromJSON(file.path(XS_EXAMPLE_DIR,sample,"image_metadata.json"))
  stopifnot(im$crop_x==0,im$crop_y==0,
    abs(im$original_width-im$source_width)<1e-6,
    abs(im$original_height-im$source_height)<1e-6)
  image_id <- which(vapply(ds$images,function(x)identical(x$sample,sample),logical(1)))
  ex <- ds$extents[[image_id]]
  stopifnot(abs(ex$xmin)<1e-6,abs(ex$ymin)<1e-6,
    abs(ex$xmax-im$source_width*im$pixel_size_um)<1e-6,
    abs(ex$ymax-im$source_height*im$pixel_size_um)<1e-6)
}
stopifnot(ncol(xs_load_example()$object)==expected[["Mock"]])
# The alternative manifest import also exposes every cell, not a cached ROI.
imported <- xs_load_manifest(file.path(XS_EXAMPLE_DIR,"sample_manifest.csv"))
other <- SeuratObject::LayerData(imported$object,assay="Xenium",layer="counts")
stopifnot(identical(colnames(counts),colnames(other)),
  identical(rownames(counts),rownames(other)),isTRUE(all.equal(counts,other)))
message("All 62,074 source cell IDs, all segmentation vertices, complete cell counts, zero-count retention, full-section images and manifest import passed.")
single <- xs_subset_dataset(ds,sample="SspA_HDM")
outline <- function(p) {
  layers <- Filter(function(layer) inherits(layer$geom,"GeomPolygon"),p$layers)
  stopifnot(length(layers)==1L,
    setequal(unique(layers[[1]]$data$cell),colnames(single$object)))
  layers[[1]]$aes_params$linewidth
}
full <- xs_spatial_plot(single,group_by="sample",show_boundaries=TRUE)
zoom <- xs_spatial_plot(single,group_by="sample",show_boundaries=TRUE,crop=c(6500,7000,10500,11000))
fixed <- xs_spatial_plot(single,group_by="sample",show_boundaries=TRUE,border_size=.03)
stopifnot(outline(full)>0,outline(full)<.02,outline(zoom)==.12,outline(fixed)==.03,
  ncol(single$object)==46142L,ncol(ds$object)==62074L)
message("Full-section/zoom outline widths and explicit override passed without dropping cells.")
