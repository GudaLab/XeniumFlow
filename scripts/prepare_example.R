#!/usr/bin/env Rscript
# Reconstruct complete Q20 counts for every deposited segmented cell in both samples.
source("global.R")
data.table::setDTthreads(4)
# Build separately so an interrupted rebuild cannot leave a partial default example.
build_dir <- tempfile("example_full_build_", tmpdir = file.path(XS_APP_DIR, "data"))
dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)
manifest <- data.frame(sample = c("Mock", "SspA_HDM"), condition = c("Control", "Treatment"),
  species = "mouse", accession = c("GSM9305563", "GSM9305564"),
  treatment = c("Epicutaneous PBS", "Epicutaneous SspA + house dust mite"),
  stringsAsFactors = FALSE)
parts <- list(); reports <- list()
for (i in seq_len(nrow(manifest))) {
  prefix <- c("GSM9305563_Mock", "GSM9305564_SH")[i]
  out <- file.path(build_dir, manifest$sample[i])
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  source_path <- function(suffix) file.path("data/public_source", paste(prefix, suffix, sep = "_"))
  message("Preparing ", prefix)
  boundaries <- data.table::fread(source_path("cell_boundaries.csv.gz"))
  # Polygon centroids and areas, because this GEO deposit does not supply cells.csv.
  metrics <- boundaries[, {
    x2 <- c(vertex_x[-1], vertex_x[1]); y2 <- c(vertex_y[-1], vertex_y[1])
    cross <- vertex_x * y2 - x2 * vertex_y
    area2 <- sum(cross)
    list(x_centroid = if (abs(area2) > 1e-8) sum((vertex_x+x2)*cross)/(3*area2) else mean(vertex_x),
      y_centroid = if (abs(area2) > 1e-8) sum((vertex_y+y2)*cross)/(3*area2) else mean(vertex_y),
      cell_area = abs(area2)/2)
  }, by = cell_id]
  if (anyNA(metrics$cell_id) || any(!nzchar(metrics$cell_id)) ||
      any(!is.finite(metrics$x_centroid)) || any(!is.finite(metrics$y_centroid)) ||
      any(!is.finite(metrics$cell_area))) stop("Invalid deposited cell geometry; refusing to silently drop cells.")
  # No ROI selection, downsampling, count cutoff or QC at preparation time.
  selected <- as.data.frame(metrics[order(cell_id)])
  cells <- selected$cell_id
  stopifnot(length(cells) == data.table::uniqueN(boundaries$cell_id))
  selected$centroid_source <- "Derived from deposited cell polygon"
  selected$control_probe_counts <- 0; selected$control_codeword_counts <- 0
  selected$nucleus_transcripts <- 0
  selected$assigned_q20_transcripts <- 0
  aggregate_counts <- list(); previews <- list(); preview_n <- 0L; all_genes <- character()
  total <- assigned_q20 <- 0
  unknown_assigned_ids <- character()
  con <- gzfile(source_path("transcripts.csv.gz"), "rt")
  header <- readLines(con, n = 1)
  repeat {
    lines <- readLines(con, n = 200000L)
    if (!length(lines)) break
    chunk <- data.table::fread(text = paste(c(header, lines), collapse = "\n"),
      select = c("cell_id", "feature_name", "x_location", "y_location", "z_location", "qv", "overlaps_nucleus"))
    total <- total + nrow(chunk)
    unknown_assigned_ids <- union(unknown_assigned_ids,
      setdiff(unique(chunk$cell_id), c(cells, "UNASSIGNED")))
    all_genes <- union(all_genes, unique(chunk$feature_name[!xs_control_feature(chunk$feature_name)]))
    chunk <- chunk[qv >= 20 & cell_id %in% cells]
    if (nrow(chunk)) {
      is_control <- xs_control_feature(chunk$feature_name)
      if (any(is_control)) {
        tab <- table(chunk$cell_id[is_control])
        idx <- match(names(tab), cells)
        selected$control_probe_counts[idx] <- selected$control_probe_counts[idx] + as.numeric(tab)
      }
      chunk <- chunk[!is_control]
      if (nrow(chunk)) {
        tab <- table(chunk$cell_id); idx <- match(names(tab), cells)
        selected$assigned_q20_transcripts[idx] <- selected$assigned_q20_transcripts[idx] + as.numeric(tab)
        tab <- table(chunk$cell_id[chunk$overlaps_nucleus == 1]); idx <- match(names(tab), cells)
        selected$nucleus_transcripts[idx] <- selected$nucleus_transcripts[idx] + as.numeric(tab)
        aggregate_counts[[length(aggregate_counts)+1L]] <- chunk[, .(count = .N), by = .(cell_id, feature_name)]
        assigned_q20 <- assigned_q20 + nrow(chunk)
        # Bounded rendering preview only; complete counts above use every source row.
        if (preview_n < 100000L) {
          take <- head(chunk, 100000L-preview_n)
          previews[[length(previews)+1L]] <- take; preview_n <- preview_n+nrow(take)
        }
      }
    }
    if (total %% 1000000 == 0) message(prefix, ": scanned ", total, " transcripts")
  }
  close(con)
  if (length(unknown_assigned_ids)) stop("Assigned transcript IDs missing from segmentation: ",
    paste(head(unknown_assigned_ids, 10), collapse = ", "))
  sums <- data.table::rbindlist(aggregate_counts)[, .(count = sum(count)), by = .(cell_id, feature_name)]
  genes <- sort(all_genes)
  mat <- Matrix::sparseMatrix(i = match(sums$feature_name, genes), j = match(sums$cell_id, cells),
    x = sums$count, dims = c(length(genes), length(cells)), dimnames = list(genes, cells))
  stopifnot(sum(mat) == assigned_q20, all(Matrix::colSums(mat) == selected$assigned_q20_transcripts))
  selected$nuclear_transcript_fraction <- selected$nucleus_transcripts / pmax(1, selected$assigned_q20_transcripts)
  saveRDS(mat, file.path(out, "counts.rds"))
  write.csv(selected, file.path(out, "cells.csv"), row.names = FALSE)
  data.table::fwrite(boundaries[cell_id %in% cells], file.path(out, "cell_boundaries.csv.gz"))
  data.table::fwrite(data.table::rbindlist(previews), file.path(out, "transcripts.csv.gz"))
  tif <- source_path("morphology_focus.ome.tif")
  if (!file.exists(tif)) R.utils::gunzip(paste0(tif, ".gz"), remove = FALSE)
  image_path <- file.path(out, "morphology_preview.jpg"); info_path <- file.path(out, "image_metadata.json")
  status <- system2(Sys.getenv("XS_DAVIS_PYTHON", Sys.which("python3")),
    shQuote(c("scripts/xenium_image_preview.py", tif, image_path, info_path, "--max-dim", "2000")))
  if (status != 0L) stop("Microscopy pyramid conversion failed.")
  im <- jsonlite::fromJSON(info_path)
  if (is.null(im$pixel_size_um)) stop("OME pixel scale missing; must verify calibration before building example.")
  tr <- diag(c(im$width / (im$original_width*im$pixel_size_um),
    im$height / (im$original_height*im$pixel_size_um), 1))
  write.table(tr, file.path(out, "micron_to_pixel.csv"), sep = ",", row.names = FALSE, col.names = FALSE)
  parts[[i]] <- xs_load_dataset(file.path(out, "counts.rds"), file.path(out, "cells.csv"),
    image_paths = image_path, transform_path = file.path(out, "micron_to_pixel.csv"),
    boundary_path = file.path(out, "cell_boundaries.csv.gz"), molecule_path = file.path(out, "transcripts.csv.gz"),
    dataset_name = manifest$sample[i])
  reports[[i]] <- data.frame(sample = manifest$sample[i], accession = manifest$accession[i],
    source_cells = nrow(metrics), included_cells = length(cells), source_transcript_rows = total,
    assigned_gene_q20_transcripts = assigned_q20, measured_gene_names_observed = length(genes),
    zero_count_cells = sum(Matrix::colSums(mat) == 0), unknown_assigned_cell_ids = length(unknown_assigned_ids),
    cell_selection = "All deposited segmented cells; no prefiltering",
    min_x = min(selected$x_centroid), max_x = max(selected$x_centroid),
    min_y = min(selected$y_centroid), max_y = max(selected$y_centroid),
    pixel_size_um = im$pixel_size_um, preview_transcripts = preview_n)
  rm(aggregate_counts, previews, boundaries, metrics, sums); gc()
}
ds <- xs_combine_datasets(parts, manifest, "GSE310658: mock versus SspA/HDM-treated mouse skin")
ds$example_note <- paste(format(ncol(ds$object), big.mark = ","), "cells: every deposited segmented cell from both samples, including zero-count cells; no ROI downsampling.",
  "Complete Q20 assigned gene counts reconstructed from all transcript rows. One sample per condition;",
  "no population-level treatment inference. Real DAPI morphology previews with OME calibration.",
  "Cell centroids/areas are derived from deposited polygons. Molecule overlays are capped previews.")
ds$provenance <- do.call(rbind, reports)
ds$object@misc$xs_example_provenance <- ds$provenance
stopifnot(all(ds$provenance$source_cells == ds$provenance$included_cells),
  ncol(ds$object) == sum(ds$provenance$source_cells),
  sum(SeuratObject::LayerData(ds$object, assay = "Xenium", layer = "counts")) ==
    sum(ds$provenance$assigned_gene_q20_transcripts))
saveRDS(ds, file.path(build_dir, "xenium_skin_example.rds"), compress = "gzip")
write.csv(ds$provenance, file.path(build_dir, "provenance.csv"), row.names = FALSE)
manifest$directory <- manifest$sample
manifest$image <- "morphology_preview.jpg"; manifest$transform <- "micron_to_pixel.csv"
write.csv(manifest, file.path(build_dir, "sample_manifest.csv"), row.names = FALSE)
# Preserve the previous generated bundle and publish the verified replacement.
backup <- NULL
if (dir.exists(XS_EXAMPLE_DIR)) {
  backup <- tempfile("example_previous_", tmpdir = file.path(XS_APP_DIR, "data"))
  if (!file.rename(XS_EXAMPLE_DIR, backup)) stop("Could not preserve previous example.")
}
if (!file.rename(build_dir, XS_EXAMPLE_DIR)) {
  if (!is.null(backup)) file.rename(backup, XS_EXAMPLE_DIR)
  stop("Could not publish rebuilt example; previous example restored.")
}
if (!is.null(backup)) message("Previous generated example preserved at ", backup)
print(ds$provenance)
message("Prepared ", ncol(ds$object), " real Xenium cells with images, boundaries and molecules.")
