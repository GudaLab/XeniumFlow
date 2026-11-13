#!/usr/bin/env Rscript

source("global.R")

local({
expect_error_like <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  stopifnot(!is.na(msg), grepl(pattern, msg, ignore.case = TRUE))
}

tmp <- tempfile("xsdavis_edges_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
count_path <- file.path(tmp, "counts.csv")
meta_path <- file.path(tmp, "metadata.csv")
counts <- data.frame(cell = c("c1", "c2", "c3"),
                     G1 = c(1, 2, 3), G2 = c(2, 3, 4), G3 = c(3, 4, 5))
metadata <- data.frame(cell = counts$cell, center_x = 1:3, center_y = 3:1)
utils::write.csv(counts, count_path, row.names = FALSE)
utils::write.csv(metadata, meta_path, row.names = FALSE)
stopifnot(ncol(xs_load_dataset(count_path, meta_path)$object) == 3L)

bad <- counts
bad$cell[2] <- bad$cell[1]
utils::write.csv(bad, count_path, row.names = FALSE)
expect_error_like(xs_load_dataset(count_path, meta_path), "unique")
bad <- counts
bad$G2[2] <- -1
utils::write.csv(bad, count_path, row.names = FALSE)
expect_error_like(xs_load_dataset(count_path, meta_path), "non-negative")
utils::write.csv(counts, count_path, row.names = FALSE)

bad_meta <- metadata
bad_meta$center_x[2] <- NA_real_
utils::write.csv(bad_meta, meta_path, row.names = FALSE)
expect_error_like(xs_load_dataset(count_path, meta_path), "finite numeric")
utils::write.csv(metadata, meta_path, row.names = FALSE)

bad_boundary <- file.path(tmp, "bad_boundaries.csv")
writeLines(c("cell,not_x,y", "c1,1,2"), bad_boundary)
expect_error_like(xs_load_dataset(count_path, meta_path,
                                  boundary_path = bad_boundary), "Could not find")

bad_transform <- file.path(tmp, "bad_transform.csv")
utils::write.table(matrix(c(1, 0, 0, 0, "bad", 0, 0, 0, 1), 3, byrow = TRUE),
                   bad_transform, sep = ",", row.names = FALSE,
                   col.names = FALSE, quote = FALSE)
expect_error_like(xs_read_transform(bad_transform), "finite, invertible")

source_parquet <- file.path(XS_APP_DIR, "data", "public_source",
                            "zenodo_cell_boundaries.parquet")
if (file.exists(source_parquet)) {
  parquet_bytes <- readBin(source_parquet, what = "raw",
                           n = file.info(source_parquet)$size)
  packed <- file.path(tmp, "boundaries.parquet.gz")
  gz <- gzfile(packed, open = "wb")
  writeBin(parquet_bytes, gz)
  close(gz)
  boundaries <- xs_read_boundaries(
    stats::setNames(packed, "uploaded_boundaries.parquet.gz"), z = 2)
  stopifnot(inherits(boundaries, "sf"), nrow(boundaries) > 0L)
}

manifest <- data.frame(sample = c("duplicate", "duplicate"),
                       condition = c("Control", "Treatment"))
expect_error_like(xs_load_multiple_datasets(c(count_path, count_path),
                                            c(meta_path, meta_path), manifest), "unique")

cells <- paste0("c", seq_len(12))
samples <- rep(c("Control_slide", "Treatment_slide"), each = 6)
xy <- cbind(center_x = rep(seq_len(6), 2), center_y = rep(0, 12))
neighbors <- xs_knn_index(xy, k = 3, sample = samples)
stopifnot(all(samples[neighbors] == matrix(samples, nrow = 12, ncol = 3)))

mat <- rbind(G1 = c(rep(1, 6), rep(8, 6)),
             G2 = rep(1:6, 2), G3 = rep(6:1, 2))
colnames(mat) <- cells
md <- data.frame(sample = samples, center_x = xy[, 1], center_y = xy[, 2],
                 row.names = cells)
obj <- Seurat::CreateSeuratObject(Matrix::Matrix(mat, sparse = TRUE),
                                  assay = "Xenium", meta.data = md)
mi <- xs_moran(obj, k = 3, permutations = 9, max_genes = 3)
stopifnot(is.na(mi$moran_i[match("G1", mi$gene)]))

niches <- xs_build_niches(obj, group_by = "sample", k = 3, niches = 5)
stopifnot(nrow(niches$centers) == 2L,
          all(niches$composition[seq_len(6), "Treatment_slide"] == 0),
          all(niches$composition[7:12, "Control_slide"] == 0))

pairs <- data.frame(ligand = "G2", receptor = "G3", pathway = "test")
lr <- xs_lr_scores(obj, group_by = "sample", pairs = pairs, k = 3)
stopifnot(all(lr$spatial_adjacency[lr$source != lr$target] == 0))

ds <- list(object = obj, images = list(), extents = list(),
           boundaries = NULL, molecules = NULL)
plot <- xs_spatial_plot(ds, group_by = "sample", show_image = FALSE,
                        crop = c(1, 3, -1, 1))
stopifnot(identical(plot$coordinates$limits$x, c(1, 3)),
          identical(plot$coordinates$limits$y, c(-1, 1)))

message("XeniumFlow edge-case regression test passed")
})
