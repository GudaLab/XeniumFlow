#!/usr/bin/env Rscript
# Synthetic fixtures exercise small panels and sparse CSV import; no downloads.
source("global.R")

local({
  tmp <- tempfile("xsdavis_preprocess_import_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  expect_error_like <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
    if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
      stop("Expected error matching '", pattern, "', got: ", msg)
  }
  make_object <- function(m) Seurat::CreateSeuratObject(
    Matrix::Matrix(m, sparse = TRUE), assay = "Xenium")

  message("[1/5] Three-gene panels use a recorded variance fallback and exact PCA")
  set.seed(15)
  counts <- matrix(rpois(3 * 24, 4), 3,
    dimnames = list(paste0("G", 1:3), paste0("c", 1:24)))
  raw <- make_object(counts)
  phases <- character()
  obj <- xs_preprocess(raw, nfeatures = 3, npcs = 30,
    progress = function(label) phases <<- c(phases, label))
  pca <- Seurat::Embeddings(obj, "pca")
  stopifnot(identical(dim(pca), c(24L, 2L)), all(is.finite(pca)),
    length(Seurat::Stdev(obj, "pca")) == 2L,
    length(obj@misc$xs_pca_features) == 3L,
    identical(obj@misc$xs_feature_selection,
      "Normalized-expression variance fallback"),
    any(grepl("variance", phases)), any(grepl("PCA", phases)),
    !"pca" %in% names(raw@reductions))
  variable_scaled <- xs_preprocess(raw, nfeatures = 3, npcs = 30,
    scale_all = FALSE)
  stopifnot(isTRUE(all.equal(abs(Seurat::Embeddings(variable_scaled, "pca")),
    abs(pca))))

  message("[2/5] Invalid preprocessing inputs and unusable panels fail clearly")
  for (value in list(1, 2.5, NA_real_, Inf, "3", matrix(3), c(2, 3)))
    expect_error_like(xs_preprocess(raw, npcs = value), "component count")
  expect_error_like(xs_preprocess(raw, nfeatures = 2), "feature count")
  expect_error_like(xs_preprocess(raw, method = "unknown"),
    "LogNormalize or SCTransform")
  expect_error_like(xs_preprocess(raw, scale_all = NA), "TRUE or FALSE")
  expect_error_like(xs_preprocess(make_object(counts[1:2, , drop = FALSE])),
    "three measured genes")
  expect_error_like(xs_preprocess(make_object(counts[, 1:2, drop = FALSE])),
    "three cells")
  zero <- counts
  zero[, 1] <- 0
  expect_error_like(xs_preprocess(make_object(zero)), "zero-count cells")
  constant <- counts
  constant[] <- 1
  expect_error_like(xs_preprocess(make_object(constant)),
    "variable normalized|nonconstant scaled")
  expect_error_like(xs_preprocess(raw, method = "SCTransform"),
    "Use LogNormalize")

  message("[3/5] Tiny UMAP clamps dimensions/neighbors without fabricated PCA axes")
  tiny <- subset(obj, cells = colnames(obj)[1:4])
  clustered <- xs_cluster(tiny, dims = 20, k = 20)
  stopifnot(identical(dim(Seurat::Embeddings(clustered, "umap")), c(4L, 2L)),
    all(is.finite(Seurat::Embeddings(clustered, "umap"))),
    identical(clustered@misc$xs_clustering$dims, 1:2),
    clustered@misc$xs_clustering$k == 3L)
  expect_error_like(xs_cluster(tiny, dims = 1), "dimension count")
  expect_error_like(xs_cluster(tiny, k = 1), "Neighbor count")
  expect_error_like(xs_cluster(tiny, resolution = NA_real_), "resolution")
  expect_error_like(xs_cluster(tiny, min_dist = 1.1), "minimum distance")
  expect_error_like(xs_cluster(subset(obj, cells = colnames(obj)[1:3])),
    "four cells")
  one_pc <- tiny
  one_pc[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = Seurat::Embeddings(tiny, "pca")[, 1, drop = FALSE],
    stdev = Seurat::Stdev(tiny, "pca")[1], key = "PC_", assay = "Xenium")
  expect_error_like(xs_cluster(one_pc), "two finite PCA dimensions")

  message("[4/5] Imports preserve exact IDs, row order, sparse zeros and integer64 counts")
  ids <- c("0001", "0002", "9007199254740993", "9007199254740994", "9999")
  cc <- data.frame(cell = ids, G1 = c(0, 1, 4500000000, 3, 2),
    G2 = c(1, 0, 2, 2, 4), G0 = rep(0, 5))
  mm <- data.frame(cell = c(ids[4], ids[2], ids[1], ids[3], "7777"),
    center_x = c(44, 22, 11, 33, 77), center_y = c(4, 2, 1, 3, 7))
  cp <- file.path(tmp, "counts.csv")
  mp <- file.path(tmp, "metadata.csv")
  utils::write.csv(cc, cp, row.names = FALSE, quote = FALSE)
  utils::write.csv(mm, mp, row.names = FALSE, quote = FALSE)
  imported <- xs_read_table(cp, first_column_character = TRUE)
  stopifnot(identical(imported$cell, ids), imported$G1[3] == 4500000000)
  warnings <- character()
  ds <- withCallingHandlers(xs_load_dataset(cp, mp), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  actual <- SeuratObject::LayerData(ds$object, assay = "Xenium", layer = "counts")
  expected <- t(as.matrix(cc[1:4, -1, drop = FALSE]))
  colnames(expected) <- ids[1:4]
  stopifnot(inherits(actual, "dgCMatrix"),
    identical(colnames(actual), ids[1:4]),
    isTRUE(all.equal(as.matrix(actual), expected)),
    identical(unname(ds$object$center_x), c(11, 22, 33, 44)),
    any(grepl("excluded 1 count rows and 1 metadata rows", warnings)))
  reordered <- xs_count_table_to_sparse(cc, rows = c(3L, 1L))
  selected <- t(as.matrix(cc[c(3, 1), -1, drop = FALSE]))
  colnames(selected) <- ids[c(3, 1)]
  stopifnot(isTRUE(all.equal(as.matrix(reordered), selected)),
    all(as.matrix(reordered)["G0", ] == 0))
  bad <- cc
  bad$G1[5] <- -1
  utils::write.csv(bad, cp, row.names = FALSE, quote = FALSE)
  expect_error_like(suppressWarnings(xs_load_dataset(cp, mp)),
    "non-negative integers")
  if (requireNamespace("bit64", quietly = TRUE)) {
    exact <- data.frame(cell = c("a", "b"),
      G1 = bit64::as.integer64(c("9007199254740991", "1")), G2 = c(0, 1))
    stopifnot(xs_count_table_to_sparse(exact)["G1", "a"] == 2^53 - 1)
    exact$G1[1] <- bit64::as.integer64("9007199254740993")
    expect_error_like(xs_count_table_to_sparse(exact), "safe exact-integer range")
  }

  message("[5/5] Sparse conversion avoids the largest dense allocations")
  set.seed(16)
  nc <- 5000L
  ng <- 300L
  wide <- as.data.frame(setNames(lapply(seq_len(ng), function(g) {
    values <- numeric(nc)
    selected <- sample.int(nc, 100L)
    values[selected] <- sample.int(9L, length(selected), replace = TRUE)
    values
  }), paste0("G", seq_len(ng))))
  wide <- data.frame(cell = paste0("c", seq_len(nc)), wide,
    check.names = FALSE)
  dense_convert <- function(x) {
    m <- Matrix::Matrix(t(as.matrix(x[, -1, drop = FALSE])), sparse = TRUE)
    colnames(m) <- x[[1L]]
    m
  }
  sparse <- xs_count_table_to_sparse(wide)
  dense <- dense_convert(wide)
  stopifnot(isTRUE(all.equal(sparse, dense)))
  if (isTRUE(capabilities("profmem"))) {
    largest_allocation <- function(fun, name) {
      profile <- file.path(tmp, paste0(name, ".mem"))
      gc()
      utils::Rprofmem(profile)
      on.exit(utils::Rprofmem(NULL), add = TRUE)
      result <- fun(wide)
      utils::Rprofmem(NULL)
      lines <- readLines(profile, warn = FALSE)
      bytes <- suppressWarnings(as.numeric(sub(" .*", "", lines)))
      max(bytes, na.rm = TRUE)
    }
    sparse_max <- largest_allocation(xs_count_table_to_sparse, "sparse")
    dense_max <- largest_allocation(dense_convert, "dense")
    stopifnot(is.finite(sparse_max), is.finite(dense_max), sparse_max < dense_max)
    message("Largest profiled R allocation: sparse ", sparse_max,
      " bytes; dense baseline ", dense_max, " bytes (not peak process memory).")
  } else message("Allocation profiling skipped: this R build lacks profmem.")

  message("XeniumFlow preprocessing/import regression test passed")
})
