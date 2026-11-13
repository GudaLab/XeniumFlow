# Xenium adapters: sparse raw counts and explicit image registration.
xs_control_feature <- function(x) grepl("^(NegControl|NegativeControl|Unassigned|DeprecatedCodeword|Intergenic|BLANK_|Blank-)", x, ignore.case = TRUE)

xs_read_xenium_table <- function(path, nrows = Inf) {
  label <- names(path)[1] %||% basename(path)
  if (grepl("[.]parquet$", label, ignore.case = TRUE)) {
    if (!requireNamespace("arrow", quietly = TRUE)) stop("Parquet import requires arrow.")
    tab <- arrow::read_parquet(unname(path), as_data_frame = !is.finite(nrows))
    if (is.finite(nrows)) tab <- as.data.frame(head(tab, as.integer(nrows)))
    return(as.data.frame(tab))
  }
  xs_read_table(path, nrows = nrows, first_column_character = TRUE)
}

xs_read_boundaries <- function(path, z = NULL, max_cells = Inf) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  x <- xs_read_xenium_table(path)
  id <- xs_pick_col(names(x), c("cell_id", "cell"))
  xc <- xs_pick_col(names(x), c("vertex_x", "x"))
  yc <- xs_pick_col(names(x), c("vertex_y", "y"))
  out <- data.frame(cell = as.character(x[[id]]), x = as.numeric(x[[xc]]), y = as.numeric(x[[yc]]))
  if (anyNA(out) || any(!is.finite(out$x)) || any(!is.finite(out$y)))
    stop("Boundary vertices need cell IDs and finite micron coordinates.")
  if (is.finite(max_cells)) out <- out[out$cell %in% head(unique(out$cell), max_cells), ]
  out
}

xs_read_molecules <- function(path, max_rows = 250000L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  x <- xs_read_xenium_table(path, nrows = max_rows)
  gene <- xs_pick_col(names(x), c("feature_name", "gene"))
  xc <- xs_pick_col(names(x), c("x_location", "x"))
  yc <- xs_pick_col(names(x), c("y_location", "y"))
  zc <- xs_pick_col(names(x), c("z_location", "z"), FALSE)
  cc <- xs_pick_col(names(x), c("cell_id", "cell"), FALSE)
  out <- data.frame(gene = as.character(x[[gene]]), x = as.numeric(x[[xc]]),
    y = as.numeric(x[[yc]]), z = if (is.null(zc)) NA_real_ else as.numeric(x[[zc]]),
    cell = if (is.null(cc)) NA_character_ else as.character(x[[cc]]),
    qv = if ("qv" %in% names(x)) as.numeric(x$qv) else NA_real_)
  out <- out[is.finite(out$x) & is.finite(out$y) &
    (is.na(out$qv) | out$qv >= 20) & !xs_control_feature(out$gene), , drop = FALSE]
  attr(out, "preview_note") <- paste("Q20 preview from first", max_rows, "source rows; not used for quantification.")
  out
}

xs_read_image_preview_standard <- xs_read_image_preview
xs_read_image_preview <- function(path, max_dim = 1600L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (grepl("[.](ome[.])?tiff?$", path, ignore.case = TRUE)) {
    png <- tempfile(fileext = ".png"); info <- tempfile(fileext = ".json")
    on.exit(unlink(c(png, info)), add = TRUE)
    python <- Sys.getenv("XS_DAVIS_PYTHON", Sys.which("python3"))
    script <- file.path(XS_APP_DIR, "scripts", "xenium_image_preview.py")
    if (nzchar(python) && file.exists(script)) {
      result <- suppressWarnings(system2(python, shQuote(c(script, unname(path), png, info,
        "--max-dim", as.character(max_dim))), stdout = TRUE, stderr = TRUE))
      if (is.null(attr(result, "status")) && file.exists(png) && file.exists(info)) {
        out <- xs_read_image_preview_standard(png, max_dim)
        values <- jsonlite::fromJSON(info)
        out$original_width <- values$original_width; out$original_height <- values$original_height
        out$pixel_size_um <- values$pixel_size_um; out$name <- basename(path)
        out$preview_method <- "JPEG-2000 pyramid; intensity percentiles 1–99.5"
        return(out)
      }
    }
    if (file.info(path)$size > 500 * 1024^2)
      stop("Cannot decode a reduced TIFF pyramid. Provide a PNG/JPG preview with its micron-to-preview-pixel transform.")
  }
  xs_read_image_preview_standard(path, max_dim)
}

xs_read_counts <- function(path) {
  if (dir.exists(path)) {
    files <- list.files(path, full.names = TRUE)
    select <- function(pattern) {
      hit <- files[grepl(pattern, basename(files))]
      if (length(hit) != 1L) stop("Matrix directory needs matrix.mtx[.gz], features.tsv[.gz], barcodes.tsv[.gz].")
      hit
    }
    m <- select("^matrix[.]mtx([.]gz)?$")
    con <- if (grepl("[.]gz$", m)) gzfile(m) else file(m)
    on.exit(try(close(con), silent = TRUE), add = TRUE)
    mat <- as(Matrix::readMM(con), "CsparseMatrix")
    features <- data.table::fread(select("^features[.]tsv([.]gz)?$"), header = FALSE, data.table = FALSE)
    barcodes <- data.table::fread(select("^barcodes[.]tsv([.]gz)?$"), header = FALSE, colClasses = "character")[[1]]
    if (nrow(mat) != nrow(features) || ncol(mat) != length(barcodes)) stop("Matrix dimensions do not match labels.")
    genes <- as.character(features[[min(2L, ncol(features))]])
    keep <- if (ncol(features) >= 3L) features[[3]] == "Gene Expression" else !xs_control_feature(genes)
    mat <- mat[keep, , drop = FALSE]; rownames(mat) <- genes[keep]; colnames(mat) <- barcodes
  } else if (grepl("[.]h5$", names(path)[1] %||% path, ignore.case = TRUE)) {
    x <- Seurat::Read10X_h5(unname(path), use.names = TRUE, unique.features = FALSE)
    mat <- if (is.list(x)) x[["Gene Expression"]] else x
    if (is.null(mat)) stop("HDF5 file has no Gene Expression matrix.")
  } else if (grepl("[.]rds$", path)) {
    mat <- readRDS(path)
    if (!inherits(mat, "sparseMatrix")) stop("Expected sparse raw counts.")
  } else {
    mat <- xs_count_table_to_sparse(xs_read_table(path, first_column_character = TRUE))
  }
  mat <- as(mat, "dgCMatrix")
  if (is.null(rownames(mat)) || is.null(colnames(mat)) || anyDuplicated(colnames(mat)) ||
      anyNA(colnames(mat)) || any(!nzchar(colnames(mat)))) stop("Counts need unique non-empty cell IDs.")
  if (anyNA(rownames(mat)) || any(!nzchar(rownames(mat)))) stop("Gene names cannot be missing.")
  if (any(!is.finite(mat@x)) || any(mat@x < 0) || any(mat@x != floor(mat@x)))
    stop("Counts must be finite non-negative integers; normalized input is not accepted.")
  mat <- mat[!xs_control_feature(rownames(mat)), , drop = FALSE]
  if (anyDuplicated(rownames(mat))) {
    genes <- unique(rownames(mat))
    membership <- Matrix::sparseMatrix(i = match(rownames(mat), genes), j = seq_len(nrow(mat)),
      x = 1, dims = c(length(genes), nrow(mat)))
    mat <- membership %*% mat; rownames(mat) <- genes
    warning("Repeated gene symbols were summed.", call. = FALSE)
  }
  if (nrow(mat) < 3L || ncol(mat) < 1L) stop("At least three measured genes and one cell are required.")
  mat
}

xs_load_dataset <- function(count_path, metadata_path, image_paths = NULL,
  transform_path = NULL, molecule_path = NULL, boundary_path = NULL, z = NULL,
  max_molecules = 250000L, dataset_name = "Xenium dataset", pixel_size = NULL) {
  mat <- xs_read_counts(count_path); meta <- xs_read_xenium_table(metadata_path)
  id <- xs_pick_col(names(meta), c("cell_id", "cell", "Cell_ID", names(meta)[1]))
  ids <- as.character(meta[[id]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Metadata IDs must be unique and non-empty.")
  rownames(meta) <- ids; common <- intersect(colnames(mat), ids)
  if (!length(common)) stop("No matching cell IDs between counts and metadata.")
  if (length(common) != ncol(mat) || length(common) != nrow(meta))
    warning(sprintf("Matched %d cells; excluded %d count rows and %d metadata rows without matching IDs.",
      length(common), ncol(mat)-length(common), nrow(meta)-length(common)), call. = FALSE)
  mat <- mat[, common, drop = FALSE]; meta <- meta[common, , drop = FALSE]
  meta$center_x <- as.numeric(meta[[xs_pick_col(names(meta), c("x_centroid", "center_x", "x"))]])
  meta$center_y <- as.numeric(meta[[xs_pick_col(names(meta), c("y_centroid", "center_y", "y"))]])
  if (any(!is.finite(meta$center_x)) || any(!is.finite(meta$center_y))) stop("Coordinates must be finite microns.")
  meta <- xs_panel_qc_metadata(mat, meta)
  if ("control_probe_counts" %in% names(meta)) {
    controls <- as.numeric(meta$control_probe_counts) + if ("control_codeword_counts" %in% names(meta)) as.numeric(meta$control_codeword_counts) else 0
    meta$negative_control_pct <- 100 * controls / pmax(1, controls + meta$transcript_count)
  }
  if (all(c("nucleus_area", "cell_area") %in% names(meta)))
    meta$nucleus_area_fraction <- as.numeric(meta$nucleus_area) / pmax(as.numeric(meta$cell_area), .Machine$double.eps)
  obj <- Seurat::CreateSeuratObject(mat, assay = "Xenium", meta.data = meta, project = xs_safe_name(dataset_name))
  obj$cell_id <- colnames(obj)
  obj@misc$xs_dataset_name <- dataset_name; obj@misc$xs_source_cells <- ncol(obj)
  transform <- xs_read_transform(transform_path); images <- extents <- list()
  for (i in seq_along(image_paths)) {
    p <- unname(image_paths[i]); label <- names(image_paths)[i] %||% basename(p)
    im <- xs_read_image_preview(p)
    if (is.null(im)) stop("Image not found: ", label)
    scale <- pixel_size %||% im$pixel_size_um; tr <- transform
    if (is.null(tr) && !is.null(scale)) {
      if (length(scale) != 1L || !is.finite(scale) || scale <= 0) stop("Pixel size must be positive microns/pixel.")
      tr <- diag(c(1/scale, 1/scale, 1))
    }
    if (is.null(tr)) stop("Provide image pixel size or micron-to-image-pixel transform; registration is never guessed.")
    key <- make.unique(c(names(images), label))[length(images)+1L]
    images[[key]] <- im; extents[[key]] <- xs_image_extent(im, tr)
  }
  list(object = obj, raw_object = obj, images = images, extents = extents, context_images = list(),
    transform = transform, boundaries = xs_read_boundaries(boundary_path),
    molecules = xs_read_molecules(molecule_path, max_molecules),
    source = dataset_name, loaded_at = Sys.time())
}

xs_combine_datasets <- function(parts, manifest, dataset_name = "Multiple Xenium samples") {
  manifest <- xs_validate_sample_info(manifest, length(parts))
  genes <- Reduce(intersect, lapply(parts, function(ds) rownames(ds$object[["Xenium"]])))
  if (length(genes) < 3L) stop("Samples share fewer than three measured genes.")
  if (any(vapply(parts, function(ds) nrow(ds$object[["Xenium"]]), numeric(1)) != length(genes)))
    warning("Different panels: retaining shared genes and recalculating QC. See import provenance.", call. = FALSE)
  matrices <- metadata <- images <- extents <- boundaries <- molecules <- list()
  for (i in seq_along(parts)) {
    ds <- parts[[i]]; sample <- manifest$sample[i]; prefix <- paste0(xs_safe_name(sample), "_")
    m <- SeuratObject::LayerData(ds$object, assay = "Xenium", layer = "counts")[genes, , drop = FALSE]
    md <- ds$object[[]]; md$source_cell_id <- colnames(m)
    colnames(m) <- paste0(prefix, colnames(m)); rownames(md) <- colnames(m); md$cell_id <- colnames(m)
    for (field in intersect(c("sample", "condition", "accession", "batch", "donor", "species"), names(manifest)))
      md[[field]] <- manifest[[field]][i]
    md$nCount_Xenium <- NULL; md$nFeature_Xenium <- NULL
    matrices[[i]] <- m; metadata[[i]] <- md
    for (key in names(ds$images)) {
      nm <- paste(sample, key, sep = " / "); im <- ds$images[[key]]; im$sample <- sample
      images[[nm]] <- im; extents[[nm]] <- ds$extents[[key]]
    }
    if (!is.null(ds$boundaries)) {
      b <- ds$boundaries; b$cell <- paste0(prefix, b$cell); b$sample <- sample; boundaries[[i]] <- b
    }
    if (!is.null(ds$molecules)) {
      m <- ds$molecules; m$cell <- paste0(prefix, m$cell); m$sample <- sample; molecules[[i]] <- m
    }
  }
  counts <- do.call(cbind, matrices)
  md <- as.data.frame(data.table::rbindlist(metadata, fill = TRUE))
  rownames(md) <- colnames(counts); md <- xs_panel_qc_metadata(counts, md)
  obj <- Seurat::CreateSeuratObject(counts, assay = "Xenium", meta.data = md, project = xs_safe_name(dataset_name))
  obj@misc$xs_sample_manifest <- manifest; obj@misc$xs_species <- manifest$species[1]
  obj@misc$xs_source_cells <- ncol(obj); obj@misc$xs_dataset_name <- dataset_name
  obj@misc$xs_import <- list(shared_panel = genes, samples = manifest, source_panels = lapply(parts, function(d) rownames(d$object)))
  list(object = obj, raw_object = obj, images = images, extents = extents, context_images = list(),
    transform = NULL, boundaries = if (length(boundaries)) do.call(rbind, boundaries) else NULL,
    molecules = if (length(molecules)) do.call(rbind, molecules) else NULL,
    sample_manifest = manifest, species = manifest$species[1], source = dataset_name, loaded_at = Sys.time())
}

xs_load_multiple_datasets <- function(count_paths, metadata_paths, sample_info = NULL,
                                      dataset_name = "Uploaded multi-sample Xenium") {
  if (length(count_paths) != length(metadata_paths)) stop("Counts and cells files need matching lengths.")
  manifest <- xs_validate_sample_info(sample_info, length(count_paths))
  parts <- lapply(seq_along(count_paths), function(i)
    xs_load_dataset(count_paths[i], metadata_paths[i], dataset_name = manifest$sample[i]))
  xs_combine_datasets(parts, manifest, dataset_name)
}

xs_load_manifest <- function(path, max_molecules = 250000L) {
  manifest <- xs_validate_sample_info(xs_read_table(path, first_column_character = TRUE))
  if (!"directory" %in% names(manifest)) stop("Native manifest needs a directory column.")
  parts <- lapply(seq_len(nrow(manifest)), function(i) {
    root <- path.expand(manifest$directory[i])
    if (!grepl("^(/|[A-Za-z]:)", root)) root <- file.path(dirname(path), root)
    if (!dir.exists(root)) stop("Sample directory not found: ", root)
    find <- function(names) {
      paths <- file.path(root, names); hit <- paths[file.exists(paths)]
      if (length(hit)) hit[1] else NULL
    }
    counts <- find(c("cell_feature_matrix.h5", "cell_feature_matrix", "counts.rds", "cell_by_gene.csv.gz", "cell_by_gene.csv"))
    cells <- find(c("cells.parquet", "cells.csv.gz", "cells.csv", "cell_metadata.csv.gz", "cell_metadata.csv"))
    if (is.null(counts) || is.null(cells)) stop("Missing native counts or cells metadata in ", root)
    optional <- function(field, defaults) {
      if (field %in% names(manifest) && !is.na(manifest[[field]][i]) && nzchar(manifest[[field]][i])) {
        p <- manifest[[field]][i]
        if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(root, p)
        if (!file.exists(p)) stop("Missing ", field, ": ", p)
        p
      } else find(defaults)
    }
    pixel <- if ("pixel_size_um" %in% names(manifest)) suppressWarnings(as.numeric(manifest$pixel_size_um[i])) else NULL
    if (length(pixel) && is.na(pixel)) pixel <- NULL
    xs_load_dataset(counts, cells,
      image_paths = optional("image", c("morphology_focus.ome.tif", "morphology_focus/morphology_focus_0000.ome.tif", "morphology_mip.ome.tif")),
      transform_path = optional("transform", "micron_to_pixel.csv"),
      boundary_path = optional("boundaries", c("cell_boundaries.parquet", "cell_boundaries.csv.gz")),
      molecule_path = optional("transcripts", c("transcripts.parquet", "transcripts.csv.gz")),
      pixel_size = pixel, max_molecules = max_molecules, dataset_name = manifest$sample[i])
  })
  xs_combine_datasets(parts, manifest)
}

xs_load_condition_example <- function() {
  file <- file.path(XS_EXAMPLE_DIR, "xenium_skin_example.rds")
  if (!file.exists(file)) stop("Prepare the example with scripts/download_example.R and scripts/prepare_example.R.")
  ds <- readRDS(file); ds$loaded_at <- Sys.time(); ds
}

xs_load_example <- function() {
  ds <- xs_load_condition_example()
  xs_subset_dataset(ds, sample = ds$sample_manifest$sample[1])
}

xs_subset_dataset <- function(ds, sample = NULL, cells = NULL) {
  if (!is.null(sample)) cells <- rownames(ds$object[[]])[as.character(ds$object$sample) %in% sample]
  # cells missing from an object (removed by QC or doublet review, or a
  # selection made before reclustering) are left out instead of failing
  cells <- intersect(as.character(cells), colnames(ds$object))
  if (!length(cells)) stop("The selected region contains no cells.")
  ds$object <- subset(ds$object, cells = cells)
  if (!is.null(ds$raw_object)) {
    raw_cells <- intersect(cells, colnames(ds$raw_object))
    ds$raw_object <- if (length(raw_cells)) subset(ds$raw_object, cells = raw_cells) else NULL
  }
  samples <- unique(as.character(ds$object$sample))
  keep <- vapply(ds$images, function(im) is.null(im$sample) || im$sample %in% samples, logical(1))
  ds$images <- ds$images[keep]; ds$extents <- ds$extents[keep]
  if (!is.null(ds$boundaries)) {
    # polygons stored as sf: sf's own subsetting keeps them valid, and it is
    # only used when the sf package is loaded (otherwise the geometry column
    # loses its class: "sf_column does not point to a geometry column")
    if (inherits(ds$boundaries, "sf")) loadNamespace("sf")
    ds$boundaries <- ds$boundaries[ds$boundaries$cell %in% cells, , drop = FALSE]
  }
  if (!is.null(ds$molecules) && "sample" %in% names(ds$molecules))
    ds$molecules <- ds$molecules[ds$molecules$sample %in% samples, , drop = FALSE]
  ds
}
