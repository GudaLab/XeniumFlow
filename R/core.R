# Input, image, progress, logging, and session helpers --------------------------

xs_safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  sub("^_+|_+$", "", x)
}

xs_read_table <- function(path, nrows = Inf, select = NULL,
                           first_column_character = FALSE) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  args <- list(input = path, data.table = FALSE, check.names = FALSE,
               showProgress = FALSE)
  if (is.finite(nrows)) args$nrows <- as.integer(nrows)
  if (!is.null(select)) args$select <- select
  if (isTRUE(first_column_character)) args$colClasses <- list(character = 1L)
  do.call(data.table::fread, args)
}

xs_pick_col <- function(nms, candidates, required = TRUE) {
  hit <- candidates[tolower(candidates) %in% tolower(nms)]
  if (length(hit)) return(nms[match(tolower(hit[[1]]), tolower(nms))])
  if (required) stop("Could not find any of these columns: ",
                     paste(candidates, collapse = ", "))
  NULL
}

xs_read_transform <- function(path) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  x <- tryCatch(as.matrix(utils::read.table(path, header = FALSE)),
                error = function(e) NULL)
  if (is.null(x) || !all(dim(x) == c(3, 3))) {
    x <- tryCatch(as.matrix(utils::read.csv(path, header = FALSE)),
                  error = function(e) NULL)
  }
  if (is.null(x) || !all(dim(x) == c(3, 3)))
    stop("The micron-to-pixel transform must be a numeric 3 x 3 matrix.")
  suppressWarnings(storage.mode(x) <- "double")
  if (any(!is.finite(x)) || any(abs(x[3, ] - c(0, 0, 1)) > 1e-8) ||
      abs(det(x)) < .Machine$double.eps)
    stop("The micron-to-pixel transform must be a finite, invertible affine 3 x 3 matrix.")
  if (any(abs(c(x[1, 2], x[2, 1])) > 1e-8) || any(diag(x)[1:2] <= 0))
    stop("Image previews currently support positive scaling and translation only; rotated or sheared transforms require image resampling.")
  x
}

xs_read_image_preview <- function(path, max_dim = 1600L) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  if (!requireNamespace("magick", quietly = TRUE))
    stop("Package 'magick' is required to preview spatial images.")
  im <- magick::image_read(path)
  im <- im[1]
  info0 <- magick::image_info(im)
  # Keep the file's pixel orientation: the supplied affine transform refers to it.
  im <- magick::image_resize(im, paste0(max_dim, "x", max_dim, ">"))
  info <- magick::image_info(im)
  raster <- as.raster(im)
  # Xenium pixel-y increases from the image top. ggplot y increases upward,
  # so reverse image rows before placing it in micron coordinates.
  raster <- raster[nrow(raster):1L, , drop = FALSE]
  list(
    raster = raster,
    original_width = as.numeric(info0$width),
    original_height = as.numeric(info0$height),
    width = as.numeric(info$width),
    height = as.numeric(info$height),
    name = basename(path)
  )
}

xs_image_opacity_raster <- function(raster, opacity) {
  # R raster objects use row-major storage; matrix assignment uses column-major.
  # Convert explicitly to preserve pixel ordering when changing alpha.
  m <- as.matrix(raster)
  as.raster(matrix(grDevices::adjustcolor(as.vector(m), alpha.f = opacity),
                   nrow = nrow(m), ncol = ncol(m)))
}

xs_image_extent <- function(image, transform = NULL, meta = NULL) {
  if (is.null(image)) return(NULL)
  if (!is.null(transform)) {
    inv <- solve(transform)
    corners <- cbind(
      c(0, image$original_width, 0, image$original_width),
      c(0, 0, image$original_height, image$original_height),
      1
    )
    mic <- t(inv %*% t(corners))
    return(list(xmin = min(mic[, 1]), xmax = max(mic[, 1]),
                ymin = min(mic[, 2]), ymax = max(mic[, 2]),
                aligned = TRUE))
  }
  if (!is.null(meta)) {
    pad_x <- diff(range(meta$center_x, na.rm = TRUE)) * 0.02
    pad_y <- diff(range(meta$center_y, na.rm = TRUE)) * 0.02
    return(list(xmin = min(meta$center_x, na.rm = TRUE) - pad_x,
                xmax = max(meta$center_x, na.rm = TRUE) + pad_x,
                ymin = min(meta$center_y, na.rm = TRUE) - pad_y,
                ymax = max(meta$center_y, na.rm = TRUE) + pad_y,
                aligned = FALSE))
  }
  list(xmin = 0, xmax = image$original_width,
       ymin = 0, ymax = image$original_height, aligned = FALSE)
}

xs_build_context_raster <- function(meta, value_col = "DAPI_raw", bins = 180L,
                                    sample_col = "sample") {
  if (!all(c("center_x", "center_y", value_col) %in% names(meta))) return(NULL)
  sample_id <- if (sample_col %in% names(meta)) as.character(meta[[sample_col]]) else
    rep("sample_1", nrow(meta))
  z <- data.frame(
    sample = sample_id,
    x = as.numeric(meta$center_x), y = as.numeric(meta$center_y),
    intensity = suppressWarnings(as.numeric(meta[[value_col]])),
    stringsAsFactors = FALSE
  )
  z <- z[is.finite(z$x) & is.finite(z$y) & is.finite(z$intensity) &
           !is.na(z$sample) & nzchar(z$sample), , drop = FALSE]
  if (!nrow(z)) return(NULL)
  bins <- max(32L, min(400L, as.integer(bins)))
  pieces <- lapply(split(z, z$sample, drop = TRUE), function(d) {
    xr <- range(d$x); yr <- range(d$y)
    if (diff(xr) <= 0 || diff(yr) <= 0) return(NULL)
    d$ix <- pmin(bins, pmax(1L, floor((d$x - xr[1]) / diff(xr) * bins) + 1L))
    d$iy <- pmin(bins, pmax(1L, floor((d$y - yr[1]) / diff(yr) * bins) + 1L))
    a <- stats::aggregate(log1p(d$intensity),
                          by = list(ix = d$ix, iy = d$iy), FUN = stats::median)
    names(a)[3] <- "value"
    lim <- stats::quantile(a$value, c(0.02, 0.98), na.rm = TRUE, names = FALSE)
    if (!all(is.finite(lim)) || diff(lim) <= 0) lim <- range(a$value, na.rm = TRUE)
    a$value <- if (diff(lim) > 0) pmin(1, pmax(0, (a$value - lim[1]) / diff(lim))) else 1
    a$x <- xr[1] + (a$ix - 0.5) * diff(xr) / bins
    a$y <- yr[1] + (a$iy - 0.5) * diff(yr) / bins
    a$tile_width <- diff(xr) / bins
    a$tile_height <- diff(yr) / bins
    a$sample <- d$sample[[1]]
    a[, c("sample", "x", "y", "value", "tile_width", "tile_height"), drop = FALSE]
  })
  out <- do.call(rbind, Filter(Negate(is.null), pieces))
  if (is.null(out) || !nrow(out)) return(NULL)
  rownames(out) <- NULL
  out
}

xs_panel_qc_metadata <- function(mat, meta) {
  totals <- as.numeric(Matrix::colSums(mat))
  if ("transcript_count" %in% names(meta) &&
      !isTRUE(all.equal(as.numeric(meta$transcript_count), totals)) &&
      !"source_transcript_count" %in% names(meta))
    meta$source_transcript_count <- meta$transcript_count
  meta$transcript_count <- totals
  mito <- grep("^(MT-|mt-)", rownames(mat))
  meta$percent_mito <- if (length(mito)) {
    ifelse(totals > 0, 100 * Matrix::colSums(mat[mito, , drop = FALSE]) / totals, 0)
  } else NA_real_
  meta
}

xs_normalize_species <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[x %in% c("homo sapiens", "hs", "hsa")] <- "human"
  x[x %in% c("mus musculus", "mm", "mmu")] <- "mouse"
  if (!length(x) || anyNA(x) || any(!x %in% c("human", "mouse")))
    stop("Species must be either 'human' or 'mouse'.")
  x
}

xs_validate_sample_info <- function(sample_info, n_pairs = NULL) {
  if (is.null(sample_info) || !is.data.frame(sample_info))
    stop("The sample mapping must contain exactly one row per uploaded file pair.")
  if (is.null(n_pairs)) n_pairs <- nrow(sample_info)
  if (length(n_pairs) != 1L || !is.finite(n_pairs) || n_pairs < 1L ||
      nrow(sample_info) != as.integer(n_pairs))
    stop("The sample mapping must contain exactly one row per uploaded file pair.")
  required <- c("sample", "condition")
  if (!all(required %in% names(sample_info)))
    stop("The sample mapping must contain 'sample' and 'condition' columns.")
  out <- as.data.frame(sample_info, stringsAsFactors = FALSE, check.names = FALSE)
  for (field in intersect(c("sample", "condition", "species", "accession", "batch", "donor"),
                          names(out)))
    out[[field]] <- trimws(as.character(out[[field]]))
  if (anyNA(out$sample) || any(!nzchar(out$sample)))
    stop("Every uploaded file pair needs a non-empty sample name.")
  keys <- xs_safe_name(out$sample)
  if (any(!nzchar(keys)) || anyDuplicated(keys))
    stop("Sample names must be unique after filename-safe formatting.")
  if (anyNA(out$condition) || any(!nzchar(out$condition)))
    stop("Every uploaded sample needs a non-empty experimental condition/group.")
  if (!"species" %in% names(out)) out$species <- "mouse"
  out$species <- xs_normalize_species(out$species)
  if (length(unique(out$species)) != 1L)
    stop("All samples in one XeniumFlow dataset must use the same species.")
  out
}

xs_attach_sample_metadata <- function(ds, sample_info) {
  info <- xs_validate_sample_info(sample_info, nrow(sample_info))
  fields <- intersect(c("sample", "condition", "accession", "batch", "donor"), names(info))
  for (object_field in c("object", "raw_object")) {
    obj <- ds[[object_field]]
    if (is.null(obj)) next
    md <- obj[[]]
    if (nrow(info) == 1L) {
      for (field in fields) obj[[field]] <- rep(as.character(info[[field]][1]), ncol(obj))
    } else {
      if (!"sample" %in% names(md))
        stop("Multi-row provenance requires a sample column in cell metadata.")
      index <- match(as.character(md$sample), info$sample)
      if (anyNA(index))
        stop("Cell metadata contains samples that are missing from the sample mapping.")
      for (field in setdiff(fields, "sample")) obj[[field]] <- as.character(info[[field]][index])
    }
    obj$xs_sample_group <- factor(paste(obj$condition, obj$sample, sep = " — "))
    obj@misc$xs_species <- info$species[[1]]
    obj@misc$xs_sample_manifest <- info
    ds[[object_field]] <- obj
  }
  ds$species <- info$species[[1]]
  ds$sample_manifest <- info
  ds
}

xs_sample_mapping <- function(obj) {
  md <- obj[[]]
  sample <- if ("sample" %in% names(md)) as.character(md$sample) else
    rep("sample_1", nrow(md))
  condition <- if ("condition" %in% names(md)) as.character(md$condition) else
    rep("Unspecified", nrow(md))
  fields <- intersect(c("sample", "condition", "accession", "batch", "donor"), names(md))
  x <- data.frame(sample = sample, condition = condition, stringsAsFactors = FALSE)
  for (field in setdiff(fields, c("sample", "condition")))
    x[[field]] <- as.character(md[[field]])
  # empty batch / donor / accession values are NA after reading a manifest;
  # aggregate() drops rows with NA keys, so they become "" here
  for (field in names(x)) { v <- x[[field]]; v[is.na(v)] <- ""; x[[field]] <- v }
  x$cells <- 1L
  keys <- setdiff(names(x), "cells")
  out <- stats::aggregate(x$cells, x[keys], sum)
  names(out)[names(out) == "x"] <- "cells"
  out$species <- obj@misc$xs_species %||% "unknown"
  out[, c("sample", "condition", setdiff(names(out), c("sample", "condition"))), drop = FALSE]
}

xs_count_table_to_sparse <- function(counts, rows = seq_len(nrow(counts))) {
  # Build compressed cell-by-gene columns directly, then transpose the sparse
  # matrix. Never allocate a dense cells x genes matrix or its dense transpose.
  genes <- names(counts)[-1L]
  n_genes <- length(genes)
  n_cells <- length(rows)
  if (!n_genes || !n_cells) stop("The count table must contain genes and matched cells.")
  if (anyNA(rows) || any(!is.finite(rows)) || any(rows != floor(rows)) ||
      any(rows < 1 | rows > nrow(counts)) || anyDuplicated(rows))
    stop("Count row selections must be unique valid cell indices.")
  nonzero <- numeric(n_genes)
  for (g in seq_len(n_genes)) {
    values <- counts[[g + 1L]]
    if (inherits(values, "integer64")) {
      if (!requireNamespace("bit64", quietly = TRUE))
        stop("Reading 64-bit integer counts requires package 'bit64'.")
      # Values outside the consecutive exact-integer range are rejected below,
      # including integers rounded to 2^53 during conversion.
      values <- suppressWarnings(as.numeric(values))
      counts[[g + 1L]] <- values
    }
    if (!is.numeric(values) || is.complex(values))
      stop("Every gene count column must contain numeric counts.")
    if (any(!is.finite(values) | values < 0 | values != floor(values)))
      stop("Gene counts must be finite, non-negative integers.")
    if (any(values > 2^53 - 1))
      stop("Gene counts exceed R's safe exact-integer range (2^53 - 1). Check the input file.")
    # Validate all rows, even when unmatched IDs will be excluded from import.
    nonzero[g] <- sum(values[rows] != 0)
  }
  nnz <- sum(nonzero)
  if (nnz > .Machine$integer.max || n_genes > .Machine$integer.max ||
      n_cells > .Machine$integer.max)
    stop("The count matrix exceeds the in-memory sparse-matrix index limit. Load a smaller subset.")
  offsets <- as.integer(c(0, cumsum(nonzero)))
  indices <- integer(nnz)
  values <- numeric(nnz)
  for (g in seq_len(n_genes)) {
    if (nonzero[g] == 0) next
    column <- counts[[g + 1L]][rows]
    cells <- which(column != 0)
    pos <- seq.int(offsets[g] + 1L, offsets[g + 1L])
    indices[pos] <- cells - 1L
    values[pos] <- column[cells]
  }
  compressed <- methods::new("dgCMatrix", i = indices, p = offsets, x = values,
    Dim = as.integer(c(n_cells, n_genes)),
    Dimnames = list(as.character(counts[[1L]][rows]), genes))
  Matrix::t(compressed)
}

xs_increment_visitors <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  lock_path <- paste0(path, ".lock")
  lk <- filelock::lock(lock_path, timeout = 5000)
  if (is.null(lk)) stop("Visitor counter is busy; no count was written.")
  on.exit(filelock::unlock(lk), add = TRUE)
  raw <- if (file.exists(path)) readLines(path, n = 1L, warn = FALSE) else character()
  n <- if (!length(raw) || !nzchar(trimws(raw))) 0 else suppressWarnings(as.numeric(raw))
  if (length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n))
    stop("Visitor counter contains an invalid value; the stored file was preserved.")
  n <- n + 1L
  writeLines(as.character(n), path)
  n
}

xs_stage_set <- function(shared, id, value, label, state = "running",
                         session = shiny::getDefaultReactiveDomain()) {
  # These helpers are also used during server-session initialization, before
  # any observer/render function is running. Newer Shiny releases correctly
  # reject a reactiveValues read without a reactive consumer, so isolate the
  # read while retaining the normal reactive notification on assignment.
  z <- shiny::isolate(shared$stages) %||% list()
  z[[id]] <- list(value = max(0, min(1, value)), label = label, state = state)
  shared$stages <- z
  # Reactive UI rendering waits for a synchronous analysis to return. Send
  # phase updates directly as well so the browser can update during the job.
  if (!is.null(session)) session$sendCustomMessage("xs-stage-update", c(list(id = id), z[[id]]))
}

xs_log <- function(shared, session, message, level = "INFO") {
  line <- sprintf("[%s] [%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  level, message)
  old_lines <- shiny::isolate(shared$log_lines) %||% character()
  shared$log_lines <- c(old_lines, line)
  cat("[XeniumFlow] ", line, "\n", sep = "")
  flush.console()
  # Live Console of the Run Log page (falls back to the plain line message).
  logger <- xs_console_get(session)
  if (!is.null(logger)) {
    xs_console_write(logger, line, xs_console_type(level))
  } else if (!is.null(session)) {
    session$sendCustomMessage("xs-log-line", line)
  }
  invisible(line)
}

xs_with_progress <- function(shared, session, id, title, steps, code) {
  n <- length(steps)
  xs_stage_set(shared, id, 0, "Starting…", "running")
  xs_log(shared, session, paste0(title, " started"))
  i <- 0L
  tryCatch(
    shiny::withProgress(message = title, value = 0, {
      tick <- function(detail = NULL, fraction = NULL) {
        i <<- i + 1L
        detail <- detail %||% steps[[min(i, n)]]
        value <- if (is.null(fraction)) min(i / n, 0.99) else
          max(0, min(fraction, 0.99))
        shiny::setProgress(value = value, detail = detail)
        xs_stage_set(shared, id, value, detail, "running")
        xs_log(shared, session, paste0(title, ": ", detail))
      }
      ans <- withCallingHandlers(
        code(tick),
        message = function(m) xs_log(shared, session, conditionMessage(m), "MESSAGE"),
        warning = function(w) xs_log(shared, session, conditionMessage(w), "WARNING")
      )
      shiny::setProgress(1, detail = "Complete")
      xs_stage_set(shared, id, 1, "Complete", "complete")
      xs_log(shared, session, paste0(title, " completed"), "DONE")
      ans
    }),
    error = function(e) {
      xs_stage_set(shared, id, 1, conditionMessage(e), "failed")
      xs_log(shared, session, paste0(title, " failed: ", conditionMessage(e)),
             "ERROR")
      stop(e)
    }
  )
}

xs_stage_ui <- function(id) shiny::uiOutput(paste0(id, "_stage"))

# Live progress bar shown at the top of each analysis page (VisiumFlow /
# GeomxFlow style Bootstrap progress bar). Updated live by "xs-stage-update".
xs_render_stage <- function(output, id, shared) {
  output[[paste0(id, "_stage")]] <- shiny::renderUI({
    x <- (shared$stages %||% list())[[id]] %||%
      list(value = 0, label = "Ready", state = "idle")
    cls <- paste("xs-stage", paste0("xs-stage-", x$state))
    bar <- switch(x$state, running = "progress-bar progress-bar-striped active",
      complete = "progress-bar progress-bar-success", failed = "progress-bar progress-bar-danger",
      "progress-bar progress-bar-info")
    tags$div(id = paste0(id, "_progress"), class = cls,
      tags$div(class = "xs-stage-row",
        tags$span(icon(if (x$state == "complete") "circle-check" else
                         if (x$state == "failed") "triangle-exclamation" else
                           "spinner"), " ",
                  tags$span(class = "xs-stage-label", x$label)),
        tags$span(class = "xs-stage-percent", sprintf("%d%%", round(100 * x$value)))
      ),
      tags$div(class = "xs-stage-track progress", role = "progressbar",
               `aria-label` = paste(id, "analysis progress"),
               `aria-valuemin` = 0, `aria-valuemax` = 100,
               `aria-valuenow` = round(100 * x$value), `aria-valuetext` = x$label,
               tags$div(class = paste("xs-stage-fill", bar),
                        style = sprintf("width: %.1f%%", 100 * x$value)))
    )
  })
}

xs_require_data <- function(rv) {
  shiny::validate(shiny::need(!is.null(rv$dataset),
                             "Load the example or upload a dataset first."))
  rv$dataset
}
