#!/usr/bin/env Rscript
# Export validation must fail before a device, plot callback or ZIP is created.
source("global.R")

local({
  tmp <- tempfile("xsdavis_export_safety_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  expect_error_like <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
    if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
      stop("Expected error matching '", pattern, "', got: ", msg)
  }
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3),
    ggplot2::aes(x, y)) + ggplot2::geom_point()
  target <- file.path(tmp, "invalid.jpg")

  message("[1/5] Malformed scalar values and unsupported formats fail before writing")
  bad_numbers <- list(NULL, numeric(), c(3, 4), NA_real_, NaN, Inf,
    -Inf, "9", TRUE, 1 + 1i, matrix(9), list(9), 0, -1, 41)
  for (value in bad_numbers) {
    expect_error_like(xs_save_plot(p, target, width = value), "width")
    expect_error_like(xs_save_plot(p, target, height = value), "height")
    stopifnot(!file.exists(target))
  }
  for (value in c(bad_numbers[1:14], list(71, 1201))) {
    expect_error_like(xs_save_plot(p, target, dpi = value), "DPI")
    stopifnot(!file.exists(target))
  }
  for (value in list(NULL, character(), c("jpg", "png"), NA_character_,
                     "", "gif", " JPG ", 1, TRUE, list("jpg"), matrix("jpg"))) {
    expect_error_like(xs_save_plot(p, target, format = value), "format")
    stopifnot(!file.exists(target))
  }

  message("[2/5] Raster dimensions use a bounded pixel budget; vectors retain large canvases")
  for (fmt in c("jpg", "JPEG", "png", "tiff", "bmp"))
    expect_error_like(xs_save_plot(p, target, fmt, 30, 30, 1200), "50 million pixel")
  expect_error_like(xs_save_plot(p, target, "png", 0.001, 1, 72), "at least one pixel")
  stopifnot(!file.exists(target))
  xs_validate_plot_export("png", 10, 5, 1000) # exactly 50 million pixels
  expect_error_like(xs_validate_plot_export("png", 10.001, 5, 1000), "50 million pixel")
  xs_validate_plot_export("pdf", 40, 40, 1200)
  xs_validate_plot_export("svg", 40, 40, 1200)
  xs_validate_plot_export("eps", 40, 40, 1200)
  xs_validate_plot_export("ps", 40, 40, 1200)

  message("[3/5] Defaults, JPEG alias, small figures and supported individual devices work")
  default <- file.path(tmp, "default.jpg")
  xs_save_plot(p, default)
  stopifnot(file.info(default)$size > 0)
  bmp_available <- isTRUE(base::capabilities("cairo")) ||
    identical(.Platform$OS.type, "windows") ||
    (isTRUE(base::capabilities("X11")) && nzchar(Sys.getenv("DISPLAY")))
  device_formats <- c("JPG", "JPEG", "png", "tiff", "pdf", "svg", "eps", "ps")
  if (bmp_available) device_formats <- c(device_formats, "bmp")
  for (fmt in device_formats) {
    path <- file.path(tmp, paste0("figure.", tolower(fmt)))
    xs_save_plot(p, path, fmt, 2, 2, 72)
    stopifnot(file.exists(path), file.info(path)$size > 0)
  }
  if (!bmp_available)
    expect_error_like(xs_save_plot(p, file.path(tmp, "figure.bmp"), "bmp", 2, 2, 72),
      "BMP export requires")
  large_vector <- file.path(tmp, "large.pdf")
  xs_save_plot(p, large_vector, "pdf", 40, 40, 1200)
  stopifnot(file.info(large_vector)$size > 0)
  for (fmt in c("eps", "ps")) {
    path <- file.path(tmp, paste0("large.", fmt))
    xs_save_plot(p, path, fmt, 40, 40, 1200)
    stopifnot(file.info(path)$size > 0)
  }

  message("[4/5] Invalid bulk parameters leave files and plot callbacks untouched")
  registry <- xs_new_registry()
  calls <- 0L
  registry$plots$figure <- list(page = "Test", fun = function() {
    calls <<- calls + 1L
    p
  })
  registry$tables$values <- list(page = "Test", fun = function() data.frame(x = 1:3))
  archive <- file.path(tmp, "bulk.zip")
  writeLines("existing output", archive)
  original <- readBin(archive, "raw", n = file.info(archive)$size)
  directories <- list.files(tempdir(), pattern = "^xsdavis_export_", all.files = TRUE)
  bad_bulk <- list(
    list(NULL, 5, 4, 72), list(character(), 5, 4, 72),
    list(c("jpg", "gif"), 5, 4, 72), list(c("jpg", NA_character_), 5, 4, 72),
    list("jpg", c(5, 6), 4, 72), list("jpg", 5, Inf, 72),
    list("jpg", 5, 4, "72"), list(c("pdf", "jpg"), 30, 30, 1200))
  for (args in bad_bulk) {
    expect_error_like(do.call(xs_build_bulk_zip,
      c(list(registry = registry), setNames(args, c("formats", "width", "height", "dpi")),
        list(out_file = archive))), "format|width|height|DPI|50 million pixel")
    stopifnot(calls == 0L,
      identical(readBin(archive, "raw", n = file.info(archive)$size), original),
      identical(list.files(tempdir(), pattern = "^xsdavis_export_", all.files = TRUE), directories))
  }

  message("[5/5] Bulk exports normalize aliases and include valid plots and tables")
  fractions <- numeric()
  bulk_formats <- c("JPEG", "jpg", "png", "pdf", "EPS", "eps", "PS", "ps")
  if (bmp_available) bulk_formats <- c(bulk_formats, "BMP", "bmp")
  normalized <- xs_validate_plot_export(bulk_formats, 5, 4, 72,
    multiple_formats = TRUE)$formats
  stopifnot(identical(normalized,
    c("jpg", "png", "pdf", "eps", "ps", if (bmp_available) "bmp")))
  xs_build_bulk_zip(registry, bulk_formats, 5, 4, 72, archive,
    progress = function(frac, label) fractions <<- c(fractions, frac))
  archive_listing <- utils::unzip(archive, list = TRUE)
  exported <- archive_listing$Name
  expected_plots <- paste0("Test/figure.", normalized)
  expected <- c(expected_plots, "Test/values.csv", "EXPORT_LOG.txt", "SESSION_INFO.txt")
  expected_sizes <- archive_listing$Length[match(expected, exported)]
  stopifnot(calls == 1L, all(expected %in% exported), all(expected_sizes > 0),
    sum(exported == "Test/figure.jpg") == 1L,
    sum(exported == "Test/figure.eps") == 1L,
    sum(exported == "Test/figure.ps") == 1L,
    !any(grepl("[.]jpeg$", exported)), all(diff(fractions) >= 0), tail(fractions, 1) == 1)
  vector_archive <- file.path(tmp, "vectors.zip")
  xs_build_bulk_zip(registry, c("pdf", "svg", "eps", "ps"), 40, 40, 1200,
    vector_archive)
  stopifnot(all(c("Test/figure.pdf", "Test/figure.svg", "Test/figure.eps",
    "Test/figure.ps") %in%
    utils::unzip(vector_archive, list = TRUE)$Name))
  message("Export safety regression tests passed.")
})
