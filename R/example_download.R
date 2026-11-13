# =============================================================================
# R/example_download.R  (XeniumFlow) - built-in example dataset
#
# The built-in example (GEO GSE310658, all 62,074 Xenium cells of mock/PBS and
# SspA + house-dust-mite treated mouse skin, with DAPI images) is one ZIP file:
#
#   www/example_data/XS-DAVis_example_GSE310658.zip   (about 40 MB)
#
# It is too large for the GitHub repository, so it is listed in .gitignore and
# the app gets it on first use. When the example is chosen and Load dataset (or
# "Try the example data" on Home) is clicked:
#   1. the extracted example in data/example is used if it is complete;
#   2. otherwise the ZIP in www/example_data/ is checked and extracted;
#   3. otherwise the ZIP is downloaded once from the XeniumFlow web server
#        https://www.gudalab-rtools.net/XeniumFlow/example_data/<zip>
#      into www/example_data/, its SHA-256 checksum is verified, and it is
#      extracted. The analysis then starts.
# When the app folder is not writable (for example on a shared server), the
# ZIP and the extracted example are kept in the R user cache folder instead.
#
# Another download location can be set with options(xsdavis.example_url = ...)
# or the environment variable XS_DAVIS_EXAMPLE_URL (a folder URL or the full
# ZIP URL); XS_DAVIS_EXAMPLE_SHA256 overrides the checksum. Defaults are in
# config/example_download.json.
#
# For the web server: keep the ZIP in www/example_data of the deployed XeniumFlow
# app so it is served at the URL above.
# =============================================================================

XS_EXAMPLE_BUNDLE <- "xenium_skin_example.rds"
XS_EXAMPLE_DEFAULT_BASE_URL <- "https://www.gudalab-rtools.net/XeniumFlow/example_data"

xs_example_config <- function() {
  path <- file.path(XS_APP_DIR, "config", "example_download.json")
  cfg <- if (file.exists(path)) jsonlite::read_json(path, simplifyVector = TRUE) else list()
  cfg$file <- cfg$file %||% "XS-DAVis_example_GSE310658.zip"
  base <- cfg$base_url %||% XS_EXAMPLE_DEFAULT_BASE_URL
  override <- getOption("xsdavis.example_url", "")
  if (!nzchar(override)) override <- Sys.getenv("XS_DAVIS_EXAMPLE_URL", "")
  url <- NULL
  if (nzchar(override)) {
    if (grepl("[.]zip$", override, ignore.case = TRUE)) url <- override else base <- override
  }
  cfg$base_url <- sub("/+$", "", base)
  cfg$url <- url %||% paste0(cfg$base_url, "/", cfg$file)
  cfg$sha256 <- Sys.getenv("XS_DAVIS_EXAMPLE_SHA256", cfg$sha256 %||% "")
  cfg$size_mb <- cfg$size_mb %||% 40
  cfg
}

# Older name, kept for scripts and tests.
xs_example_download_config <- function() xs_example_config()

# Folder holding the example ZIP: www/example_data of the app, or the R user
# cache folder when the app folder cannot be written to.
xs_example_zip_dirs <- function() {
  unique(c(file.path(XS_APP_DIR, "www", "example_data"),
           file.path(xs_example_cache_root(), "example_data")))
}

xs_example_zip_write_dir <- function() {
  app <- file.path(XS_APP_DIR, "www", "example_data")
  if (xs_dir_writable(app)) return(app)
  cache <- file.path(xs_example_cache_root(), "example_data")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  message("The app folder ", app, " is not writable; the example ZIP is kept in ", cache, ".")
  cache
}

xs_example_ready <- function(dir = XS_EXAMPLE_DIR) file.exists(file.path(dir, XS_EXAMPLE_BUNDLE))

xs_example_sha_ok <- function(path, sha256) {
  file.exists(path) && grepl("^[a-fA-F0-9]{64}$", sha256) &&
    identical(tolower(digest::digest(file = path, algo = "sha256")), tolower(sha256))
}

# Where the example will come from when Load dataset is clicked.
xs_example_status <- function() {
  cfg <- xs_example_config()
  if (xs_example_ready()) return(list(state = "ready", path = XS_EXAMPLE_DIR, config = cfg))
  for (dir in xs_example_zip_dirs()) {
    zip_path <- file.path(dir, cfg$file)
    if (file.exists(zip_path)) return(list(state = "zip", path = zip_path, config = cfg))
  }
  list(state = "download", path = cfg$url, config = cfg)
}

xs_example_status_text <- function() {
  st <- tryCatch(xs_example_status(), error = function(e) NULL)
  if (is.null(st)) return("")
  cfg <- st$config
  switch(st$state,
    ready = "The example files are on this computer; the analysis starts as soon as you click Load dataset.",
    zip = paste0("The example ZIP (", cfg$file, ") is in the example folder; it is extracted when you click Load dataset, then the data are loaded."),
    download = paste0("The example files are not on this computer yet. When you click Load dataset, ", cfg$file,
      " (about ", cfg$size_mb, " MB) is downloaded once from ", cfg$base_url,
      "/ into www/example_data, checked and extracted, then the data are loaded."))
}

xs_install_example_archive <- function(archive, destination, sha256, progress = NULL) {
  if (!grepl("^[a-fA-F0-9]{64}$", sha256)) stop("A SHA-256 checksum is required for the example archive.")
  if (!identical(tolower(digest::digest(file = archive, algo = "sha256")), tolower(sha256)))
    stop("Example download checksum mismatch; no files were installed.")
  entries <- utils::unzip(archive, list = TRUE)
  names <- gsub("\\\\", "/", entries$Name)
  if (!nrow(entries) || any(!startsWith(names, "example/")) ||
      any(grepl("(^|/)\\.\\.(/|$)|^[A-Za-z]:|^/", names)) ||
      anyDuplicated(names) || sum(entries$Length) > 20 * 1024^3)
    stop("Unsafe or oversized example archive; nothing was extracted.")
  if (xs_example_ready(destination))
    stop("Example destination already contains the example; existing data were preserved.")
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("xs_example_stage_", dirname(destination)); dir.create(stage, mode = "0700")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  if (is.function(progress)) progress(.75, "Checksum verified; extracting the example data")
  message("Extracting ", basename(archive), " (", nrow(entries), " files) ...")
  utils::unzip(archive, exdir = stage)
  folder <- file.path(stage, "example")
  files <- list.files(folder, recursive = TRUE, full.names = TRUE, all.files = TRUE)
  links <- Sys.readlink(files)
  if (any(!is.na(links) & nzchar(links))) stop("Example archive contains symbolic links.")
  rds <- file.path(folder, XS_EXAMPLE_BUNDLE)
  if (!file.exists(rds)) stop("The archive lacks the Xenium example bundle.")
  if (is.function(progress)) progress(.88, "Checking the 62,074-cell Xenium example")
  ds <- readRDS(rds)
  if (!inherits(ds$object, "Seurat") || !"Xenium" %in% names(ds$object@assays) ||
      ncol(ds$object) != 62074L || !length(ds$images))
    stop("Expected the complete 62,074-cell Xenium example with microscopy images.")
  rm(ds)
  if (dir.exists(destination)) {
    # An incomplete earlier extraction is kept aside, never silently deleted.
    aside <- paste0(destination, "_incomplete_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    if (!file.rename(destination, aside)) stop("Could not move the incomplete example folder aside.")
    message("An incomplete example folder was moved to ", aside, ".")
  }
  if (!file.rename(folder, destination)) stop("Could not finalize the example folder.")
  message("Example extracted to ", destination, ".")
  if (is.function(progress)) progress(.95, "Complete example installed: 62,074 cells and images")
  destination
}

# Download url to dest via dest.<pid>.part (an interrupted download never
# leaves a broken ZIP behind), reporting the percentage downloaded.
xs_example_fetch <- function(url, dest, progress = NULL, size_mb = 40) {
  part <- paste0(dest, ".", Sys.getpid(), ".part")
  if (file.exists(part)) unlink(part)
  on.exit(if (file.exists(part)) unlink(part), add = TRUE)
  message("Downloading ", basename(dest), " (about ", size_mb, " MB) from ", url, " ...")
  started <- Sys.time()
  last <- -1
  report <- function(now, total) {
    if (!is.function(progress) || !is.finite(total) || total <= 0) return(invisible())
    pct <- floor(100 * now / total)
    if (pct >= last + 2 || pct >= 100) {
      last <<- pct
      progress(.05 + .6 * now / total, sprintf("Downloading example data: %.1f of %.1f MB (%d%%)",
        now / 1e6, total / 1e6, pct))
    }
  }
  old <- options(timeout = max(3600, getOption("timeout"))); on.exit(options(old), add = TRUE)
  ok <- tryCatch({
    if (requireNamespace("curl", quietly = TRUE)) {
      h <- curl::new_handle()
      curl::handle_setopt(h, noprogress = FALSE, failonerror = TRUE, followlocation = TRUE,
        xferinfofunction = function(down, up) { report(down[2], down[1]); TRUE })
      curl::curl_download(url, part, handle = h, quiet = FALSE, mode = "wb")
    } else {
      status <- utils::download.file(url, part, mode = "wb", quiet = TRUE,
        method = if (isTRUE(capabilities("libcurl"))) "libcurl" else "auto")
      if (!identical(as.integer(status), 0L)) stop("download.file returned status ", status)
    }
    TRUE
  }, error = function(e) {
    message("Download failed: ", conditionMessage(e))
    FALSE
  })
  if (!ok || !file.exists(part) || !isTRUE(file.size(part) > 0)) return(FALSE)
  if (file.exists(dest)) unlink(dest)
  if (!isTRUE(file.rename(part, dest))) {
    if (!isTRUE(file.copy(part, dest, overwrite = TRUE))) stop("Could not save the downloaded file to ", dest)
  }
  message(sprintf("Downloaded %.1f MB in %s; saved to %s.", file.size(dest) / 1e6,
    format(round(difftime(Sys.time(), started, units = "secs"))), dest))
  TRUE
}

# Makes sure the extracted example exists (extracting the local ZIP or
# downloading it first). Returns XS_EXAMPLE_DIR.
xs_download_example_bundle <- function(progress = NULL) {
  if (xs_example_ready()) return(XS_EXAMPLE_DIR)
  cfg <- xs_example_config()
  if (!grepl("^[a-fA-F0-9]{64}$", cfg$sha256))
    stop("The example checksum is not configured. Set sha256 in config/example_download.json.")
  if (is.function(progress)) progress(.02, "Checking the example folder")
  parent <- dirname(XS_EXAMPLE_DIR); dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  lock <- filelock::lock(file.path(parent, "example_download.lock"), timeout = 0)
  if (is.null(lock)) stop("Another session is preparing the example. Please wait a moment, then click Load dataset again.")
  on.exit(filelock::unlock(lock), add = TRUE)
  if (xs_example_ready()) return(XS_EXAMPLE_DIR)

  # 1. a local ZIP (shipped with the app or downloaded earlier)
  for (dir in xs_example_zip_dirs()) {
    zip_path <- file.path(dir, cfg$file)
    if (!file.exists(zip_path)) next
    if (is.function(progress)) progress(.05, paste("Example ZIP found:", cfg$file, "- verifying checksum"))
    message("Example ZIP found: ", zip_path, ".")
    if (!xs_example_sha_ok(zip_path, cfg$sha256)) {
      bad <- paste0(zip_path, ".damaged_", format(Sys.time(), "%Y%m%d_%H%M%S"))
      file.rename(zip_path, bad)
      message("The example ZIP ", zip_path, " is damaged or incomplete (checksum mismatch); it was renamed to ",
        basename(bad), " and the example is downloaded again.")
      next
    }
    xs_install_example_archive(zip_path, XS_EXAMPLE_DIR, cfg$sha256, progress)
    return(XS_EXAMPLE_DIR)
  }

  # 2. download from the XeniumFlow web server
  dest <- file.path(xs_example_zip_write_dir(), cfg$file)
  message("The example files are not on this computer yet; they are downloaded once.")
  if (is.function(progress)) progress(.05, paste0("Example data are downloading (about ", cfg$size_mb,
    " MB). Please wait until completion."))
  if (!xs_example_fetch(cfg$url, dest, progress, cfg$size_mb))
    stop("The example data could not be downloaded from ", cfg$url,
      ". Check the internet connection, or download the ZIP by hand and place it in the example folder (",
      file.path(XS_APP_DIR, "www", "example_data"), "), then click Load dataset again. ",
      "You can still upload your own Xenium files or a saved RDS.", call. = FALSE)
  if (!xs_example_sha_ok(dest, cfg$sha256)) {
    unlink(dest)
    stop("The downloaded example ZIP failed its SHA-256 check and was removed; no files were installed. Please retry.",
      call. = FALSE)
  }
  if (is.function(progress)) progress(.68, "Download complete; checksum verified")
  xs_install_example_archive(dest, XS_EXAMPLE_DIR, cfg$sha256, progress)
  XS_EXAMPLE_DIR
}
