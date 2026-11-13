#!/usr/bin/env Rscript
# Builds the example ZIP that XeniumFlow downloads on first use; never changes the
# source example in data/example.
#
#   Rscript scripts/package_example.R            -> www/example_data/XS-DAVis_example_GSE310658.zip
#   Rscript scripts/package_example.R out.zip    -> another file name
#
# The ZIP is too large for GitHub (www/example_data/* is in .gitignore). Keep it
# in www/example_data of the deployed app so it is served at
#   https://www.gudalab-rtools.net/XeniumFlow/example_data/<file>
# A new ZIP gets a new SHA-256 checksum: with --update-config the checksum and
# size in config/example_download.json are updated.
source("global.R")
args <- commandArgs(trailingOnly = TRUE)
update_config <- "--update-config" %in% args
args <- setdiff(args, "--update-config")
cfg <- xs_example_config()
out <- if (length(args)) args[1] else file.path("www", "example_data", cfg$file)
if (file.exists(out)) stop("Destination exists: ", out, ". Move it away or choose a new archive filename.")
ds <- xs_load_condition_example()
stopifnot(ncol(ds$object) == 62074L, length(ds$images) >= 2L)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
out <- file.path(normalizePath(dirname(out)), basename(out))
zip::zipr(out, "example", root = dirname(XS_EXAMPLE_DIR), mode = "mirror")
manifest <- list(file = basename(out), cells = ncol(ds$object),
  sha256 = digest::digest(file = out, algo = "sha256"), bytes = file.info(out)$size,
  assay = "Xenium", accession = "GSE310658")
print(manifest)
if (update_config) {
  path <- file.path("config", "example_download.json")
  conf <- jsonlite::read_json(path, simplifyVector = TRUE)
  conf$file <- manifest$file
  conf$sha256 <- manifest$sha256
  conf$size_mb <- round(manifest$bytes / 1e6)
  jsonlite::write_json(conf, path, pretty = TRUE, auto_unbox = TRUE)
  message("Updated ", path, ".")
} else if (!identical(tolower(manifest$sha256), tolower(cfg$sha256))) {
  message("The checksum differs from config/example_download.json. Run again with --update-config, ",
          "or copy the sha256 above into that file, before uploading the ZIP.")
}
message("Upload the ZIP to www/example_data of the deployed XeniumFlow app (", cfg$base_url, "/).")
