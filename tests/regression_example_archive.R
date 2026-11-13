#!/usr/bin/env Rscript
source("global.R")
local({
  tmp <- tempfile("xs_archive_safety_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  writeLines("not example data", file.path(tmp, "outside.txt"))
  archive <- file.path(tmp, "invalid.zip")
  zip::zip(archive, files = "outside.txt", root = tmp)
  dest <- file.path(tmp, "example")
  bad_hash <- try(xs_install_example_archive(archive, dest, paste(rep("0", 64), collapse = "")), silent = TRUE)
  stopifnot(inherits(bad_hash, "try-error"), grepl("checksum", bad_hash), !dir.exists(dest))
  bad_path <- try(xs_install_example_archive(archive, dest,
    digest::digest(file = archive, algo = "sha256")), silent = TRUE)
  stopifnot(inherits(bad_path, "try-error"), grepl("Unsafe", bad_path), !dir.exists(dest))
  cfg <- xs_example_download_config()
  stopifnot(startsWith(cfg$url, "https://www.gudalab-rtools.net/XeniumFlow/"),
    grepl("^[a-f0-9]{64}$", cfg$sha256))
  message("PASS: archive checksum and unsafe-path rejection, XeniumFlow hosting configuration")
})
