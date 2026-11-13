#!/usr/bin/env Rscript
# Public GEO sources: about 930 MB compressed; cached files are reused.
options(timeout = 1800)
dir.create("data/public_source", recursive = TRUE, showWarnings = FALSE)
records <- list(c("GSM9305563", "Mock"), c("GSM9305564", "SH"))
manifest <- list()
for (record in records) {
  acc <- record[1]; label <- record[2]
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9305nnn/", acc, "/suppl/")
  metadata <- file.path("data/public_source", paste0(acc, "_metadata.txt"))
  if (!file.exists(metadata)) download.file(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", acc,
    "&targ=self&form=text&view=full"), metadata, mode = "wb", quiet = TRUE)
  for (suffix in c("cell_boundaries.csv.gz", "transcripts.csv.gz", "morphology_focus.ome.tif.gz")) {
    name <- paste(acc, label, suffix, sep = "_")
    dest <- file.path("data/public_source", name)
    if (!file.exists(dest)) {
      message("Downloading ", name)
      download.file(paste0(url, name), paste0(dest, ".partial"), mode = "wb", quiet = TRUE)
      if (!file.rename(paste0(dest, ".partial"), dest)) stop("Could not finalize download: ", dest)
    }
    manifest[[length(manifest) + 1L]] <- data.frame(accession = acc, file = name,
      url = paste0(url, name), bytes = file.info(dest)$size,
      md5 = unname(tools::md5sum(dest)), downloaded_utc = format(Sys.time(), tz = "UTC"))
    message("Ready: ", name, " (", round(file.info(dest)$size / 1024^2, 1), " MiB)")
    write.csv(do.call(rbind, manifest), "data/public_source/manifest.csv", row.names = FALSE)
  }
}
message("Next: Rscript scripts/prepare_example.R")
