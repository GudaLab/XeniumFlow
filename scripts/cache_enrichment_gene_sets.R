#!/usr/bin/env Rscript

# One-time online setup for offline Hallmark and KEGG analysis in XeniumFlow.
args <- commandArgs(trailingOnly = TRUE)
overwrite <- "--overwrite" %in% args
cache_arg <- grep("^--cache-dir=", args, value = TRUE)
cache_dir <- if (length(cache_arg)) sub("^--cache-dir=", "", cache_arg[[1L]]) else NULL

app_dir <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(), value = TRUE)[1L])), ".."), mustWork = TRUE)
`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x
source(file.path(app_dir, "R", "enrichment.R"), local = FALSE)

if (!requireNamespace("msigdbr", quietly = TRUE))
  stop("Install package 'msigdbr' before building the offline enrichment cache.")

fetch_sets <- function(species_name, collection, subcollection = NULL) {
  f <- msigdbr::msigdbr
  formal_names <- names(formals(f))
  call <- list(species = species_name)
  if ("collection" %in% formal_names) {
    call$collection <- collection
    if (!is.null(subcollection)) call$subcollection <- subcollection
  } else {
    call$category <- collection
    if (!is.null(subcollection)) call$subcategory <- subcollection
  }
  do.call(f, call)
}

species_map <- c(human = "Homo sapiens", mouse = "Mus musculus")
for (species_key in names(species_map)) {
  species_name <- unname(species_map[[species_key]])
  for (collection in c("hallmark", "kegg")) {
    target <- xs_enrichment_cache_path(species_key, collection, cache_dir)
    if (file.exists(target) && !overwrite) {
      message("Keeping existing cache ", target)
      next
    }
    message("Fetching ", collection, " gene sets for ", species_key, "...")
    raw <- if (identical(collection, "hallmark"))
      fetch_sets(species_name, "H") else
        fetch_sets(species_name, "C2", "CP:KEGG_LEGACY")
    if (!nrow(raw)) stop("MSigDB returned no ", collection, " rows for ", species_key, ".")
    term_col <- if ("gs_id" %in% names(raw)) "gs_id" else "gs_name"
    name_col <- if ("gs_name" %in% names(raw)) "gs_name" else term_col
    gene_col <- if ("gene_symbol" %in% names(raw)) "gene_symbol" else
      stop("The msigdbr result does not contain gene_symbol.")
    term2gene <- unique(data.frame(term = raw[[term_col]], gene = raw[[gene_col]],
                                   stringsAsFactors = FALSE))
    term2name <- unique(data.frame(term = raw[[term_col]], name = raw[[name_col]],
                                   stringsAsFactors = FALSE))
    db_version <- if ("db_version" %in% names(raw))
      paste(unique(raw$db_version), collapse = ",") else as.character(packageVersion("msigdbr"))
    path <- xs_enrichment_write_cache(
      term2gene, term2name, species = species_key, collection = collection,
      database_version = db_version, cache_dir = cache_dir, overwrite = overwrite,
      provenance = list(
        source = "msigdbr", msigdbr_version = as.character(packageVersion("msigdbr")),
        source_species = "Homo sapiens", requested_species = species_name,
        ortholog_mapping = identical(species_key, "mouse"),
        subcollection = if (identical(collection, "kegg")) "CP:KEGG_LEGACY" else "H"
      )
    )
    message("Saved ", path)
  }
}

message("XeniumFlow offline enrichment cache is ready.")
