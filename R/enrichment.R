# XeniumFlow multi-identity functional enrichment -------------------------------
#
# This module deliberately keeps gene-set acquisition out of the Shiny runtime.
# Hallmark and KEGG inputs are explicit, versioned RDS caches; GO uses a locally
# installed organism package.  All differential-expression work is performed
# on sparse Seurat assay layers and plotting never mutates the analysis object.

xs_enrichment_species <- function(species) {
  if (length(species) != 1L || is.na(species))
    stop("Choose one organism: human or mouse.")
  key <- tolower(trimws(as.character(species)))
  human <- c("human", "homo sapiens", "homo_sapiens", "hs", "hsa")
  mouse <- c("mouse", "mus musculus", "mus_musculus", "mm", "mmu")
  if (key %in% human) return("human")
  if (key %in% mouse) return("mouse")
  stop("Unsupported organism '", species, "'. XeniumFlow enrichment supports human and mouse.")
}

# MSigDB collections read from versioned offline caches (data/enrichment_cache
# or the R user cache folder); a missing cache is built once from msigdbr.
XS_MSIGDB_COLLECTIONS <- c("hallmark", "kegg", "reactome", "wikipathways")
XS_MSIGDB_SOURCE <- list(
  hallmark = list(collection = "H", subcollection = NULL),
  kegg = list(collection = "C2", subcollection = c("CP:KEGG_LEGACY", "CP:KEGG")),
  reactome = list(collection = "C2", subcollection = "CP:REACTOME"),
  wikipathways = list(collection = "C2", subcollection = "CP:WIKIPATHWAYS"))
XS_PATHWAY_DATABASES <- c("KEGG" = "kegg", "Reactome" = "reactome",
                          "WikiPathways" = "wikipathways", "Hallmark" = "hallmark")
XS_PATHWAY_LABEL <- stats::setNames(names(XS_PATHWAY_DATABASES), XS_PATHWAY_DATABASES)

xs_enrichment_collection <- function(collection, allowed = c("go", XS_MSIGDB_COLLECTIONS)) {
  if (length(collection) != 1L || is.na(collection))
    stop("Choose one gene-set collection.")
  key <- gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(collection))))
  aliases <- c(
    h = "hallmark", hallmark = "hallmark", hallmarks = "hallmark",
    go = "go", gene_ontology = "go",
    kegg = "kegg", kegg_legacy = "kegg", pathway = "kegg",
    reactome = "reactome", wikipathways = "wikipathways", wikipathway = "wikipathways", wp = "wikipathways"
  )
  out <- unname(aliases[key])
  if (!length(out) || is.na(out) || !out %in% allowed)
    stop("Unsupported collection '", collection, "'. Choose ", paste(allowed, collapse = ", "), ".")
  out
}

xs_enrichment_ontology <- function(ontology) {
  if (length(ontology) != 1L || is.na(ontology))
    stop("Choose one GO ontology.")
  key <- toupper(trimws(as.character(ontology)))
  aliases <- c(
    "BIOLOGICAL PROCESS" = "BP", BP = "BP",
    "MOLECULAR FUNCTION" = "MF", MF = "MF", MP = "MF",
    "CELLULAR COMPONENT" = "CC", CC = "CC",
    "ALL" = "ALL", "ALL (BP + MF + CC)" = "ALL"
  )
  out <- unname(aliases[key])
  if (!length(out) || is.na(out))
    stop("Unsupported GO ontology '", ontology, "'. Choose BP, MF, CC, or ALL.")
  out
}

xs_enrichment_cache_dir <- function(cache_dir = NULL) {
  if (is.null(cache_dir) || !length(cache_dir)) {
    configured <- Sys.getenv("XS_DAVIS_CACHE_DIR", unset = "")
    cache_dir <- if (nzchar(configured)) configured else
      file.path(XS_APP_DIR, "data", "enrichment_cache")
  }
  if (length(cache_dir) != 1L || is.na(cache_dir) ||
      !nzchar(trimws(as.character(cache_dir))))
    stop("Enrichment cache directory must be one non-empty path.")
  path.expand(as.character(cache_dir)[1L])
}

xs_enrichment_cache_path <- function(species, collection, cache_dir = NULL) {
  species <- xs_enrichment_species(species)
  collection <- xs_enrichment_collection(collection, XS_MSIGDB_COLLECTIONS)
  file.path(xs_enrichment_cache_dir(cache_dir),
            paste0("msigdb_", species, "_", collection, ".rds"))
}

xs_enrichment_normalize_term_tables <- function(term2gene, term2name = NULL) {
  if (!is.data.frame(term2gene) || ncol(term2gene) < 2L)
    stop("TERM2GENE must be a data frame with term and gene columns.")
  aliases <- list(
    term = c("term", "term_id", "gs_id", "gs_name", "pathway", "ID"),
    gene = c("gene", "gene_symbol", "symbol", "target", "GENE")
  )
  pick <- function(nms, candidates) {
    hit <- candidates[candidates %in% nms]
    if (length(hit)) hit[[1L]] else NA_character_
  }
  term_col <- pick(names(term2gene), aliases$term)
  gene_col <- pick(names(term2gene), aliases$gene)
  if (is.na(term_col) || is.na(gene_col)) {
    term_col <- names(term2gene)[1L]
    gene_col <- names(term2gene)[2L]
  }
  t2g <- data.frame(
    term = trimws(as.character(term2gene[[term_col]])),
    gene = trimws(as.character(term2gene[[gene_col]])),
    stringsAsFactors = FALSE
  )
  t2g <- unique(t2g[!is.na(t2g$term) & !is.na(t2g$gene) &
                            nzchar(t2g$term) & nzchar(t2g$gene), , drop = FALSE])
  if (!nrow(t2g)) stop("TERM2GENE contains no valid term-to-gene mappings.")

  if (is.null(term2name)) {
    t2n <- data.frame(term = unique(t2g$term), name = unique(t2g$term),
                      stringsAsFactors = FALSE)
  } else {
    if (!is.data.frame(term2name) || ncol(term2name) < 2L)
      stop("TERM2NAME must be a data frame with term and name columns.")
    term_col <- pick(names(term2name), c("term", "term_id", "gs_id", "gs_name", "ID"))
    name_col <- pick(names(term2name), c("name", "term_name", "gs_description",
                                         "description", "Description"))
    if (is.na(term_col) || is.na(name_col)) {
      term_col <- names(term2name)[1L]
      name_col <- names(term2name)[2L]
    }
    t2n <- data.frame(
      term = trimws(as.character(term2name[[term_col]])),
      name = trimws(as.character(term2name[[name_col]])),
      stringsAsFactors = FALSE
    )
    t2n <- unique(t2n[!is.na(t2n$term) & !is.na(t2n$name) &
                            nzchar(t2n$term) & nzchar(t2n$name), , drop = FALSE])
    t2n <- t2n[!duplicated(t2n$term), , drop = FALSE]
    missing_names <- setdiff(unique(t2g$term), t2n$term)
    if (length(missing_names))
      t2n <- rbind(t2n, data.frame(term = missing_names, name = missing_names,
                                   stringsAsFactors = FALSE))
  }
  list(term2gene = t2g, term2name = t2n)
}

xs_enrichment_write_cache <- function(term2gene, term2name = NULL,
                                      species = "human", collection = "hallmark",
                                      database_version = NA_character_,
                                      retrieved_at = Sys.time(), provenance = list(),
                                      cache_dir = NULL, overwrite = FALSE) {
  species <- xs_enrichment_species(species)
  collection <- xs_enrichment_collection(collection, XS_MSIGDB_COLLECTIONS)
  tables <- xs_enrichment_normalize_term_tables(term2gene, term2name)
  path <- xs_enrichment_cache_path(species, collection, cache_dir)
  if (file.exists(path) && !isTRUE(overwrite))
    stop("Enrichment cache already exists at ", path, ". Set overwrite=TRUE to replace it.")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(dirname(path))) stop("Could not create enrichment cache directory: ", dirname(path))
  payload <- list(
    schema_version = 1L,
    species = species,
    collection = collection,
    database = "MSigDB",
    database_version = as.character(database_version)[1L],
    retrieved_at = format(as.POSIXct(retrieved_at), tz = "UTC", usetz = TRUE),
    term2gene = tables$term2gene,
    term2name = tables$term2name,
    provenance = provenance
  )
  temporary <- tempfile("xsdavis_enrichment_", tmpdir = dirname(path), fileext = ".rds")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(payload, temporary, version = 3)
  if (!file.rename(temporary, path))
    stop("Could not atomically install the enrichment cache at ", path, ".")
  invisible(path)
}

xs_enrichment_load_cache <- function(species = "human", collection = "hallmark",
                                     cache_dir = NULL) {
  species <- xs_enrichment_species(species)
  collection <- xs_enrichment_collection(collection, XS_MSIGDB_COLLECTIONS)
  path <- xs_enrichment_cache_path(species, collection, cache_dir)
  if (!file.exists(path) && is.null(cache_dir)) {
    # Second location: the R user cache folder, where a missing collection is
    # built once from the locally installed msigdbr package.
    user_dir <- tryCatch(tools::R_user_dir("XS-DAVis", which = "cache"), error = function(e) tempdir())
    user_path <- xs_enrichment_cache_path(species, collection, user_dir)
    if (!file.exists(user_path)) try(xs_enrichment_build_cache(species, collection, user_dir), silent = TRUE)
    if (file.exists(user_path)) path <- user_path
  }
  if (!file.exists(path)) {
    stop(
      "Offline ", toupper(collection), " gene-set cache is missing at ", path,
      ". Run 'Rscript scripts/cache_enrichment_gene_sets.R' once with internet access ",
      "as the same account that runs XeniumFlow, or set XS_DAVIS_CACHE_DIR to a prepared cache."
    )
  }
  payload <- tryCatch(readRDS(path), error = function(e)
    stop("Cannot read enrichment cache ", path, ": ", conditionMessage(e)))
  if (!is.list(payload) || !identical(as.integer(payload$schema_version), 1L))
    stop("Unsupported or malformed enrichment cache schema at ", path, ". Rebuild the cache.")
  if (!identical(xs_enrichment_species(payload$species), species) ||
      !identical(xs_enrichment_collection(payload$collection,
                                          XS_MSIGDB_COLLECTIONS), collection))
    stop("Enrichment cache metadata does not match the requested species and collection: ", path)
  tables <- xs_enrichment_normalize_term_tables(payload$term2gene, payload$term2name)
  payload$term2gene <- tables$term2gene
  payload$term2name <- tables$term2name
  payload$path <- path
  payload
}

# Builds a missing MSigDB cache from msigdbr (Hallmark, KEGG, Reactome,
# WikiPathways; human gene symbols, or mouse orthologs).
xs_enrichment_build_cache <- function(species, collection, cache_dir) {
  xs_enrichment_require("msigdbr", "Building the gene-set cache")
  species <- xs_enrichment_species(species)
  collection <- xs_enrichment_collection(collection, XS_MSIGDB_COLLECTIONS)
  src <- XS_MSIGDB_SOURCE[[collection]]
  sp <- if (identical(species, "mouse")) "Mus musculus" else "Homo sapiens"
  fetch <- function(sub) {
    out <- tryCatch(if (is.null(sub)) msigdbr::msigdbr(species = sp, collection = src$collection) else
      msigdbr::msigdbr(species = sp, collection = src$collection, subcollection = sub), error = function(e) NULL)
    if (is.null(out)) out <- tryCatch(if (is.null(sub)) msigdbr::msigdbr(species = sp, category = src$collection) else
      msigdbr::msigdbr(species = sp, category = src$collection, subcategory = sub), error = function(e) NULL)
    out
  }
  tab <- NULL
  for (sub in (src$subcollection %||% list(NULL))) { tab <- fetch(sub); if (!is.null(tab) && nrow(tab)) break }
  if (is.null(tab) || !nrow(tab)) stop("msigdbr returned no ", collection, " gene sets for ", species, ".")
  xs_enrichment_write_cache(
    term2gene = data.frame(term = tab$gs_name, gene = tab$gene_symbol),
    term2name = data.frame(term = tab$gs_name, name = gsub("_", " ", sub("^[A-Z]+_", "", tab$gs_name))),
    species = species, collection = collection,
    database_version = as.character(utils::packageVersion("msigdbr")),
    provenance = list(source = "msigdbr", built_by = "XeniumFlow"), cache_dir = cache_dir, overwrite = TRUE)
}

xs_enrichment_orgdb <- function(species) {
  species <- xs_enrichment_species(species)
  package <- if (identical(species, "mouse")) "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace(package, quietly = TRUE))
    stop("GO analysis for ", species, " requires the local Bioconductor package ",
         package, ". Run the XeniumFlow package installer before starting the app.")
  getExportedValue(package, package)
}

xs_enrichment_require <- function(package, purpose = "enrichment") {
  if (!requireNamespace(package, quietly = TRUE))
    stop(purpose, " requires the R package ", package,
         ". Run the XeniumFlow package installer before starting the app.")
  invisible(TRUE)
}

xs_enrichment_assay <- function(obj, assay = NULL) {
  if (is.null(assay) || !length(assay))
    assay <- if ("Xenium" %in% names(obj@assays)) "Xenium" else Seurat::DefaultAssay(obj)
  if (length(assay) != 1L || is.na(assay) || !nzchar(assay))
    stop("Assay must be one non-empty name.")
  if (!assay %in% names(obj@assays)) stop("Assay '", assay, "' is not available.")
  assay
}

xs_enrichment_identity_levels <- function(obj, identity_source, identities = NULL) {
  md <- obj[[]]
  if (length(identity_source) != 1L || is.na(identity_source) ||
      !identity_source %in% names(md))
    stop("Identity source '", identity_source, "' is not available in cell metadata.")
  raw <- as.character(md[[identity_source]])
  available <- if (is.factor(md[[identity_source]])) levels(droplevels(md[[identity_source]])) else
    unique(raw[!is.na(raw) & nzchar(raw)])
  available <- as.character(available[!is.na(available) & nzchar(available)])
  if (!length(available)) stop("The selected identity source has no non-empty labels.")
  if (is.null(identities) || !length(identities)) identities <- available
  identities <- unique(trimws(as.character(identities)))
  identities <- identities[!is.na(identities) & nzchar(identities)]
  missing <- setdiff(identities, available)
  if (length(missing))
    stop("Selected identities are absent from '", identity_source, "': ",
         paste(missing, collapse = ", "), ".")
  if (!length(identities)) stop("Select at least one identity for enrichment.")
  identities
}

xs_enrichment_differential <- function(obj, identity_source = "seurat_clusters",
                                       identities = NULL, assay = NULL,
                                       min_pct = 0, max_cells_per_ident = Inf,
                                       seed = 1234L, progress = NULL) {
  xs_enrichment_require("Seurat", "Differential expression")
  if (!inherits(obj, "Seurat")) stop("Enrichment requires a Seurat object.")
  identities <- xs_enrichment_identity_levels(obj, identity_source, identities)
  assay <- xs_enrichment_assay(obj, assay)
  min_pct <- as.numeric(min_pct)[1L]
  if (!is.finite(min_pct) || min_pct < 0 || min_pct > 1)
    stop("Differential-expression minimum detection fraction must be between zero and one.")
  if (length(max_cells_per_ident) != 1L || is.na(max_cells_per_ident) ||
      max_cells_per_ident < 3)
    stop("Maximum cells per identity must be at least three or Inf.")
  seed <- as.integer(seed)[1L]
  if (is.na(seed)) stop("Random seed must be an integer.")
  report <- function(frac, label) if (is.function(progress)) progress(frac, label)

  work <- obj
  Seurat::DefaultAssay(work) <- assay
  report(0, paste("Normalize", assay, "expression if needed"))
  work <- xs_ensure_normalized(work)
  labels <- as.character(work[[identity_source, drop = TRUE]])
  labels[is.na(labels) | !nzchar(labels)] <- NA_character_
  Seurat::Idents(work) <- factor(labels)
  counts <- table(labels, useNA = "no")
  out <- stats::setNames(vector("list", length(identities)), identities)
  for (i in seq_along(identities)) {
    identity <- identities[[i]]
    in_group <- sum(labels == identity, na.rm = TRUE)
    out_group <- sum(!is.na(labels) & labels != identity)
    if (in_group < 3L || out_group < 3L)
      stop("Identity '", identity, "' needs at least three cells in the identity and three in the remainder.")
    report(0.10 + 0.85 * (i - 1) / length(identities),
           paste("Test", identity, "versus all remaining cells"))
    tab <- Seurat::FindMarkers(
      work, ident.1 = identity, ident.2 = NULL, assay = assay,
      only.pos = FALSE, min.pct = min_pct, logfc.threshold = 0,
      test.use = "wilcox", max.cells.per.ident = max_cells_per_ident,
      random.seed = seed + i - 1L, return.thresh = Inf,
      densify = FALSE, verbose = FALSE
    )
    tab$gene <- rownames(tab)
    rownames(tab) <- NULL
    if (!"avg_log2FC" %in% names(tab) && "avg_logFC" %in% names(tab))
      names(tab)[names(tab) == "avg_logFC"] <- "avg_log2FC"
    if (!"avg_log2FC" %in% names(tab))
      stop("Seurat did not return an average log-fold-change column for identity '", identity, "'.")
    tab$identity <- identity
    tab$contrast <- paste(identity, "vs Rest")
    tab <- tab[order(tab$p_val_adj, -tab$avg_log2FC, tab$gene), , drop = FALSE]
    out[[identity]] <- tab
  }
  report(1, "Differential-expression rankings complete")
  attr(out, "identity_counts") <- counts
  attr(out, "assay") <- assay
  out
}

xs_enrichment_rank_vector <- function(de_table) {
  required <- c("gene", "avg_log2FC")
  if (!is.data.frame(de_table) || !all(required %in% names(de_table)))
    stop("A differential-expression table with gene and avg_log2FC is required for GSEA.")
  keep <- !is.na(de_table$gene) & nzchar(as.character(de_table$gene)) &
    is.finite(de_table$avg_log2FC)
  ranked <- de_table[keep, required, drop = FALSE]
  ranked <- ranked[!duplicated(ranked$gene), , drop = FALSE]
  ranked <- ranked[order(-ranked$avg_log2FC, ranked$gene), , drop = FALSE]
  values <- as.numeric(ranked$avg_log2FC)
  names(values) <- as.character(ranked$gene)
  if (length(values) < 3L || length(unique(values)) < 2L)
    stop("GSEA requires at least three genes with nonconstant finite fold changes.")
  values
}

# All significant positive markers of the cluster (top_n = 0, the default) or
# the top_n of them by adjusted P value
xs_enrichment_positive_markers <- function(de_table, padj_cutoff = 0.05,
                                           top_n = 0L) {
  if (!is.data.frame(de_table) ||
      !all(c("gene", "avg_log2FC", "p_val_adj") %in% names(de_table)))
    stop("Marker selection requires gene, avg_log2FC, and p_val_adj columns.")
  padj_cutoff <- as.numeric(padj_cutoff)[1L]
  top_n <- as.integer(top_n)[1L]
  if (!is.finite(padj_cutoff) || padj_cutoff < 0 || padj_cutoff > 1)
    stop("Adjusted-P cutoff must be between zero and one.")
  if (is.na(top_n) || top_n < 1L) top_n <- .Machine$integer.max
  z <- de_table[is.finite(de_table$avg_log2FC) & de_table$avg_log2FC > 0 &
                    is.finite(de_table$p_val_adj) & de_table$p_val_adj <= padj_cutoff,
                  , drop = FALSE]
  z <- z[order(z$p_val_adj, -z$avg_log2FC, z$gene), , drop = FALSE]
  unique(head(as.character(z$gene), top_n))
}

xs_enrichment_go_ora <- function(genes, universe, species = "human", ontology = "BP",
                                 min_gs_size = 3L, max_gs_size = 500L,
                                 pvalue_cutoff = 0.05) {
  xs_enrichment_require("clusterProfiler", "GO enrichment")
  species <- xs_enrichment_species(species)
  ontology <- xs_enrichment_ontology(ontology)
  universe <- unique(as.character(universe))
  genes <- intersect(unique(as.character(genes)), universe)
  if (!length(universe)) stop("GO enrichment requires the measured gene panel as its universe.")
  if (!length(genes)) stop("No selected positive markers overlap the measured gene panel.")
  clusterProfiler::enrichGO(
    gene = genes, OrgDb = xs_enrichment_orgdb(species), keyType = "SYMBOL",
    ont = ontology, universe = universe, pvalueCutoff = pvalue_cutoff,
    pAdjustMethod = "BH", qvalueCutoff = 1, minGSSize = as.integer(min_gs_size),
    maxGSSize = as.integer(max_gs_size), readable = FALSE,
    pool = identical(ontology, "ALL")
  )
}

xs_enrichment_cached_ora <- function(genes, universe, cache,
                                     min_gs_size = 3L, max_gs_size = 500L,
                                     pvalue_cutoff = 0.05) {
  xs_enrichment_require("clusterProfiler", "Cached pathway enrichment")
  universe <- unique(as.character(universe))
  genes <- intersect(unique(as.character(genes)), universe)
  if (!length(genes)) stop("No selected positive markers overlap the measured gene panel.")
  clusterProfiler::enricher(
    gene = genes, universe = universe, pvalueCutoff = pvalue_cutoff,
    pAdjustMethod = "BH", qvalueCutoff = 1,
    minGSSize = as.integer(min_gs_size), maxGSSize = as.integer(max_gs_size),
    TERM2GENE = cache$term2gene, TERM2NAME = cache$term2name
  )
}

xs_enrichment_gsea_one <- function(ranking, collection = "hallmark", species = "human",
                                   ontology = "BP", cache = NULL,
                                   min_gs_size = 3L, max_gs_size = 500L,
                                   pvalue_cutoff = 0.05, seed = 1234L) {
  xs_enrichment_require("clusterProfiler", "GSEA")
  collection <- xs_enrichment_collection(collection)
  species <- xs_enrichment_species(species)
  ranking <- sort(ranking[is.finite(ranking)], decreasing = TRUE)
  set.seed(as.integer(seed))
  if (identical(collection, "go")) {
    fun <- getExportedValue("clusterProfiler", "gseGO")
    args <- list(
      geneList = ranking, ont = xs_enrichment_ontology(ontology),
      OrgDb = xs_enrichment_orgdb(species), keyType = "SYMBOL",
      minGSSize = as.integer(min_gs_size), maxGSSize = as.integer(max_gs_size),
      pvalueCutoff = pvalue_cutoff, pAdjustMethod = "BH", verbose = FALSE,
      seed = TRUE
    )
    if ("method" %in% names(formals(fun))) args$method <- "multilevel" else args$by <- "fgsea"
    do.call(fun, args)
  } else {
    if (is.null(cache)) stop("Cached ", collection, " gene sets are required for offline GSEA.")
    fun <- getExportedValue("clusterProfiler", "GSEA")
    args <- list(
      geneList = ranking, minGSSize = as.integer(min_gs_size),
      maxGSSize = as.integer(max_gs_size), pvalueCutoff = pvalue_cutoff,
      pAdjustMethod = "BH", TERM2GENE = cache$term2gene,
      TERM2NAME = cache$term2name, verbose = FALSE,
      seed = TRUE
    )
    if ("method" %in% names(formals(fun))) args$method <- "multilevel" else args$by <- "fgsea"
    do.call(fun, args)
  }
}

xs_enrichment_native_table <- function(native, identity, identity_source,
                                       analysis, species, library) {
  tab <- as.data.frame(native)
  tab$identity <- rep(identity, nrow(tab))
  tab$identity_source <- rep(identity_source, nrow(tab))
  tab$analysis <- rep(analysis, nrow(tab))
  tab$species <- rep(species, nrow(tab))
  tab$library <- rep(library, nrow(tab))
  first <- c("identity", "identity_source", "analysis", "species", "library")
  tab[, c(first, setdiff(names(tab), first)), drop = FALSE]
}

xs_enrichment_bind_tables <- function(tables) {
  tables <- Filter(function(x) is.data.frame(x) && nrow(x), tables)
  if (!length(tables)) return(data.frame(
    identity = character(), identity_source = character(), analysis = character(),
    species = character(), library = character(), ID = character(),
    Description = character(), stringsAsFactors = FALSE
  ))
  all_names <- unique(unlist(lapply(tables, names), use.names = FALSE))
  tables <- lapply(tables, function(x) {
    for (nm in setdiff(all_names, names(x))) x[[nm]] <- NA
    x[, all_names, drop = FALSE]
  })
  rownames_out <- NULL
  out <- do.call(rbind, tables)
  rownames(out) <- rownames_out
  out
}

xs_enrichment_package_versions <- function(packages) {
  stats::setNames(vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE))
      as.character(utils::packageVersion(package)) else NA_character_
  }, character(1)), packages)
}

xs_enrichment_run <- function(obj, identities, identity_source = "seurat_clusters",
                              analysis = c("go_ora", "gsea", "kegg_ora"),
                              species = "human", ontology = "BP",
                              collection = "hallmark", assay = NULL,
                              pathway_db = "kegg",
                              padj_cutoff = 0.05, top_n = 0L,
                              de_min_pct = 0, max_cells_per_ident = Inf,
                              min_gs_size = 3L, max_gs_size = 500L,
                              pvalue_cutoff = 0.05, seed = 1234L,
                              cache_dir = NULL, warn_targeted_panel = TRUE,
                              progress = NULL, settings = NULL, fdr_cutoff = pvalue_cutoff) {
  if (!is.null(settings)) {
    allowed <- c("padj_cutoff", "pvalue_cutoff", "min_gs_size", "max_gs_size",
      "de_min_pct", "max_cells_per_ident", "seed", "fdr_cutoff")
    if (any(!names(settings) %in% allowed)) stop("Unknown enrichment settings.")
    for (key in names(settings)) assign(key, settings[[key]])
  }
  analysis <- match.arg(analysis)
  species <- xs_enrichment_species(species)
  ontology <- xs_enrichment_ontology(ontology)
  collection <- xs_enrichment_collection(collection)
  pathway_db <- xs_enrichment_collection(pathway_db, XS_MSIGDB_COLLECTIONS)
  assay <- xs_enrichment_assay(obj, assay)
  identities <- xs_enrichment_identity_levels(obj, identity_source, identities)
  min_gs_size <- as.integer(min_gs_size)[1L]
  max_gs_size <- as.integer(max_gs_size)[1L]
  pvalue_cutoff <- as.numeric(pvalue_cutoff)[1L]
  if (is.na(min_gs_size) || min_gs_size < 1L || is.na(max_gs_size) ||
      max_gs_size < min_gs_size)
    stop("Gene-set size limits must be positive integers with maximum at least minimum.")
  if (!is.finite(pvalue_cutoff) || pvalue_cutoff < 0 || pvalue_cutoff > 1)
    stop("Enrichment P-value cutoff must be between zero and one.")
  if (length(fdr_cutoff) != 1L || !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1)
    stop("Enrichment FDR cutoff must be between zero and one.")
  report <- function(frac, label) if (is.function(progress)) progress(frac, label)
  xs_enrichment_require("clusterProfiler")
  cache <- NULL
  if (identical(analysis, "kegg_ora")) {
    report(0.01, paste("Load offline", XS_PATHWAY_LABEL[[pathway_db]], "gene sets"))
    cache <- xs_enrichment_load_cache(species, pathway_db, cache_dir)
  } else if (identical(analysis, "gsea") && !identical(collection, "go")) {
    report(0.01, paste("Load offline", collection, "gene sets"))
    cache <- xs_enrichment_load_cache(species, collection, cache_dir)
  }

  report(0.03, "Prepare one-versus-rest differential expression")
  differential <- xs_enrichment_differential(
    obj, identity_source, identities, assay, de_min_pct, max_cells_per_ident,
    seed, progress = function(frac, label) report(0.04 + 0.40 * frac, label)
  )
  universe <- rownames(obj[[assay]])
  panel_warning <- if (length(universe) < 1000L)
    paste0("This targeted panel contains ", length(universe),
           " measured genes. Enrichment is panel-relative and may be underpowered; ",
           "absence of a term is not evidence of absent biology.") else character()
  if (length(panel_warning) && isTRUE(warn_targeted_panel))
    warning(panel_warning, call. = FALSE)

  results <- stats::setNames(vector("list", length(identities)), identities)
  rankings <- stats::setNames(vector("list", length(identities)), identities)
  marker_genes <- stats::setNames(vector("list", length(identities)), identities)
  errors <- stats::setNames(vector("list", length(identities)), identities)
  tables <- stats::setNames(vector("list", length(identities)), identities)
  analysis_label <- switch(analysis, go_ora = "GO_ORA", gsea = "GSEA",
                           kegg_ora = "PATHWAY_ORA")
  library_label <- switch(analysis,
    go_ora = paste0("GO_", ontology),
    kegg_ora = paste0("MSigDB_", toupper(pathway_db)),
    gsea = if (identical(collection, "go")) paste0("GO_", ontology) else
      paste0("MSigDB_", toupper(collection))
  )
  for (i in seq_along(identities)) {
    identity <- identities[[i]]
    report(0.45 + 0.50 * (i - 1) / length(identities),
           paste("Run", analysis_label, "for", identity))
    native <- tryCatch({
      if (identical(analysis, "gsea")) {
        rankings[[identity]] <- xs_enrichment_rank_vector(differential[[identity]])
        xs_enrichment_gsea_one(
          rankings[[identity]], collection, species, ontology, cache,
          min_gs_size, max_gs_size, 1, seed + i - 1L
        )
      } else {
        marker_genes[[identity]] <- xs_enrichment_positive_markers(
          differential[[identity]], padj_cutoff, top_n
        )
        if (!length(marker_genes[[identity]]))
          stop("No significant positive markers passed the selected adjusted-P cutoff.")
        if (identical(analysis, "go_ora"))
          xs_enrichment_go_ora(marker_genes[[identity]], universe, species, ontology,
                               min_gs_size, max_gs_size, 1)
        else
          xs_enrichment_cached_ora(marker_genes[[identity]], universe, cache,
                                   min_gs_size, max_gs_size, 1)
      }
    }, error = function(e) e)
    if (inherits(native, "error")) {
      errors[[identity]] <- conditionMessage(native)
      next
    }
    # Package versions differ in whether pvalueCutoff also filters adjusted P.
    # Apply explicit, independent cutoffs without recomputing multiple testing.
    if (methods::is(native, "enrichResult") || methods::is(native, "gseaResult")) {
      tab <- native@result
      keep <- is.finite(tab$pvalue) & is.finite(tab$p.adjust) &
        tab$pvalue <= pvalue_cutoff & tab$p.adjust <= fdr_cutoff
      native@result <- tab[keep, , drop = FALSE]
    }
    results[[identity]] <- native
    tables[[identity]] <- xs_enrichment_native_table(
      native, identity, identity_source, analysis_label, species, library_label
    )
  }
  errors <- Filter(Negate(is.null), errors)
  table <- xs_enrichment_bind_tables(tables)
  cache_provenance <- if (is.null(cache)) NULL else
    cache[intersect(c("schema_version", "species", "collection", "database",
                      "database_version", "retrieved_at", "provenance", "path"), names(cache))]
  coverage <- if (is.null(cache)) NULL else {
    measured <- unique(cache$term2gene$gene[cache$term2gene$gene %in% universe])
    sizes <- table(cache$term2gene$term[cache$term2gene$gene %in% universe])
    list(measured_cache_genes = length(measured),
         eligible_gene_sets = sum(sizes >= min_gs_size & sizes <= max_gs_size),
         measured_genes_per_set = unname(summary(as.numeric(sizes))))
  }
  provenance <- list(
    generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
    analysis = analysis_label, species = species, identity_source = identity_source,
    identities = identities, assay = assay, panel_genes = length(universe),
    identity_cell_counts = attr(differential, "identity_counts"),
    ontology = if (analysis == "go_ora" || collection == "go") ontology else NULL,
    collection = if (analysis == "gsea") collection else
      if (analysis == "kegg_ora") pathway_db else "go",
    marker_counts = vapply(marker_genes, length, integer(1)),
    ranked_gene_counts = vapply(rankings, length, integer(1)),
    parameters = list(
      padj_cutoff = padj_cutoff, top_n = as.integer(top_n), de_min_pct = de_min_pct,
      max_cells_per_ident = max_cells_per_ident, min_gs_size = as.integer(min_gs_size),
      max_gs_size = as.integer(max_gs_size), pvalue_cutoff = pvalue_cutoff,
      fdr_cutoff = fdr_cutoff,
      rank_metric = "avg_log2FC", seed = as.integer(seed)
    ),
    targeted_panel_warning = panel_warning,
    cache = cache_provenance, cache_coverage = coverage,
    packages = xs_enrichment_package_versions(c(
      "Seurat", "clusterProfiler", "enrichplot",
      if (species == "mouse") "org.Mm.eg.db" else "org.Hs.eg.db"
    )),
    errors = unlist(errors, use.names = TRUE)
  )
  report(1, paste(analysis_label, "complete"))
  structure(list(
    analysis = analysis_label, species = species, identity_source = identity_source,
    identities = identities, differential = differential, rankings = rankings,
    marker_genes = marker_genes, results = results, table = table,
    errors = unlist(errors, use.names = TRUE), provenance = provenance
  ), class = "xs_enrichment_result")
}

xs_enrichment_plot_style <- function(style) {
  if (length(style) != 1L || is.na(style)) stop("Choose one enrichment plot style.")
  key <- gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(style))))
  aliases <- c(
    dot = "dot", bubble = "dot", dot_bubble = "dot",
    bar = "bar", barplot = "bar", lollipop = "lollipop",
    network = "enrichment_map", enrichment_map = "enrichment_map", emap = "enrichment_map",
    cnet = "cnet", gene_concept = "cnet", gene_concept_network = "cnet",
    box = "expression_box", boxplot = "expression_box",
    expression_box = "expression_box", term_gene_expression_boxplot = "expression_box",
    ridge = "ridge", ridgeplot = "ridge",
    running = "running", running_score = "running", gsea_running = "running",
    cnet_circular = "cnet_circular", circular = "cnet_circular", heat = "heat", heatplot = "heat",
    upset = "upset", upsetplot = "upset", tree = "tree", treeplot = "tree",
    goplot = "goplot", go_hierarchy = "goplot", gsea_table = "gsea_table"
  )
  out <- unname(aliases[key])
  if (!length(out) || is.na(out))
    stop("Unsupported enrichment plot style '", style, "'.")
  out
}

xs_enrichment_top_table <- function(result, max_terms = 10L, identity = NULL) {
  if (!inherits(result, "xs_enrichment_result"))
    stop("Plotting requires a XeniumFlow enrichment result.")
  max_terms <- as.integer(max_terms)[1L]
  if (is.na(max_terms) || max_terms < 1L) stop("Maximum displayed terms must be positive.")
  tab <- result$table
  if (!nrow(tab)) stop("No enriched terms are available to plot.")
  if (!is.null(identity) && length(identity) && nzchar(identity)) {
    if (!identity %in% result$identities) stop("Selected enrichment identity is unavailable.")
    tab <- tab[as.character(tab$identity) == identity, , drop = FALSE]
  }
  if (!nrow(tab)) stop("The selected identity has no enriched terms to plot.")
  pieces <- split(tab, as.character(tab$identity), drop = TRUE)
  pieces <- lapply(pieces, function(z) {
    p <- if ("p.adjust" %in% names(z)) suppressWarnings(as.numeric(z$p.adjust)) else
      if ("pvalue" %in% names(z)) suppressWarnings(as.numeric(z$pvalue)) else rep(1, nrow(z))
    z[order(p, na.last = TRUE), , drop = FALSE][seq_len(min(max_terms, nrow(z))), , drop = FALSE]
  })
  xs_enrichment_bind_tables(pieces)
}

xs_enrichment_native <- function(result, identity = NULL) {
  if (!inherits(result, "xs_enrichment_result"))
    stop("Plotting requires a XeniumFlow enrichment result.")
  available <- names(Filter(function(x) !is.null(x) && nrow(as.data.frame(x)), result$results))
  if (!length(available)) stop("No enriched terms are available for object-specific plotting.")
  if (is.null(identity) || !length(identity) || !nzchar(identity)) identity <- available[[1L]]
  if (!identity %in% available)
    stop("Identity '", identity, "' has no enriched terms to plot.")
  list(identity = identity, object = result$results[[identity]])
}

xs_enrichment_term_choices <- function(result, identity = NULL) {
  selected <- xs_enrichment_native(result, identity)
  tab <- as.data.frame(selected$object)
  choices <- as.character(tab$ID)
  names(choices) <- as.character(tab$Description)
  choices
}

xs_enrichment_term_id <- function(native, term = NULL) {
  tab <- as.data.frame(native)
  if (!nrow(tab)) stop("No enriched terms are available.")
  if (is.null(term) || !length(term) || is.na(term) || !nzchar(term)) return(as.character(tab$ID[[1L]]))
  hit <- which(as.character(tab$ID) == term | as.character(tab$Description) == term)
  if (!length(hit)) stop("Selected enriched term is unavailable: ", term)
  as.character(tab$ID[[hit[[1L]]]])
}

xs_enrichment_expression_boxplot <- function(result, obj, identity = NULL,
                                             term = NULL, assay = NULL) {
  selected <- xs_enrichment_native(result, identity)
  native_table <- as.data.frame(selected$object)
  term_id <- xs_enrichment_term_id(selected$object, term)
  row <- native_table[match(term_id, as.character(native_table$ID)), , drop = FALSE]
  gene_field <- if (identical(result$analysis, "GSEA")) "core_enrichment" else "geneID"
  if (!gene_field %in% names(row) || !nzchar(as.character(row[[gene_field]][1L])))
    stop("The selected term does not contain mapped genes for an expression boxplot.")
  genes <- unique(strsplit(as.character(row[[gene_field]][1L]), "/", fixed = TRUE)[[1L]])
  assay <- xs_enrichment_assay(obj, assay %||% result$provenance$assay)
  work <- obj
  Seurat::DefaultAssay(work) <- assay
  work <- xs_ensure_normalized(work)
  mat <- xs_get_data(work, assay)
  genes <- intersect(genes, rownames(mat))
  if (!length(genes)) stop("No genes from the selected term are measured in this object.")
  md <- work[[]][colnames(mat), , drop = FALSE]
  source <- result$identity_source
  if (!source %in% names(md)) stop("The enrichment identity metadata is no longer available.")
  description <- as.character(row$Description[[1L]])
  # the boxplot the six SpatioProfiler apps share (R/davis_common.R)
  davis_term_boxplot(mat, as.character(md[[source]]), genes,
                     term_label = paste0(description, " (enrichment identity: ", selected$identity, ")"),
                     group_label = source)
}

xs_enrichment_plot <- function(result, style = "dot", identity = NULL,
                               term = NULL, obj = NULL, assay = NULL,
                               max_terms = 10L, seed = 1234L) {
  style <- xs_enrichment_plot_style(style)
  if (identical(style, "expression_box")) {
    if (is.null(obj)) stop("Term-gene expression boxplots require the current Seurat object.")
    return(xs_enrichment_expression_boxplot(result, obj, identity, term, assay))
  }
  gsea <- identical(result$analysis, "GSEA")
  # Every style is drawn by the functions the six SpatioProfiler apps share
  # (R/davis_common.R), so a style looks the same in all of them.
  if (style %in% c("dot", "bar", "lollipop")) {
    tab <- xs_enrichment_top_table(result, max_terms, identity)
    return(davis_enrich_term_plot(tab, style, gsea = gsea, n = max_terms))
  }
  selected <- xs_enrichment_native(result, identity)
  fold_change <- tryCatch(xs_enrichment_rank_vector(result$differential[[selected$identity]]),
                          error = function(e) NULL)
  native_style <- if (identical(style, "enrichment_map")) "emap" else style
  term_id <- if (native_style %in% c("running")) xs_enrichment_term_id(selected$object, term) else term
  set.seed(as.integer(seed))
  davis_enrich_native_plot(selected$object, native_style, n = max_terms, fold_change = fold_change,
                           term = term_id, title = paste(result$analysis, selected$identity, sep = ": "))
}
