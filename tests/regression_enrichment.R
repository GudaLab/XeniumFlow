#!/usr/bin/env Rscript
# Local synthetic fixtures only: this regression test performs no network I/O.
source("global.R")

expect_error_like <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
    stop("Expected error matching '", pattern, "', got: ", msg)
}

tmp <- tempfile("xsdavis_enrichment_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

message("[1/7] Offline cache schema, aliases, provenance, and missing-cache message")
stopifnot(
  identical(xs_enrichment_species("Homo sapiens"), "human"),
  identical(xs_enrichment_species("Mus musculus"), "mouse"),
  identical(xs_enrichment_ontology("MP"), "MF"),
  identical(xs_enrichment_ontology("All (BP + MF + CC)"), "ALL"),
  identical(xs_enrichment_collection("KEGG_LEGACY"), "kegg")
)
expect_error_like(xs_enrichment_load_cache("human", "hallmark", tmp),
                  "offline.*cache is missing.*cache_enrichment_gene_sets")

genes <- paste0("Gene", seq_len(90))
term2gene <- rbind(
  data.frame(term = "SET_A", gene = genes[1:15]),
  data.frame(term = "SET_A_SHARED", gene = genes[c(1:10, 16:20)]),
  data.frame(term = "SET_B", gene = genes[21:35]),
  data.frame(term = "SET_B_SHARED", gene = genes[c(16:30)]),
  data.frame(term = "SET_C", gene = genes[41:55]),
  data.frame(term = "SET_BACKGROUND", gene = genes[61:80])
)
term2name <- data.frame(
  term = unique(term2gene$term),
  name = paste("Synthetic", unique(term2gene$term)),
  stringsAsFactors = FALSE
)
for (species in c("human", "mouse")) {
  for (collection in c("hallmark", "kegg")) {
    xs_enrichment_write_cache(
      term2gene, term2name, species, collection,
      database_version = "fixture-1", retrieved_at = as.POSIXct("2026-01-02", tz = "UTC"),
      provenance = list(source = "synthetic offline regression fixture"),
      cache_dir = tmp
    )
  }
}
cache <- xs_enrichment_load_cache("human", "hallmark", tmp)
stopifnot(
  identical(cache$schema_version, 1L), identical(cache$species, "human"),
  identical(cache$collection, "hallmark"), nrow(cache$term2gene) == nrow(term2gene),
  identical(cache$database_version, "fixture-1"), file.exists(cache$path)
)
expect_error_like(
  xs_enrichment_write_cache(term2gene, term2name, "human", "hallmark", cache_dir = tmp),
  "already exists"
)

message("[2/7] Sparse synthetic Seurat object and multi-identity one-versus-rest DE")
set.seed(2201)
groups <- rep(c("A", "B", "C"), each = 36)
cells <- paste0("cell_", seq_along(groups))
mu <- matrix(1.5, nrow = length(genes), ncol = length(cells),
             dimnames = list(genes, cells))
mu[1:15, groups == "A"] <- 12
mu[21:35, groups == "B"] <- 12
mu[41:55, groups == "C"] <- 12
counts <- matrix(stats::rpois(length(mu), lambda = mu), nrow = nrow(mu),
                 dimnames = dimnames(mu))
metadata <- data.frame(
  seurat_clusters = factor(groups),
  xs_cell_type = factor(paste0("Type_", groups)),
  sample = rep(c("Control_1", "Treatment_1", "Treatment_2"), each = 36),
  condition = rep(c("Control", "Treatment", "Treatment"), each = 36),
  row.names = cells
)
obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE),
                                  assay = "Xenium", meta.data = metadata)
progress_values <- numeric()
de <- xs_enrichment_differential(
  obj, "seurat_clusters", c("A", "B"),
  progress = function(frac, label) progress_values <<- c(progress_values, frac)
)
stopifnot(
  identical(names(de), c("A", "B")), nrow(de$A) == length(genes),
  all(c("gene", "avg_log2FC", "identity", "contrast") %in% names(de$A)),
  de$A$avg_log2FC[match("Gene1", de$A$gene)] > 0,
  de$B$avg_log2FC[match("Gene21", de$B$gene)] > 0,
  all(diff(progress_values) >= 0), tail(progress_values, 1) == 1,
  inherits(SeuratObject::LayerData(obj, assay = "Xenium", layer = "counts"), "sparseMatrix")
)
expect_error_like(xs_enrichment_differential(obj, "missing", "A"), "not available")
expect_error_like(xs_enrichment_differential(obj, "seurat_clusters", "missing"), "absent")

message("[3/7] Separate multi-identity KEGG ORA with a combined table")
ora_progress <- numeric()
kegg <- suppressWarnings(xs_enrichment_run(
  obj, identities = c("A", "B"), identity_source = "seurat_clusters",
  analysis = "kegg_ora", species = "human", cache_dir = tmp,
  padj_cutoff = 1, top_n = 18, min_gs_size = 2, max_gs_size = 50,
  pvalue_cutoff = 1, warn_targeted_panel = FALSE,
  progress = function(frac, label) ora_progress <<- c(ora_progress, frac)
))
stopifnot(
  inherits(kegg, "xs_enrichment_result"), identical(kegg$analysis, "KEGG_ORA"),
  all(c("A", "B") %in% names(kegg$results)),
  all(vapply(kegg$results[c("A", "B")], function(x) inherits(x, "enrichResult"), logical(1))),
  all(c("A", "B") %in% unique(kegg$table$identity)),
  all(c("identity", "identity_source", "analysis", "species", "library", "ID") %in%
        names(kegg$table)),
  identical(kegg$provenance$cache$database_version, "fixture-1"),
  kegg$provenance$cache_coverage$eligible_gene_sets >= 4,
  all(diff(ora_progress) >= 0), tail(ora_progress, 1) == 1
)

message("[4/7] Hallmark GSEA uses every tested gene and the same offline cache")
gsea <- suppressWarnings(xs_enrichment_run(
  obj, identities = c("A", "B"), identity_source = "seurat_clusters",
  analysis = "gsea", collection = "hallmark", species = "human", cache_dir = tmp,
  min_gs_size = 2, max_gs_size = 50, pvalue_cutoff = 1,
  warn_targeted_panel = FALSE, seed = 772L
))
stopifnot(
  identical(gsea$analysis, "GSEA"),
  all(vapply(gsea$results[c("A", "B")], function(x) inherits(x, "gseaResult"), logical(1))),
  all(vapply(gsea$rankings[c("A", "B")], length, integer(1)) == length(genes)),
  all(c("NES", "core_enrichment") %in% names(gsea$table)),
  identical(gsea$provenance$parameters$rank_metric, "avg_log2FC")
)

message("[5/7] GO BP/MF/CC/ALL use only the local human and mouse OrgDb packages")
stopifnot(inherits(xs_enrichment_orgdb("human"), "OrgDb"),
          inherits(xs_enrichment_orgdb("mouse"), "OrgDb"))
go_universe <- c(
  "TP53", "BRCA1", "BRCA2", "ATM", "ATR", "CHEK1", "CHEK2", "RAD51",
  "RAD50", "MRE11", "EGFR", "KRAS", "NRAS", "BRAF", "MAPK1", "MAPK3",
  "AKT1", "MTOR", "PIK3CA", "PTEN", "CDK1", "CDK2", "CCNA2", "CCNB1",
  "CCND1", "RB1", "E2F1", "MYC", "JUN", "FOS"
)
go_native <- suppressMessages(xs_enrichment_go_ora(
  go_universe[1:10], go_universe, "human", "ALL",
  min_gs_size = 1, max_gs_size = 500, pvalue_cutoff = 1
))
stopifnot(inherits(go_native, "enrichResult"))

message("[6/7] Dot, bar, lollipop, network, cnet, box, ridge, and running plots")
for (style in c("dot", "bar", "lollipop")) {
  plot <- xs_enrichment_plot(kegg, style, max_terms = 4)
  stopifnot(inherits(plot, "ggplot"), nrow(ggplot2::ggplot_build(plot)$data[[1L]]) > 0)
}
box_plot <- xs_enrichment_plot(kegg, "box", identity = "A", obj = obj, max_terms = 3)
stopifnot(inherits(box_plot, "ggplot"))
cnet <- suppressWarnings(xs_enrichment_plot(kegg, "cnet", identity = "A", max_terms = 3))
network <- suppressWarnings(xs_enrichment_plot(kegg, "network", identity = "A", max_terms = 3))
stopifnot(inherits(cnet, "ggplot"), inherits(network, "ggplot"))
ridge <- suppressWarnings(xs_enrichment_plot(gsea, "ridge", identity = "A", max_terms = 3))
running <- suppressWarnings(xs_enrichment_plot(gsea, "running", identity = "A", max_terms = 3))
message("GSEA running-plot classes: ", paste(class(running), collapse = ", "))
stopifnot(inherits(ridge, "ggplot"), !is.null(running))
export_plots <- list(dot = xs_enrichment_plot(kegg, "dot", max_terms = 4),
                     network = network, cnet = cnet, box = box_plot,
                     ridge = ridge, running = running)
for (plot_name in names(export_plots)) {
  message("Export enrichment plot: ", plot_name)
  entry <- export_plots[[plot_name]]
  target <- tempfile(fileext = ".jpg")
  xs_save_plot(entry, target, "jpg", 5, 4, 72)
  stopifnot(file.exists(target), file.info(target)$size > 0)
  unlink(target)
}
expect_error_like(xs_enrichment_plot(kegg, "ridge", identity = "A"), "only for GSEA")
expect_error_like(xs_enrichment_plot(kegg, "running", identity = "A"), "only for GSEA")

message("[7/7] Empty identity-specific outcomes remain auditable instead of hiding failures")
empty <- suppressWarnings(xs_enrichment_run(
  obj, identities = "A", identity_source = "seurat_clusters",
  analysis = "kegg_ora", species = "human", cache_dir = tmp,
  padj_cutoff = 0, top_n = 1, min_gs_size = 2, pvalue_cutoff = 0.05,
  warn_targeted_panel = FALSE
))
stopifnot(!nrow(empty$table), identical(names(empty$errors), "A"),
          grepl("No significant positive markers", empty$errors[["A"]]),
          identical(empty$provenance$errors, empty$errors))

message("Enrichment regression checks passed")
