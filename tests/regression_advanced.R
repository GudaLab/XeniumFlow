#!/usr/bin/env Rscript
# Synthetic data below are validation fixtures, not biological examples.
source("global.R")
options(xs.jobs.synchronous = TRUE)

local({
expect_error_like <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
    stop("Expected error matching '", pattern, "', got: ", msg)
}
tmp <- tempfile("xsdavis_advanced_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

message("[0/8] Logging/progress helpers are safe before a reactive consumer exists")
startup_state <- shiny::reactiveValues(stages = list(), log_lines = character())
xs_log(startup_state, NULL, "startup regression check")
xs_stage_set(startup_state, "startup", 0.5, "Half complete")
stopifnot(length(shiny::isolate(startup_state$log_lines)) == 1L,
          identical(shiny::isolate(startup_state$stages$startup$state), "running"))

message("[1/8] Replicated pseudobulk DE and raw aggregation")
set.seed(430)
sample_ids <- rep(c("C1", "C2", "C3", "T1", "T2", "T3"), each = 30)
condition <- rep(c("Control", "Treatment"), each = 90)
genes <- paste0("Gene", seq_len(120))
cells <- paste0("cell", seq_along(sample_ids))
mu <- matrix(rep(runif(120, 2, 8), 180), nrow = 120)
mu[1:5, condition == "Treatment"] <- mu[1:5, condition == "Treatment"] * 6
counts <- matrix(rnbinom(length(mu), mu = mu, size = 8), 120,
                 dimnames = list(genes, cells))
md <- data.frame(sample = sample_ids, condition = condition,
                  donor = rep(rep(c("D1", "D2", "D3"), each = 30), 2),
                  center_x = rep(seq_len(30), 6), center_y = 0,
                  row.names = cells)
obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE),
                                  assay = "Xenium", meta.data = md)
fractions <- numeric()
pb <- xs_pseudobulk_de(obj, progress = function(frac, label) {
  fractions <<- c(fractions, frac)
})
stopifnot(nrow(pb$table) >= 100L, all(pb$samples$cells == 30),
          all(pb$samples$retained), nrow(pb$design) == 6L,
          all(diff(fractions) >= 0), tail(fractions, 1) >= 0.95,
          all(pb$table$avg_log2FC[match(genes[1:5], pb$table$gene)] > 1),
          all(pb$table$p_val_adj[match(genes[1:5], pb$table$gene)] < 0.05),
          isTRUE(all.equal(pb$counts$C1, as.numeric(rowSums(counts[, 1:30])))))
xs_save_plot(xs_pseudobulk_pca_plot(pb), file.path(tmp, "replicates.jpg"),
             "jpg", 5, 4, 72)
paired <- xs_pseudobulk_de(obj, block_col = "donor")
stopifnot(ncol(paired$design) == 5L)

message("[2/8] Invalid/under-replicated/confounded designs are rejected")
one_each <- subset(obj, cells = cells[sample_ids %in% c("C1", "T1")])
expect_error_like(xs_pseudobulk_de(one_each), "at least two independent")
expect_error_like(xs_pseudobulk_de(obj, ident_2 = "Treatment"), "different condition")
expect_error_like(xs_pseudobulk_de(obj, min_cells = 31), "at least two independent")
bad <- obj; bad$sample <- rep("same", ncol(bad))
expect_error_like(xs_pseudobulk_de(bad), "map to one condition")
bad <- obj; bad$donor <- bad$condition
expect_error_like(xs_pseudobulk_de(bad, block_col = "donor"), "confounded")
bad <- obj; bad$donor <- bad$sample
expect_error_like(xs_pseudobulk_de(bad, block_col = "donor"), "confounded|residual")
bad <- obj; bad$sample[1] <- NA_character_
expect_error_like(xs_pseudobulk_de(bad), "replicate ID")
expect_error_like(xs_annotate_signatures(obj, list(Unknown = "NotInPanel")), "No signature genes")
annotated <- xs_annotate_signatures(obj, list(A = genes[1:2], B = genes[3:4]))
normalized <- xs_get_data(xs_ensure_normalized(obj))
stopifnot(isTRUE(all.equal(unname(annotated@misc$xs_signature_scores[, "A"]),
                          unname(Matrix::colMeans(normalized[genes[1:2], , drop = FALSE])))))
manual_obj <- obj
manual_obj$seurat_clusters <- factor(rep(c("0", "1"), length.out = ncol(manual_obj)))
manual <- xs_annotate_manual(manual_obj, "0: Astrocyte\n1: Microglia")
stopifnot(setequal(levels(manual$object$xs_cell_type), c("Astrocyte", "Microglia")))
parsed_gpt <- xs_parse_gpt_labels('{"0":"Astrocyte","1":"Microglia"}', c("0", "1"))
stopifnot(identical(unname(parsed_gpt), c("Astrocyte", "Microglia")))

message("[3/8] Sample-specific interaction graphs and permutation reproducibility")
small <- subset(obj, cells = c(cells[1:12], cells[91:102]))
small$label <- rep(c("A", "B", "C", "D"), each = 6)
small$center_x <- rep(c(1:6, 101:106), 2)
small$center_y <- rep(c(0, 0.1), 12)
fractions <- numeric()
ne <- xs_neighborhood_enrichment(small, "label", k = 2, permutations = 39,
  progress = function(frac, label) fractions <<- c(fractions, frac))
again <- xs_neighborhood_enrichment(small, "label", k = 2, permutations = 39)
stopifnot(identical(ne, again), nrow(ne) == 8L,
          all(ne$source[ne$sample == "C1"] %in% c("A", "B")),
          all(ne$target[ne$sample == "T1"] %in% c("C", "D")),
          all(ne$observed_edges[ne$source != ne$target] == 0),
          all(tapply(ne$observed_edges, ne$sample, sum) == 24L),
          all(ne$p_value >= 0 & ne$p_value <= 1, na.rm = TRUE),
          identical(ne$fdr, p.adjust(ne$p_value, "BH")),
          tail(fractions, 1) == 1, all(diff(fractions) >= 0))
single <- xs_neighborhood_enrichment(small, "sample", k = 2, permutations = 19)
stopifnot(all(!single$testable), all(is.na(single$p_value)), all(is.na(single$z_score)))
xs_save_plot(xs_neighborhood_enrichment_plot(ne), file.path(tmp, "interactions.jpg"),
             "jpg", 5, 4, 72)
expect_error_like(xs_neighborhood_enrichment(small, "label", permutations = 0), "19 permutations")

message("[4/8] Unreachable trajectory components remain missing")
trajectory_obj <- small
trajectory_obj$seurat_clusters <- factor(rep(c("root", "other"), each = 12))
emb <- cbind(UMAP_1 = c(seq_len(12), 1000 + seq_len(12)), UMAP_2 = rep(c(0, 0.1), 12))
rownames(emb) <- colnames(trajectory_obj)
trajectory_obj[["umap"]] <- SeuratObject::CreateDimReducObject(
  embeddings = emb, key = "UMAP_", assay = "Xenium")
trajectory_obj <- xs_trajectory(trajectory_obj, "root", k = 2)
stopifnot(all(is.na(trajectory_obj$xs_pseudotime[13:24])),
          all(!trajectory_obj$xs_trajectory_reachable[13:24]),
          all(is.finite(trajectory_obj$xs_pseudotime[1:12])))

# Imported/older Seurat objects may use a reduction key other than UMAP_.
alt_emb <- emb
colnames(alt_emb) <- c("ALT_1", "ALT_2")
trajectory_obj[["umap"]] <- SeuratObject::CreateDimReducObject(
  embeddings = alt_emb, key = "ALT_", assay = "Xenium")
alt_plot <- xs_umap_plot(trajectory_obj)
alt_built <- ggplot2::ggplot_build(alt_plot)
stopifnot(nrow(alt_built$data[[1]]) == ncol(trajectory_obj),
          identical(alt_plot$labels$x, "ALT_1"), identical(alt_plot$labels$y, "ALT_2"))

message("[5/8] GO background and image-transform safeguards")
expect_error_like(xs_enrich_go("TP53"), "background universe")
expect_error_like(xs_enrich_go("TP53", universe = "EGFR"), "overlap")
transform_path <- file.path(tmp, "transform.csv")
rotated <- matrix(c(0, -1, 0, 1, 0, 0, 0, 0, 1), 3, byrow = TRUE)
utils::write.table(rotated, transform_path, sep = ",", row.names = FALSE, col.names = FALSE)
expect_error_like(xs_read_transform(transform_path), "rotat|scal")

message("[6/8] Visitor-count corruption does not reset existing counts")
visitor <- file.path(tmp, "visits.txt")
stopifnot(xs_increment_visitors(visitor) == 1, xs_increment_visitors(visitor) == 2)
writeLines("broken", visitor)
expect_error_like(xs_increment_visitors(visitor), "invalid|corrupt|malformed")
stopifnot(identical(readLines(visitor), "broken"))

message("[7/8] New results export as CSV/JPG with real error diagnostics")
registry <- xs_new_registry()
registry$plots$replicates <- list(page = "Condition", fun = function() xs_pseudobulk_pca_plot(pb))
registry$plots$broken <- list(page = "Test", fun = function() stop("deliberate test error"))
registry$tables$replicate_counts <- list(page = "Condition", fun = function() pb$counts)
registry$tables$interactions <- list(page = "Neighborhoods", fun = function() ne)
archive <- file.path(tmp, "results.zip")
xs_build_bulk_zip(registry, "jpg", 5, 4, 72, archive)
members <- utils::unzip(archive, list = TRUE)$Name
stopifnot(all(c("Condition/replicates.jpg", "Condition/replicate_counts.csv",
               "Neighborhoods/interactions.csv", "SESSION_INFO.txt") %in% members))
utils::unzip(archive, files = "EXPORT_LOG.txt", exdir = tmp)
stopifnot(any(grepl("deliberate test error", readLines(file.path(tmp, "EXPORT_LOG.txt")))))

message("[8/8] Successful Shiny pseudobulk execution, state invalidation and cleanup")
server <- source("server.R", local = TRUE)$value
Sys.setenv(XS_DAVIS_VISITOR_FILE = file.path(tmp, "shiny_visits.txt"))
on.exit(Sys.unsetenv("XS_DAVIS_VISITOR_FILE"), add = TRUE)
state <- new.env()
shiny::testServer(server, {
  state$private_dir <- session_dir
  rv$dataset <- list(object = obj, raw_object = obj, source = "Synthetic test fixture",
                     images = list(), extents = list(), boundaries = NULL, molecules = NULL)
  session$setInputs(condition_method = "pseudobulk", condition_column = "condition",
    condition_1 = "Treatment", condition_2 = "Control", condition_sample_col = "sample",
    condition_block_col = "", condition_min_cells = 20, condition_cluster = "All cells",
    run_condition = 1)
  session$flushReact()
  stopifnot(!is.null(rv$pseudobulk), nrow(rv$condition_de) >= 100,
            identical(shared$stages$condition$state, "complete"),
            nrow(registry$tables$Pseudobulk_samples$fun()) == 6L,
            ncol(registry$tables$Pseudobulk_counts$fun()) == 7L)
  session$setInputs(condition_min_cells = 21)
  session$flushReact()
  stopifnot(is.null(rv$pseudobulk), is.null(rv$condition_de),
            identical(shared$stages$condition$state, "idle"))

  # Same-named generated labels can change without a selectInput event.
  labeled <- rv$dataset$object
  labeled$seurat_clusters <- factor(rep(c("A", "B"), length.out = ncol(labeled)))
  labeled$xs_niche <- labeled$seurat_clusters
  rv$dataset$object <- labeled
  session$setInputs(condition_column = "xs_niche", condition_1 = "B", condition_2 = "A",
                    neighborhood_group = "xs_niche", niche_group = "seurat_clusters",
                    niche_k = 3, niche_n = 2)
  session$flushReact()
  rv$condition_de <- pb$table; rv$neighborhood <- ne
  session$flushReact()
  session$setInputs(run_niches = 1)
  session$flushReact()
  stopifnot(identical(shared$stages$niches$state, "complete"),
            is.null(rv$condition_de), is.null(rv$neighborhood))
  labeled <- rv$dataset$object
  labeled$xs_cell_type <- factor(rep(c("A", "B"), length.out = ncol(labeled)))
  labeled$xs_pseudotime <- seq_len(ncol(labeled)) / ncol(labeled)
  labeled$xs_pseudotime_raw <- seq_len(ncol(labeled))
  labeled$xs_trajectory_reachable <- TRUE
  labeled$xs_trajectory_partition <- "1"
  labeled$xs_trajectory_root <- FALSE
  labeled@misc$xs_trajectory <- list(root_identity = "A")
  rv$dataset$object <- labeled
  rv$trajectory_model <- list(stale = TRUE)
  rv$trajectory_ordered <- TRUE
  session$setInputs(condition_column = "xs_cell_type", annotation_method = "signature",
                    signature_text = "A: Gene1, Gene2\nB: Gene3, Gene4")
  session$flushReact()
  rv$condition_de <- pb$table
  session$flushReact()
  session$setInputs(run_annotation = 1)
  session$flushReact()
  stopifnot(identical(shared$stages$annotation$state, "complete"),
            is.null(rv$condition_de), is.null(rv$neighborhood),
            is.null(rv$trajectory_model), !isTRUE(rv$trajectory_ordered),
            !any(c("xs_pseudotime", "xs_pseudotime_raw", "xs_trajectory_reachable",
                   "xs_trajectory_partition", "xs_trajectory_root") %in%
                 names(rv$dataset$object[[]])),
            is.null(rv$dataset$object@misc$xs_trajectory))
})
stopifnot(!dir.exists(state$private_dir))
message("XeniumFlow advanced regression test passed")
})
