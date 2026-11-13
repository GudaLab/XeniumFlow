#!/usr/bin/env Rscript

source("global.R")
options(xs.jobs.synchronous = TRUE)
server <- source("server.R", local = TRUE)$value
Sys.setenv(XS_DAVIS_VISITOR_FILE = tempfile("xsdavis_test_visitors_"))

shiny::testServer(server, {
  session$setInputs(data_source = "condition_example", load_data = 1)
  session$flushReact()
  stopifnot(!is.null(rv$dataset))
  stopifnot(ncol(rv$dataset$object) == 62074L, ncol(rv$dataset$raw_object) == 62074L)
  stopifnot(all(c("sample", "condition", "accession") %in%
                  names(rv$dataset$object[[]])))
  stopifnot(all(c("Pseudobulk_samples", "Pseudobulk_counts", "Pseudobulk_design",
                   "Pseudobulk_settings", "Neighborhood_enrichment_results") %in% names(registry$tables)))

  # Refuse sample-level inference on the unreplicated public demonstration.
  session$setInputs(condition_method = "pseudobulk", condition_column = "condition",
    condition_1 = "Treatment", condition_2 = "Control", condition_sample_col = "sample",
    condition_block_col = "", condition_min_cells = 20, condition_cluster = "All cells",
    run_condition = 1)
  session$flushReact()
  stopifnot(is.null(rv$pseudobulk), is.null(rv$condition_de),
            identical(shared$stages$condition$state, "failed"))

  # A changed analysis result invalidates a prepared snapshot download.
  session$setInputs(prepare_object = 1)
  session$flushReact()
  previous_object <- rv$object_file
  stopifnot(file.exists(previous_object), startsWith(previous_object, session_dir))
  session$setInputs(neighborhood_group = "condition", neighborhood_k = 3,
                    neighborhood_permutations = 19, neighborhood_seed = 1234,
                    run_neighborhood = 1)
  session$flushReact()
  stopifnot(!is.null(rv$neighborhood), identical(shared$stages$neighborhood$state, "complete"),
            is.null(rv$object_file), !file.exists(previous_object))
  session$setInputs(neighborhood_k = 4)
  session$flushReact()
  stopifnot(is.null(rv$neighborhood))

  # A normalization rerun must discard cluster and UMAP results from old PCA.
  md <- rv$dataset$raw_object[[]]
  expected_qc_cells <- rownames(md)[md$nCount_Xenium >= 10 & md$nFeature_Xenium >= 3]
  session$setInputs(qc_min_counts=10,qc_min_features=3,qc_max_counts=1e6,
    qc_max_features=10000,qc_min_volume=0,qc_max_volume=1e9,
    qc_max_negative=100,qc_max_mito=100,run_qc=1)
  session$flushReact()
  stopifnot(identical(colnames(rv$dataset$object),expected_qc_cells),nrow(rv$dataset$qc_keep)==62074)
  old <- rv$dataset$object
  old$seurat_clusters <- factor(rep("old", ncol(old)))
  emb <- matrix(0, nrow = ncol(old), ncol = 2,
                dimnames = list(colnames(old), c("UMAP_1", "UMAP_2")))
  old[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb, key = "UMAP_", assay = "Xenium")
  rv$dataset$object <- old
  xs_stage_set(shared, "cluster", 1, "Complete", "complete")
  session$setInputs(norm_method = "LogNormalize", n_variable = 50,
                    n_pcs = 8, scale_all = FALSE, run_preprocess = 1)
  session$flushReact()
  stopifnot("pca" %in% names(rv$dataset$object@reductions),
            !"umap" %in% names(rv$dataset$object@reductions),
            !"seurat_clusters" %in% names(rv$dataset$object[[]]),
            identical(shared$stages$cluster$state, "idle"))

  # Reclustering must clear labels and pseudotime tied to the old clusters.
  old <- rv$dataset$object
  old$xs_cell_type <- rep("old", ncol(old))
  old$xs_niche <- rep("old", ncol(old))
  old$xs_pseudotime <- rep(0.5, ncol(old))
  rv$dataset$object <- old
  session$setInputs(cluster_dims = 6, cluster_resolution = 0.3,
                    cluster_k = 10, umap_min_dist = 0.3, run_cluster = 1)
  session$flushReact()
  stopifnot("umap" %in% names(rv$dataset$object@reductions),
            !any(c("xs_cell_type", "xs_niche", "xs_pseudotime") %in%
                 names(rv$dataset$object[[]])))

  # The server timer is an independent fallback if browser timers stop running.
  last_activity(Sys.time() - 86401)
  session$flushReact()
  stopifnot(isTRUE(idle_closing()))
})
Sys.unsetenv("XS_DAVIS_VISITOR_FILE")

message("XeniumFlow Shiny server smoke test passed")
