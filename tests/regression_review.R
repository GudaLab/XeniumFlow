#!/usr/bin/env Rscript
# Synthetic fixtures exercise import, plotting and privacy edge cases only.
source("global.R")
options(xs.jobs.synchronous = TRUE)

local({
  tmp <- tempfile("xsdavis_review_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  failed <- character()
  check <- function(name, expr) {
    result <- tryCatch({ force(expr); TRUE }, error = function(e) {
      message("FAIL ", name, ": ", conditionMessage(e)); FALSE
    })
    if (result) message("PASS ", name) else failed <<- c(failed, name)
  }
  expect_error_like <- function(expr, pattern) {
    msg <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
    if (is.na(msg) || !grepl(pattern, msg, ignore.case = TRUE))
      stop("Expected error matching '", pattern, "'.")
  }

  set.seed(410)
  cells <- paste0("c", seq_len(40))
  counts <- matrix(rpois(6 * 40, 4), 6,
    dimnames = list(c("Tgfb1", "Tgfbr1", "G3", "G4", "G5", "G6"), cells))
  md <- data.frame(sample = rep(c("S1", "S2"), each = 20),
    condition = rep(c("Control", "Treatment"), each = 20),
    center_x = rep(seq_len(20), 2), center_y = rep(seq_len(20) / 10, 2),
    row.names = cells)
  obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE),
    assay = "Xenium", meta.data = md)
  obj$seurat_clusters <- factor(rep(c("0", "1"), length.out = ncol(obj)))

  check("Merged QC agrees with the shared count panel", {
    paths <- lapply(seq_len(2), function(i) {
      cc <- data.frame(cell = cells, G3 = 2, G4 = 3, G5 = 4)
      cc[[if (i == 1) "mt-Nd1" else "Extra"]] <- 10
      mm <- data.frame(cell = cells, center_x = seq_along(cells), center_y = 0)
      cp <- file.path(tmp, paste0("counts", i, ".csv"))
      mp <- file.path(tmp, paste0("meta", i, ".csv"))
      utils::write.csv(cc, cp, row.names = FALSE)
      utils::write.csv(mm, mp, row.names = FALSE)
      c(counts = cp, meta = mp)
    })
    merged <- suppressWarnings(xs_load_multiple_datasets(
      vapply(paths, `[[`, "", "counts"), vapply(paths, `[[`, "", "meta")))
    mm <- merged$object[[]]
    stopifnot(all(mm$transcript_count == mm$nCount_Xenium),
      all(is.na(mm$percent_mito)))
  })

  check("Mouse LR symbols resolve and scores use normalized expression", {
    result <- xs_lr_scores(obj, "seurat_clusters", k = 3)
    stopifnot("score" %in% names(result), nrow(result) > 0,
      all(result$ligand == "Tgfb1"), all(result$receptor == "Tgfbr1"))
    query <- xs_get_data(xs_ensure_normalized(obj))
    expected <- Matrix::rowMeans(query[, obj$seurat_clusters == "0", drop = FALSE])
    stopifnot(all(abs(result$ligand_mean[result$source == "0"] - expected["Tgfb1"]) < 1e-8))
  })

  check("Malformed manual and GPT mappings cannot be silently accepted", {
    expect_error_like(xs_parse_manual_cluster_labels("0: Astrocyte\n1 Microglia"), "line|mapping")
    expect_error_like(xs_parse_gpt_labels('{"0":"A","0":"B","1":"C"}', c("0", "1")), "duplicate|once")
    expect_error_like(xs_parse_gpt_labels('{"0":["A","B"],"1":"C"}', c("0", "1")), "label|scalar|JSON")
    expect_error_like(xs_apply_cluster_annotation(obj, c(`0` = "A", `0` = "B"), "Manual"), "duplicate|once")
  })

  ds <- list(object = obj, images = list(), extents = list(),
    context_images = list(), boundaries = NULL, molecules = NULL)
  check("Spatial facets preserve physical XY proportions", {
    p <- xs_spatial_plot(ds, show_image = FALSE)
    stopifnot(identical(p$coordinates$ratio, 1))
    ggplot2::ggplotGrob(p)
  })
  check("Partial boundaries retain centroids for unsegmented cells", {
    single <- ds
    single$object <- subset(obj, cells = cells[1:20])
    single$boundaries <- data.frame(cell = rep(cells[1], 4),
      x = c(0.8, 1.2, 1.2, 0.8), y = c(0, 0, 0.2, 0.2))
    p <- xs_spatial_plot(single, show_image = FALSE, show_boundaries = TRUE)
    point_layers <- Filter(function(layer) inherits(layer$geom, "GeomPoint"), p$layers)
    stopifnot(length(point_layers) == 1L, nrow(point_layers[[1]]$data) == 19L)
    ggplot2::ggplot_build(p)
    feature_plot <- xs_spatial_plot(single, show_image = FALSE, show_boundaries = TRUE,
      feature = "nCount_Xenium")
    stopifnot(identical(feature_plot$scales$get_scales("colour")$limits,
                       feature_plot$scales$get_scales("fill")$limits))
  })
  check("Context images exclude samples outside a subset", {
    single <- ds
    single$context_images$context <- list(data = xs_build_context_raster(
      transform(md, DAPI_raw = seq_len(nrow(md))), "DAPI_raw", bins = 10))
    single$object <- subset(obj, cells = cells[1:20])
    p <- xs_spatial_plot(single, channel = "context")
    raster_data <- p$layers[[1]]$data
    stopifnot(!anyNA(raster_data$sample), all(as.character(raster_data$sample) == "S1"))
  })

  check("Molecule previews are reproducible and crop before thinning", {
    molecule_ds <- ds
    molecule_ds$molecules <- data.frame(gene = "Tgfb1", x = seq_len(40), y = seq_len(40) / 10)
    set.seed(51)
    initial_rng <- .Random.seed
    p <- xs_spatial_plot(molecule_ds, show_image = FALSE, molecule_genes = "Tgfb1",
      molecule_max = 3, crop = c(5, 12, 0.3, 1.5))
    stopifnot(identical(.Random.seed, initial_rng))
    set.seed(87)
    again <- xs_spatial_plot(molecule_ds, show_image = FALSE, molecule_genes = "Tgfb1",
      molecule_max = 3, crop = c(5, 12, 0.3, 1.5))
    mm <- tail(p$layers, 1)[[1]]$data
    stopifnot(nrow(mm) == 3L, all(mm$x >= 5 & mm$x <= 12),
      identical(mm, tail(again$layers, 1)[[1]]$data))
  })

  check("Reclustering cleanup removes label columns and stored diagnostics", {
    labeled <- xs_annotate_signatures(obj, list(A = "Tgfb1", B = "Tgfbr1"))
    labeled$xs_annotation_method <- "Old method"
    labeled@misc$xs_annotation_method <- "Old method"
    labeled@misc$xs_annotation_table <- data.frame(cluster = "0", label = "Old")
    cleaned <- xs_clear_generated_labels(labeled)
    stopifnot(!any(c("xs_cell_type", "xs_annotation_method") %in% names(cleaned[[]])),
      !any(c("xs_signature_scores", "xs_annotation_table", "xs_annotation_method") %in% names(cleaned@misc)))
    manual <- xs_annotate_manual(labeled, "0: A\n1: B")
    stopifnot(is.null(manual$object@misc$xs_signature_scores))
  })

  fake_key <- "sk-review-DO-NOT-PERSIST-410"
  fake_response <- function(status, body) structure(list(status_code = status,
    url = "https://api.openai.com/v1/chat/completions",
    headers = list(`content-type` = "application/json"), content = charToRaw(body)), class = "response")
  check("GPT requests have timeouts and withhold credential-bearing errors", {
    env_before <- Sys.getenv("OPENAI_API_KEY")
    warnings_seen <- character()
    mock_post <- function(url, ..., body, encode) {
      configs <- list(...)
      stopifnot(any(vapply(configs, function(x) identical(x$options$timeout_ms, 90000), logical(1))),
        identical(encode, "json"), identical(body$model, "gpt-4o-mini"),
        !any(c("counts", "images", "metadata") %in% names(body)))
      fake_response(200L, '{"choices":[{"message":{"content":"{\\"0\\":\\"Astrocyte\\",\\"1\\":\\"Microglia\\"}"}}]}')
    }
    response <- xs_openai_request("gpt-4o-mini", list(list(role = "user", content = "markers")),
      fake_key, post = mock_post)
    labels <- xs_parse_gpt_labels(xs_openai_content(response), c("0", "1"))
    stopifnot(identical(unname(labels), c("Astrocyte", "Microglia")))
    rejected <- tryCatch(xs_openai_request("gpt-4o-mini", list(), fake_key,
      post = function(...) fake_response(401L, paste0('{"error":{"message":"', fake_key, '"}}'))),
      error = conditionMessage)
    timed_out <- withCallingHandlers(tryCatch(xs_openai_request("gpt-4o-mini", list(), fake_key,
      post = function(...) { warning(fake_key); message(fake_key); stop(fake_key) }),
      error = conditionMessage), warning = function(w) warnings_seen <<- c(warnings_seen, conditionMessage(w)))
    stopifnot(grepl("401", rejected), grepl("timed out", timed_out),
      !grepl(fake_key, rejected, fixed = TRUE), !grepl(fake_key, timed_out, fixed = TRUE),
      !length(warnings_seen), identical(Sys.getenv("OPENAI_API_KEY"), env_before))
    markers <- data.frame(cluster = c("0", "1"), gene = c("Tgfb1", "Tgfbr1"), avg_log2FC = 2)
    result <- xs_annotate_gptcelltype(obj, markers, fake_key,
      request = function(model, messages, api_key) response)
    stopifnot(!grepl(fake_key, jsonlite::toJSON(result$table), fixed = TRUE),
      identical(result$method, "GPTCelltype"))
  })

  check("Interactive controls, dependent results and downloads stay synchronized", {
    visitor_before <- Sys.getenv("XS_DAVIS_VISITOR_FILE")
    Sys.setenv(XS_DAVIS_VISITOR_FILE = file.path(tmp, "visits.txt"))
    on.exit(if (nzchar(visitor_before)) Sys.setenv(XS_DAVIS_VISITOR_FILE = visitor_before) else
      Sys.unsetenv("XS_DAVIS_VISITOR_FILE"), add = TRUE)
    server <- source("server.R", local = TRUE)$value
    sent <- new.env()
    sent$inputs <- list(); sent$custom <- list()
    shiny::testServer(server, {
      session$sendInputMessage <- function(inputId, message) {
        sent$inputs[[length(sent$inputs) + 1L]] <- list(id = inputId, message = message)
      }
      session$sendCustomMessage <- function(type, message) {
        sent$custom[[length(sent$custom) + 1L]] <- list(type = type, message = message)
      }
      rv$dataset <- c(ds, list(raw_object = obj, source = "Test fixture", loaded_at = Sys.time()))
      session$setInputs(spatial_group = "condition", spatial_feature = "Tgfb1",
        marker_cluster = "1", trajectory_root_source = "seurat_clusters",
        trajectory_root = "1", enrich_identity_source = "seurat_clusters",
        enrich_identities = "1",
        condition_cluster = "1", lr_group = "seurat_clusters", niche_group = "seurat_clusters",
        niche_k = 3, niche_n = 2, bulk_formats = "jpg", bulk_width = 9,
        bulk_height = 7, bulk_dpi = 72, qc_spatial_metric = "nCount_Xenium")
      session$flushReact()
      sent$inputs <- list()
      labeled <- rv$dataset$object
      labeled$xs_cell_type <- factor(rep(c("A", "B"), length.out = ncol(labeled)))
      labeled$xs_niche <- labeled$seurat_clusters
      rv$dataset$object <- labeled
      session$flushReact()
      stopifnot(!any(vapply(sent$inputs, function(x) startsWith(x$id, "crop_"), logical(1))))
      for (id in c("marker_cluster", "trajectory_root", "condition_cluster")) {
        updates <- Filter(function(x) identical(x$id, id), sent$inputs)
        stopifnot(length(updates) > 0L, identical(tail(updates, 1)[[1]]$message$value, "1"))
      }
      updates <- Filter(function(x) identical(x$id, "enrich_identities"), sent$inputs)
      stopifnot(length(updates) > 0L,
                identical(as.character(tail(updates, 1)[[1]]$message$value), "1"))
      updates <- Filter(function(x) identical(x$id, "spatial_group"), sent$inputs)
      stopifnot(identical(tail(updates, 1)[[1]]$message$value, "condition"))

      session$setInputs(lr_group = "xs_niche")
      session$flushReact()
      rv$lr <- data.frame(score = 1)
      session$setInputs(run_niches = 1)
      session$flushReact()
      stopifnot(is.null(rv$lr), identical(shared$stages$niches$state, "complete"))
      rv$network <- data.frame(source = "old", target = "result", correlation = 1)
      session$setInputs(network_threshold = 0.5)
      session$flushReact()
      stopifnot(is.null(rv$network))

      old_zip <- file.path(session_dir, "old-results.zip")
      old_object <- file.path(session_dir, "old-object.rds")
      writeLines("export fixture", old_zip); writeLines("object fixture", old_object)
      rv$bulk_file <- old_zip; rv$object_file <- old_object
      session$setInputs(bulk_image_dpi = 150)
      session$flushReact()
      stopifnot(is.null(rv$bulk_file), !file.exists(old_zip), file.exists(old_object))
      session$setInputs(qc_spatial_metric = "nFeature_Xenium")
      session$flushReact()
      stopifnot(is.null(rv$object_file), !file.exists(old_object))

      sent$custom <- list()
      session$setInputs(moran_k = 3, moran_perm = 9, moran_genes = 6, run_moran = 1)
      session$flushReact()
      phase_updates <- Filter(function(x) identical(x$type, "xs-stage-update") &&
        identical(x$message$id, "spstats"), sent$custom)
      fractions <- vapply(phase_updates, function(x) x$message$value, numeric(1))
      stopifnot(length(fractions) >= 5L, any(fractions > 0 & fractions < 1),
        tail(fractions, 1) == 1, all(diff(fractions) >= 0))
      tryCatch(xs_with_progress(shared, session, "annotation", "Safe API test", "Request",
        function(tick) xs_openai_request("gpt-4o-mini", list(), fake_key,
          post = function(...) fake_response(401L, paste0('{"error":"', fake_key, '"}')))),
        error = function(e) NULL)
      stopifnot(!any(grepl(fake_key, shared$log_lines, fixed = TRUE)),
        !grepl(fake_key, shared$stages$annotation$label, fixed = TRUE))
    })
  })

  if (length(failed)) stop("Review regressions failed: ", paste(failed, collapse = "; "))
  message("XeniumFlow review regression test passed")
})
