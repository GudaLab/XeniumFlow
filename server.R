# XeniumFlow server ---------------------------------------------------------------

function(input, output, session) {
  # memory of a closed browser session is given back (R/davis_common.R)
  if (exists("davis_release_on_session_end", mode = "function")) davis_release_on_session_end(session)
  server_env <- environment()
  session_dir <- tempfile("xsdavis_session_")
  if (!dir.create(session_dir, mode = "0700")) stop("Could not create a private session workspace.")
  registry <- xs_new_registry()
  shared <- reactiveValues(stages = list(), log_lines = character())
  # Live console, live progress bar and run history of the Run Log page.
  console <- xs_console_start(session, session_dir)
  jobs <- xs_job_manager(shared, session, session_dir)
  # 24 hours without activity: the session closes and the page says why
  # (R/davis_common.R); never while an analysis runs
  davis_idle_timeout_server(session, app = "XeniumFlow", hours = 24, busy = function() !is.null(jobs$process))
  # Cancel for runs in this R process (Bulk ZIP, .rds export): R/jobs.R
  sync_cancel <- xs_sync_cancel_init(session)
  observeEvent(input$cancel_job, jobs$cancel())
  rv <- reactiveValues(
    dataset = NULL, markers = NULL, condition_de = NULL, pseudobulk = NULL,
    annotation = NULL, annotation_markers = NULL, doublets = NULL, doublet_map = NULL, doublet_removed = NULL,
    doublet_before = NULL, doublet_after = NULL,
    moran = NULL, niches = NULL, neighborhood = NULL, lr = NULL, lr_pathway = NULL, network = NULL,
    enrichment = NULL, gsea = NULL, pathway = NULL,
    gene_plot = NULL, gene_de = NULL, gene_table = NULL, gene_sources = NULL, trajectory_model = NULL,
    trajectory_genes = NULL, trajectory_plot_genes = NULL,
    trajectory_ordered = FALSE,
    spatial_plot = NULL,
    bulk_file = NULL, object_file = NULL
  )
  upload_map <- reactiveVal(NULL)
  # background = FALSE runs the job in this R process (live progress is still
  # sent to the browser). Used for exports, whose closures and ggplot objects
  # reference the whole session and are too large to hand to a worker process.
  # rv_fields: the results (rv$...) the job needs; by default the dataset, markers,
  # trajectory model and mixed-cell review. Jobs that pass a slim object in
  # 'extra' use rv_fields = character() to keep the worker's memory small.
  run_job <- function(id, title, code, success, extra = list(), fields = NULL, secrets = list(),
                      background = TRUE, rv_fields = NULL) {
    if (!is.null(jobs$process)) stop("An analysis is already running; wait or cancel it first.")
    snapshot <- reactiveValuesToList(rv)
    inputs <- reactiveValuesToList(input)
    # no OpenAI key (Cell Annotation or Subclustering) goes to the job or the Run Log
    inputs[grepl("gpt_api_key$", names(inputs))] <- NULL
    if (is.null(fields)) {
      prefix <- switch(id, enrichment = "enrich", communication = "lr",
        spstats = "moran", geneplot = "gene", id)
      fields <- names(inputs)[startsWith(names(inputs), paste0(prefix, "_"))]
      # display-only inputs and the inputs of figure/table boxes ("<box>-...")
      # are not analysis parameters
      fields <- fields[!grepl("plot_style$|result_identity$|_term$|max_terms$", fields) & !grepl("-", fields, fixed = TRUE)]
    }
    params <- xs_console_format_params(inputs, fields)
    commands <- xs_console_code_lines(code)
    environment(code) <- globalenv()
    needed <- if (!is.null(rv_fields)) rv_fields else if (id == "download") names(snapshot) else
      c("dataset", "markers", "trajectory_model", "doublets")
    args <- list(rv = snapshot[intersect(needed, names(snapshot))],
      input = inputs, code = code, extra = extra)
    compute <- function(args, tick) {
      env <- list2env(c(list(rv = args$rv, input = args$input), args$extra),
        parent = globalenv())
      environment(args$code) <- env
      args$code(tick)
    }
    # A test-only mode allows deterministic legacy Shiny unit tests.
    if (isTRUE(getOption("xs.jobs.synchronous", FALSE))) {
      args$extra <- c(args$extra, secrets)
      xs_run_begin(session, id, title, params, commands)
      result <- tryCatch(xs_with_progress(shared, session, id, title, title,
        function(tick) compute(args, function(detail = NULL, fraction = NULL) {
          tick(detail, fraction); xs_run_update(session, fraction, detail)
        })), error = function(e) { xs_run_end(session, FALSE, conditionMessage(e)); stop(e) })
      if (exists("davis_drop_hidden_copies", mode = "function"))
        try(davis_drop_hidden_copies(result, keep_envs = list(server_env)), silent = TRUE)
      success(result)
      xs_run_end(session, TRUE, paste(title, "- Complete"))
      xs_release_memory_soon(shared, session)
      return(invisible(TRUE))
    }
    if (!isTRUE(background)) {
      args$extra <- c(args$extra, secrets)
      xs_run_begin(session, id, title, params, commands)
      xs_stage_set(shared, id, 0.01, title, "running", session)
      xs_log(shared, session, paste(title, "started"))
      session$sendCustomMessage("xs-job-busy", TRUE)
      on.exit(session$sendCustomMessage("xs-job-busy", FALSE), add = TRUE)
      tick <- function(detail = NULL, fraction = NULL) {
        xs_sync_cancel_point(sync_cancel)
        value <- max(0, min(as.numeric(fraction %||% 0.5), 0.99))
        detail <- detail %||% title
        xs_stage_set(shared, id, value, detail, "running", session)
        xs_log(shared, session, paste0(title, ": ", detail))
        xs_run_update(session, value, detail)
      }
      sync_cancel$active <- TRUE; sync_cancel$requested <- FALSE
      on.exit({ sync_cancel$active <- FALSE; sync_cancel$requested <- FALSE }, add = TRUE)
      result <- tryCatch(withCallingHandlers(compute(args, tick),
        message = function(m) xs_log(shared, session, conditionMessage(m), "MESSAGE"),
        warning = function(w) xs_log(shared, session, conditionMessage(w), "WARNING")),
        xs_cancelled = function(e) structure(list(), class = "xs_cancelled_result"),
        error = function(e) {
          xs_stage_set(shared, id, 1, conditionMessage(e), "failed", session)
          xs_log(shared, session, paste(title, conditionMessage(e)), "ERROR")
          xs_run_end(session, FALSE, conditionMessage(e))
          stop(e)
        })
      if (inherits(result, "xs_cancelled_result")) {
        xs_stage_set(shared, id, 0, "Cancelled; previous data preserved", "idle", session)
        xs_log(shared, session, paste(title, "cancelled by the user"), "WARNING")
        xs_run_end(session, FALSE, "Cancelled by the user; previous data preserved.", status = "Cancelled")
        return(invisible(FALSE))
      }
      xs_stage_set(shared, id, 1, "Complete", "complete", session)
      xs_log(shared, session, paste(title, "Complete"), "DONE")
      if (exists("davis_drop_hidden_copies", mode = "function"))
        try(davis_drop_hidden_copies(result, keep_envs = list(server_env)), silent = TRUE)
      success(result)
      xs_run_end(session, TRUE, paste(title, "- Complete"))
      xs_release_memory_soon(shared, session)
      return(invisible(TRUE))
    }
    jobs$start(id, title, args, compute, success,
      valid = function() identical(isolate(rv$dataset), snapshot$dataset) &&
        (is.null(fields) || identical(isolate(reactiveValuesToList(input))[fields], inputs[fields])),
      secrets = secrets, params = params, commands = commands)
  }
  xs_roi_server(input, output, session, rv, registry, shared)
  xs_ports_server(input, output, session, rv, registry, shared, run_job, session_dir)
  xs_home_manual_server(input, session)

  # Run Log: page changes and button clicks (sent by www/xsdavis.js).
  observeEvent(input$tabs, {
    xs_console_event(session, paste0("[Navigation] ", xs_tab_path(input$tabs)), "nav")
  }, ignoreInit = TRUE, priority = 1000)
  observeEvent(input$xs_click_event, {
    ev <- input$xs_click_event
    id <- as.character(ev$id %||% "")
    if (!nzchar(id) || xs_console_sensitive(id)) return()
    label <- trimws(gsub("[[:space:]]+", " ", as.character(ev$label %||% id)))
    page <- as.character(ev$page %||% "")
    xs_console_event(session, sprintf('[Button] "%s" clicked (%s)%s', if (nzchar(label)) label else id, id,
      if (nzchar(page)) paste0("  (", xs_tab_path(page), ")") else ""), "click")
  }, ignoreInit = TRUE, priority = 1000)

  # Built-in example: which upload-example files it reads (dist/)
  output$example_data_status <- renderUI({
    rv$dataset
    tags$div(class = "callout callout-info xs-example-status", icon("database"), " ",
             xs_example_zip_status(input$data_source))
  })

  stage_ids <- c("load", "qc", "preprocess", "cluster", "doublets", "spatial", "markers",
                 "geneplot", "condition", "subcluster", "annotation", "spstats", "ripley",
                 "niches", "neighborhood", "domains", "gradients", "trajectory", "communication",
                 "lrscreen", "network", "enrichment", "gsea", "pathway", "activity",
                 "download", "percell")
  for (id in stage_ids) local({ this_id <- id; xs_render_stage(output, this_id, shared) })

  visitor_file <- Sys.getenv("XS_DAVIS_VISITOR_FILE",
                             file.path(XS_APP_DIR, "data", "visitor_count.txt"))
  visitor_count <- tryCatch(xs_increment_visitors(visitor_file), error = function(e) {
    xs_log(shared, session, conditionMessage(e), "WARNING")
    NA_real_
  })
  xs_log(shared, session, paste0("New session opened; visitor #", visitor_count))

  output$home_visit_total <- renderText(
    if (is.na(visitor_count)) "Unavailable" else format(visitor_count, big.mark = ","))

  # Home: "Try the example data" opens Data Upload and loads the
  # example (downloading it first when it is not on this computer).
  observeEvent(input$home_example, {
    updateRadioButtons(session, "data_source", selected = "condition_example")
    updateTabItems(session, "tabs", "data")
    if (is.null(rv$dataset) && is.null(jobs$process))
      session$onFlushed(function() shinyjs::click("load_data"), once = TRUE)
  })
  observeEvent(input$home_upload, {
    updateRadioButtons(session, "data_source", selected = "upload")
  })
  observeEvent(input$home_spatial, {
    if (is.null(rv$dataset)) {
      updateTabItems(session, "tabs", "data")
      showNotification("Load a dataset on the Data Upload page first; the Spatial Analysis pages open after that.",
                       type = "message")
    } else {
      updateTabItems(session, "tabs", "spatial")
    }
  })

  keep_upload_ext <- function(fi, multiple = FALSE) {
    if (is.null(fi) || !nrow(fi)) return(NULL)
    paths <- vapply(seq_len(nrow(fi)), function(i) {
      # the copy keeps the uploaded file name (shown on the image and data
      # pages), in a folder of its own
      dir <- tempfile("xs_upload_", tmpdir = session_dir)
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      safe <- gsub("[^A-Za-z0-9._-]+", "_", basename(fi$name[i]))
      if (!nzchar(gsub("[._]", "", safe))) safe <- paste0("upload", ".", tools::file_ext(fi$name[i]))
      p <- file.path(dir, safe)
      if (!isTRUE(file.copy(fi$datapath[i], p, overwrite = TRUE)))
        stop("Could not copy uploaded file: ", fi$name[i])
      p
    }, character(1))
    if (multiple) stats::setNames(paths, fi$name) else
      stats::setNames(paths[[1]], fi$name[[1]])
  }

  upload_base_name <- function(x) sub("\\.csv(\\.gz)?$", "", x, ignore.case = TRUE)
  observeEvent(list(input$counts_file, input$metadata_file, input$sample_manifest_file,
                   input$sample_zip_files, input$upload_mode), {
    counts <- input$counts_file; metadata <- input$metadata_file
    if (identical(input$upload_mode, "zip")) {
      # one row per sample ZIP; its name is the sample name
      zips <- input$sample_zip_files
      if (is.null(zips) || !nrow(zips)) { upload_map(NULL); return() }
      counts <- data.frame(name = zips$name, stringsAsFactors = FALSE)
      metadata <- data.frame(name = rep("(in the ZIP)", nrow(zips)), stringsAsFactors = FALSE)
    }
    if (is.null(counts) || is.null(metadata) || !nrow(counts) || !nrow(metadata)) {
      upload_map(NULL); return()
    }
    if (nrow(counts) != nrow(metadata)) {
      upload_map(NULL)
      showNotification("Counts and metadata uploads need the same number of files.",
                       type = "error", duration = NULL)
      return()
    }
    n <- nrow(counts)
    base <- data.frame(
      sample = xs_zip_sample_name(upload_base_name(counts$name)),
      condition = if (n == 1L) "Unspecified" else rep("", n),
      batch = rep("", n), donor = rep("", n),
      species = rep(input$upload_species %||% "mouse", n), accession = rep("", n),
      count_file = counts$name,
      metadata_file = metadata$name,
      stringsAsFactors = FALSE, check.names = FALSE
    )
    if (!is.null(input$sample_manifest_file) && nrow(input$sample_manifest_file)) {
      manifest <- tryCatch(utils::read.csv(input$sample_manifest_file$datapath,
        stringsAsFactors = FALSE, check.names = FALSE), error = function(e) e)
      if (inherits(manifest, "error")) {
        showNotification(paste("Could not read sample manifest:", conditionMessage(manifest)),
                         type = "error", duration = NULL)
      } else if (nrow(manifest) != n) {
        showNotification("The sample manifest needs exactly one row per uploaded file pair.",
                         type = "error", duration = NULL)
      } else {
        # rows are matched by sample name when the names agree, else by order
        if ("sample" %in% names(manifest) && setequal(as.character(manifest$sample), base$sample))
          manifest <- manifest[match(base$sample, as.character(manifest$sample)), , drop = FALSE]
        for (field in intersect(names(manifest), names(base)))
          if (!field %in% c("count_file", "metadata_file")) base[[field]] <- manifest[[field]]
      }
    }
    upload_map(base)
  }, ignoreNULL = FALSE)
  # The mapping grid is drawn again only when the uploaded files change; cell
  # edits update the data in place, so several cells can be edited in a row.
  upload_map_files <- reactiveVal(0)
  upload_map_proxy <- DT::dataTableProxy("sample_map_editor")
  upload_map_edit <- reactiveVal(FALSE)
  observeEvent(upload_map(), {
    if (isTRUE(isolate(upload_map_edit()))) upload_map_edit(FALSE)
    else upload_map_files(isolate(upload_map_files()) + 1)
  }, ignoreNULL = FALSE, priority = 5)
  observeEvent(input$upload_species, {
    z <- isolate(upload_map())
    if (!is.null(z) && nrow(z)) {
      z$species <- input$upload_species %||% "mouse"
      upload_map(z)
    }
  }, ignoreInit = TRUE)
  output$sample_map_editor <- renderDT({
    upload_map_files()
    z <- isolate(upload_map())
    validate(need(!is.null(z), "Select matching count and metadata files to build the mapping."))
    locked <- which(names(z) %in% c("count_file", "metadata_file")) - 1L
    # drawn in the browser (server = FALSE): a saved cell is not redrawn, so the
    # next cell can be edited straight away (as on the TetonFlow sample sheet)
    datatable(z, rownames = FALSE, selection = "none", class = "cell-border compact",
      editable = list(target = "cell", disable = list(columns = locked)),
      options = list(dom = "t", scrollX = TRUE, ordering = FALSE, paging = FALSE,
        columnDefs = list(list(className = "davis-locked", targets = locked))))
  }, server = FALSE)
  observeEvent(input$sample_map_editor_cell_edit, {
    info <- input$sample_map_editor_cell_edit; z <- isolate(upload_map())
    if (is.null(z) || info$row < 1L || info$row > nrow(z)) return()
    column <- info$col + 1L
    if (column < 1L || column > ncol(z) || names(z)[column] %in% c("count_file", "metadata_file")) return()
    z[info$row, column] <- trimws(as.character(info$value))
    upload_map_edit(TRUE)
    upload_map(z)
  })
  output$download_manifest_template <- xs_download_handler(
    filename = function() "XeniumFlow_sample_mapping.csv",
    content = function(file) {
      z <- upload_map()
      if (is.null(z)) z <- data.frame(sample = "sample_1", condition = "Control",
        species = input$upload_species %||% "mouse", accession = "", batch = "", donor = "")
      utils::write.csv(z, file, row.names = FALSE, na = "")
    }
  )

  reset_downstream <- function(after = "load") {
    rv$doublets <- NULL; rv$doublet_map <- NULL; rv$doublet_removed <- NULL
    rv$doublet_before <- NULL; rv$doublet_after <- NULL
    rv$markers <- NULL; rv$condition_de <- NULL; rv$pseudobulk <- NULL; rv$moran <- NULL
    rv$annotation <- NULL; rv$annotation_markers <- NULL
    rv$niches <- NULL; rv$neighborhood <- NULL
    rv$lr <- NULL; rv$network <- NULL; rv$enrichment <- NULL; rv$gsea <- NULL
    rv$pathway <- NULL; rv$gene_plot <- NULL; rv$gene_de <- NULL; rv$gene_table <- NULL; rv$gene_sources <- NULL
    rv$trajectory_model <- NULL; rv$trajectory_ordered <- FALSE; rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL; rv$lr_pathway <- NULL
    rv$spatial_plot <- NULL
    rv$subcluster <- NULL; rv$domains <- NULL; rv$gradient <- NULL; rv$activity <- NULL
    rv$geary <- NULL; rv$ripley <- NULL; rv$lrscreen <- NULL
    downstream <- switch(after,
      load = setdiff(stage_ids, c("load", "download", "percell")),
      qc = setdiff(stage_ids, c("load", "qc", "download", "percell")),
      preprocess = setdiff(stage_ids, c("load", "qc", "preprocess", "download", "percell")),
      cluster = setdiff(stage_ids, c("load", "qc", "preprocess", "cluster", "download", "percell")),
      character())
    for (id in downstream) xs_stage_set(shared, id, 0, "Ready", "idle")
  }

  observeEvent(input$load_data, {
    tryCatch({
      if (!is.null(jobs$process)) stop("Wait for the running task or cancel it first.")
      uploaded <- list()
      if (identical(input$data_source, "upload")) {
        uploaded <- list(counts = keep_upload_ext(input$counts_file, TRUE),
          metadata = keep_upload_ext(input$metadata_file, TRUE),
          images = keep_upload_ext(input$image_files, TRUE),
          transform = keep_upload_ext(input$transform_file, TRUE),
          boundaries = keep_upload_ext(input$boundary_file, TRUE),
          molecules = keep_upload_ext(input$molecule_file, TRUE))
      }
      zip_parts <- NULL
      if (identical(input$data_source, "upload") && identical(input$upload_mode, "zip")) {
        if (is.null(input$sample_zip_files) || !nrow(input$sample_zip_files))
          stop("Choose one ZIP file per sample.")
        zip_parts <- xs_read_sample_zips(keep_upload_ext(input$sample_zip_files, TRUE),
                                       tempfile("zips_", tmpdir = session_dir))
        one <- function(k) unlist(lapply(zip_parts, `[[`, k))
        uploaded <- list(counts = one("counts"), metadata = one("metadata"),
          images = one("images"), transform = one("transform"),
          boundaries = one("boundaries"), molecules = one("molecules"))
      }
      # Built-in examples: the sample ZIPs and sample_manifest.csv of the upload
      # example (dist/ = SpatioProfiler_upload_examples/XeniumFlow), read exactly as an
      # upload in "One ZIP per sample" mode
      example_set <- NULL
      if (input$data_source %in% c("condition_example", "image_example")) {
        example_set <- xs_example_zip_set(input$data_source)
        zip_parts <- xs_read_sample_zips(example_set$zips, tempfile("example_zips_", tmpdir = session_dir))
        one <- function(k) unlist(lapply(zip_parts, `[[`, k))
        uploaded <- list(counts = one("counts"), metadata = one("metadata"),
          images = one("images"), transform = one("transform"),
          boundaries = one("boundaries"), molecules = one("molecules"))
      }
      if (identical(input$data_source, "rds")) uploaded$rds <- keep_upload_ext(input$rds_upload)
      mapping <- if (!is.null(example_set)) example_set$mapping else isolate(upload_map())
      # Check the sample / condition grid before starting the background load.
      extras_by_sample <- NULL
      if ((identical(input$data_source, "upload") || !is.null(example_set)) && length(uploaded$counts)) {
        if (is.null(mapping)) stop("Choose matching count and metadata files, then fill in the sample / condition grid.")
        xs_validate_sample_info(mapping, length(uploaded$counts))
        extras <- uploaded[c("images", "transform", "boundaries", "molecules")]
        if (length(zip_parts) > 1L) {
          # several sample ZIPs: each sample keeps the optional files of its own ZIP
          extras_by_sample <- lapply(zip_parts, function(z) z[c("images", "transform", "boundaries", "molecules")])
        } else if (length(uploaded$counts) > 1L || length(uploaded$metadata) > 1L) {
          # several samples: each optional file goes to the sample its name starts with
          if (any(lengths(extras) > 0L))
            extras_by_sample <- xs_upload_extras_by_sample(mapping$sample, input$counts_file$name, extras)
        } else {
          many <- names(extras)[names(extras) != "images" & lengths(extras) > 1L]
          if (length(many)) stop("One sample takes one ", paste(many, collapse = ", "), " file.")
        }
      }
      run_job("load", "Loading Xenium data",
        function(tick) {
          tick("Preparing the data source", .02)
          src <- input$data_source %||% "condition_example"
          tick(if (nzchar(example_name)) paste0("Reading the example sample ZIPs: ", example_name) else
            "Checking the selected input", .04)
          if (src == "rds") {
            if (is.null(input$rds_upload)) stop("Choose a trusted XeniumFlow RDS file.")
            ds <- xs_resume_rds(uploaded$rds); tick()
          } else {
            if (!length(uploaded$counts) || !length(uploaded$metadata))
              stop("Upload both cell-by-gene counts and cell metadata (or one ZIP per sample) before loading.")
            counts <- uploaded$counts; tick()
            metadata <- uploaded$metadata; tick()
            images <- uploaded$images
            transform <- uploaded$transform
            boundaries <- uploaded$boundaries
            molecules <- uploaded$molecules; tick()
            if (is.null(mapping))
              stop("Review and complete the sample/condition mapping before loading.")
            mapping <- xs_validate_sample_info(mapping, length(counts))
            if (length(counts) > 1L || length(metadata) > 1L) {
              if (length(extras_by_sample)) {
                # each sample read with its own image, transform, boundaries and transcripts
                parts <- lapply(seq_along(counts), function(i) {
                  e <- extras_by_sample[[i]]
                  xs_load_dataset(counts[[i]], metadata[[i]], e$images, e$transform, e$molecules, e$boundaries,
                    pixel_size = input$image_pixel_size %||% 0.2125, max_molecules = input$max_molecules %||% 250000L,
                    dataset_name = mapping$sample[i])
                })
                ds <- xs_combine_datasets(parts, mapping, if (nzchar(example_name)) example_name else "Uploaded multi-sample Xenium")
              } else {
                ds <- xs_load_multiple_datasets(counts, metadata, mapping)
              }
            } else {
              ds <- xs_load_dataset(
                counts, metadata, images, transform, molecules, boundaries,
                pixel_size = input$image_pixel_size %||% 0.2125,
                max_molecules = input$max_molecules %||% 250000L,
                dataset_name = if (nzchar(example_name)) example_name else paste0("Uploaded Xenium: ", names(uploaded$counts)[[1]])
              )
              ds <- xs_attach_sample_metadata(ds, mapping)
            }
            tick(); tick()
          }
          if (nzchar(example_note)) ds$example_note <- example_note
          ds
        }, function(ds) {
      rv$dataset <- ds
      reset_downstream("load")
      rv$annotation <- ds$object@misc$xs_annotation_table
      xs_stage_set(shared, "qc", 0, "Ready — set thresholds and Apply QC", "idle")
      # next step: Quality Control (only when the user is still on Data Upload)
      if (identical(isolate(input$tabs), "data")) updateTabItems(session, "tabs", "qc")
      showNotification("Dataset loaded. Review the QC plots on Quality Control, set the thresholds and click Apply QC. Sample groups can still be edited on Data Upload.",
                       type = "message", duration = 10)
      }, extra = list(uploaded = uploaded, mapping = mapping, extras_by_sample = extras_by_sample,
        example_name = example_set$label %||% "", example_note = example_set$note %||% ""),
      fields = c("data_source", "upload_mode", "sample_zip_files", "rds_upload", "counts_file", "metadata_file",
        "image_files", "transform_file", "boundary_file", "molecule_file"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })

  observeEvent(input$run_qc, {
    req(rv$dataset)
    tryCatch({
      run_job("qc", "Quality control",
        function(tick) {
          tick(); tick()
          ds <- xs_filter_qc(
            rv$dataset, min_counts = input$qc_min_counts,
            min_features = input$qc_min_features,
            max_counts = input$qc_max_counts,
            min_volume = input$qc_min_volume, max_volume = input$qc_max_volume,
            max_negative = input$qc_max_negative %||% 100,
            max_features = input$qc_max_features,
            max_mito = input$qc_max_mito
          )
          tick(); tick(); ds
        }, function(ds) {
      rv$dataset <- ds
      reset_downstream("qc")
      showNotification(paste(format(ncol(rv$dataset$object), big.mark = ","),
                             "cells retained."), type = "message")
      }, fields = c("qc_min_counts", "qc_min_features", "qc_max_counts", "qc_max_features",
                    "qc_max_mito", "qc_min_volume", "qc_max_volume", "qc_max_negative"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })

  output$dataset_status <- renderUI({
    if (is.null(rv$dataset)) return(div(class = "xs-empty", icon("database"),
      tags$p("No dataset loaded.")))
    ds <- rv$dataset; md <- ds$object[[]]
    tagList(
      tags$div(class = "xs-status-good", icon("circle-check"), " Dataset ready"),
      tags$p(tags$b(ds$source)),
      tags$p(paste(length(unique(md$sample %||% "sample_1")), "sample(s);",
                   length(unique(md$condition %||% "not specified")), "condition level(s)")),
      tags$p("Organism: ", tags$b(tools::toTitleCase(ds$species %||%
        ds$object@misc$xs_species %||% "not specified"))),
      if (!is.null(ds$example_note))
        tags$div(class = "callout callout-warning", tags$b("Example scope: "), ds$example_note)
    )
  })
  output$qc_dataset_note <- renderUI({
    if (is.null(rv$dataset)) return(tags$div(class = "callout callout-warning",
      icon("triangle-exclamation"), " No dataset is loaded yet. Open ", tags$b("Data Upload"),
      ", choose the data and click ", tags$b("Load dataset", .noWS = "after"), "."))
    ds <- rv$dataset
    n_all <- ncol(ds$raw_object %||% ds$object); n_now <- ncol(ds$object)
    applied <- !is.null(ds$qc_keep)
    tags$p(tags$b(format(n_now, big.mark = ",")), " cells in the current dataset",
      if (applied) paste0(" (QC applied: ", format(n_all - n_now, big.mark = ","), " of ",
        format(n_all, big.mark = ","), " cells excluded).") else
        tagList(tags$span(style = "font-weight:700; color:#d9480f;", .noWS = c("after", "inside"),
                          icon("triangle-exclamation"), "(QC not applied yet)"), "."))
  })
  output$dataset_summary <- renderTable({
    req(rv$dataset); ds <- rv$dataset; md <- ds$object[[]]
    context_count <- sum(vapply(ds$context_images %||% list(), function(x) {
      if (is.null(x$data) || !nrow(x$data)) return(0L)
      if ("sample" %in% names(x$data)) length(unique(x$data$sample)) else 1L
    }, integer(1)))
    data.frame(
      Metric = c("Cells", "Genes", "Microscopy images", "Derived image contexts",
                 "Boundaries", "Molecules"),
      Value = c(ncol(ds$object), nrow(ds$object), length(ds$images),
                context_count,
                if (is.null(ds$boundaries)) 0 else nrow(ds$boundaries),
                if (is.null(ds$molecules)) 0 else nrow(ds$molecules))
    )
  }, striped = TRUE, bordered = FALSE)

  sample_mapping_fun <- function() {
    if (is.null(rv$dataset)) return(NULL)
    counts <- xs_sample_mapping(rv$dataset$object)
    manifest <- rv$dataset$sample_manifest %||% rv$dataset$object@misc$xs_sample_manifest
    if (is.null(manifest) || !nrow(manifest)) return(counts)
    manifest <- as.data.frame(manifest, stringsAsFactors = FALSE, check.names = FALSE)
    manifest$cells <- counts$cells[match(manifest$sample, counts$sample)]
    manifest
  }
  loaded_mapping <- reactiveVal(NULL)
  observeEvent(rv$dataset, priority = 10, {
    if (is.null(rv$dataset)) return()
    # an error here would end the browser session, so it is reported instead
    z <- tryCatch(sample_mapping_fun(), error = function(e) {
      showNotification(paste("Sample table:", conditionMessage(e)), type = "warning"); NULL })
    if (is.null(z) || !nrow(z)) return()
    for (field in c("batch", "donor")) if (!field %in% names(z)) z[[field]] <- ""
    z <- z[, c("sample", "condition", "batch", "donor"), drop = FALSE]
    z[] <- lapply(z, function(v) { v <- as.character(v); v[is.na(v)] <- ""; v })
    loaded_mapping(z)
  })
  # Drawn again when a dataset is loaded or groups are applied; edits update
  # the data in place.
  loaded_map_proxy <- DT::dataTableProxy("loaded_map_editor")
  output$loaded_map_editor <- renderDT({
    rv$dataset
    z <- isolate(loaded_mapping())
    validate(need(!is.null(z), "Load a dataset first; its samples then appear here to edit."))
    datatable(z, rownames = FALSE, selection = "none", class = "cell-border compact",
      editable = list(target = "cell", disable = list(columns = 0L)),
      options = list(dom = "t", ordering = FALSE, scrollX = TRUE, paging = FALSE,
        columnDefs = list(list(className = "davis-locked", targets = 0L))))
  }, server = FALSE)
  observeEvent(input$loaded_map_editor_cell_edit, {
    z <- isolate(loaded_mapping()); e <- input$loaded_map_editor_cell_edit
    if (is.null(z) || e$row < 1 || e$row > nrow(z) || !e$col %in% 1:3) return()
    z[e$row, e$col + 1L] <- trimws(as.character(e$value)); loaded_mapping(z)
  })
  observeEvent(input$apply_sample_groups, {
    req(rv$dataset, loaded_mapping())
    tryCatch({
      rv$dataset <- xs_assign_groups(rv$dataset, loaded_mapping())
      reset_downstream("cluster")
      showNotification("Sample groups updated. Group-dependent results were cleared.", type = "message")
    }, error = function(e) showNotification(conditionMessage(e), type = "error"))
  })

  # Preserve valid user choices when metadata is added (annotation, niches,
  # trajectory). Reset ROI bounds only on a new load or changed cell subset.
  choice <- function(value, choices, default = choices[1]) {
    if (length(value) == 1L && !is.na(value) && value %in% choices) value else
      if (length(default) && !is.na(default[1]) && default[1] %in% choices) default[1] else character()
  }
  control_dataset_key <- NULL
  grouping_cluster_key <- NULL
  # Keep controls synchronized with the current dataset/object.
  observe({
    req(rv$dataset); obj <- rv$dataset$object; md <- obj[[]]
    genes <- rownames(obj); meta <- names(md)
    groups <- meta[vapply(md, function(x) is.factor(x) || is.character(x), logical(1))]
    current_clusters <- if ("seurat_clusters" %in% meta)
      list(loaded_at = rv$dataset$loaded_at, labels = as.character(md$seurat_clusters)) else NULL
    use_cluster_defaults <- !is.null(current_clusters) && !identical(current_clusters, grouping_cluster_key)
    grouping_cluster_key <<- current_clusters
    group_selection <- function(id) if (use_cluster_defaults) "seurat_clusters" else isolate(input[[id]])
    if ("seurat_clusters" %in% meta) groups <- c("seurat_clusters", setdiff(groups, "seurat_clusters"))
    group_choices <- xs_grouping_choices(obj)
    channels <- c(names(rv$dataset$images), names(rv$dataset$context_images %||% list()))
    updateSelectInput(session, "spatial_channel", choices = c("All samples — matching images" = "", channels),
                      selected = choice(isolate(input$spatial_channel), c("", channels), ""))
    updateSelectInput(session, "spatial_group", choices = group_choices,
                      selected = choice(group_selection("spatial_group"), groups,
                        if ("seurat_clusters" %in% groups) "seurat_clusters" else groups[1]))
    cluster_display <- c("Seurat cluster" = "seurat_clusters", "Annotated cell type" = "xs_cell_type")
    cluster_display <- cluster_display[cluster_display %in% meta]
    updateSelectInput(session, "cluster_group_by", choices = cluster_display,
      selected = choice(isolate(input$cluster_group_by), unname(cluster_display), "seurat_clusters"))
    updateSelectInput(session, "cluster_split_by", choices = c("None" = "", intersect(c("sample", "condition"), groups)),
      selected = choice(isolate(input$cluster_split_by), c("", unname(group_choices)), ""))
    # Gene Plots group.by: clusters, cell types and experimental groups only
    gene_group_choices <- group_choices[group_choices %in%
      c("seurat_clusters", "xs_cell_type", "xs_niche", "condition", "sample", "batch", "donor")]
    updateSelectInput(session, "gene_group_by", choices = gene_group_choices,
      selected = choice(group_selection("gene_group_by"), unname(gene_group_choices),
                        if ("seurat_clusters" %in% groups) "seurat_clusters" else
                          if ("condition" %in% groups) "condition" else groups[1]))
    updateTextAreaInput(session, "gene_list_text",
      placeholder = paste(head(genes, 4L), collapse = ", "))
    identity_sources <- intersect(c("seurat_clusters", "xs_cell_type"), groups)
    identity_choices <- stats::setNames(identity_sources,
      c(seurat_clusters = "Seurat clusters", xs_cell_type = "Annotated cell types")[identity_sources])
    for (id in c("trajectory_group", "enrich_identity_source",
                 "gsea_identity_source", "pathway_identity_source",
                 "markers_group_by", "condition_identity"))
      updateSelectInput(session, id, choices = identity_choices,
        selected = choice(isolate(input[[id]]), identity_sources,
                          if ("seurat_clusters" %in% identity_sources) "seurat_clusters" else identity_sources[1]))
    updateSelectizeInput(session, "spatial_feature",
                         choices = c(stats::setNames("", ""), genes),
                         selected = choice(isolate(input$spatial_feature), c("", genes), ""), server = TRUE)
    molecule_choices <- if (is.null(rv$dataset$molecules)) character() else
      sort(unique(rv$dataset$molecules$gene))
    updateSelectizeInput(session, "molecule_genes", choices = molecule_choices,
      selected = intersect(isolate(input$molecule_genes), molecule_choices), server = TRUE)
    qc_choices <- intersect(c("nCount_Xenium", "nFeature_Xenium", "percent_mito",
                              "cell_area", "nucleus_area", "negative_control_pct", "nuclear_transcript_fraction", "nucleus_area_fraction", "DAPI_raw", "DAPI_high_pass",
                              "PolyT_raw", "PolyT_high_pass"), meta)
    qc_choices <- qc_choices[vapply(md[qc_choices], function(x)
      is.numeric(x) && any(is.finite(x)), logical(1))]
    qc_selected <- isolate(input$qc_spatial_metric)
    if (is.null(qc_selected) || !qc_selected %in% qc_choices)
      qc_selected <- if ("DAPI_raw" %in% qc_choices) "DAPI_raw" else qc_choices[1]
    updateSelectInput(session, "qc_spatial_metric", choices = qc_choices,
                      selected = qc_selected)
    niche_groups <- intersect(c("seurat_clusters", "xs_cell_type", "condition", "sample"), meta)
    updateSelectInput(session, "niche_group", choices = niche_groups,
                      selected = choice(group_selection("niche_group"), niche_groups))
    lr_groups <- XS_CELLCHAT_GROUPS[XS_CELLCHAT_GROUPS %in% meta]
    if ("xs_roi" %in% lr_groups && !length(xs_roi_saved_labels(obj))) lr_groups <- lr_groups[lr_groups != "xs_roi"]
    updateSelectInput(session, "lr_group", choices = lr_groups,
                      selected = choice(group_selection("lr_group"), unname(lr_groups)))
    updateSelectInput(session, "neighborhood_group", choices = groups,
                      selected = choice(group_selection("neighborhood_group"), groups, niche_groups[1]))
    if (use_cluster_defaults) updateSelectInput(session, "roi_group", selected = "seurat_clusters")
    cond_cols <- groups[vapply(md[groups], function(x) length(unique(x)) >= 2L, logical(1))]
    selected_condition <- isolate(input$condition_column)
    if (is.null(selected_condition) || !selected_condition %in% cond_cols)
      selected_condition <- if ("condition" %in% cond_cols) "condition" else cond_cols[1]
    updateSelectInput(session, "condition_column", choices = cond_cols,
                      selected = selected_condition)
    batch_cols <- intersect(c("sample", "batch", "donor", "condition", "accession"), cond_cols)
    batch_cols <- c(batch_cols, setdiff(cond_cols, c(batch_cols, "seurat_clusters", "xs_cell_type")))
    updateSelectInput(session, "norm_batch", choices = batch_cols,
                      selected = choice(isolate(input$norm_batch), batch_cols, "sample"))
    selected_sample <- isolate(input$condition_sample_col)
    if (is.null(selected_sample) || !selected_sample %in% groups)
      selected_sample <- if ("sample" %in% groups) "sample" else groups[1]
    updateSelectInput(session, "condition_sample_col", choices = groups,
                      selected = selected_sample)
    selected_block <- isolate(input$condition_block_col) %||% ""
    if (!selected_block %in% groups) selected_block <- ""
    updateSelectInput(session, "condition_block_col", choices = c("None" = "", groups),
                      selected = selected_block)
    # marker_cluster, condition_cluster and gene_clusters: see the observers below
    dataset_key <- list(source = rv$dataset$source, loaded_at = rv$dataset$loaded_at,
                        cells = colnames(obj))
    if (!identical(control_dataset_key, dataset_key)) {
      control_dataset_key <<- dataset_key
      species <- rv$dataset$species %||% obj@misc$xs_species %||% "mouse"
      species <- tryCatch(xs_normalize_species(species)[1], error = function(e) "mouse")
      for (id in c("annotation_species", "gpt_species", "enrich_species",
                   "gsea_species", "pathway_species"))
        updateSelectInput(session, id, selected = species)
      xr <- range(md$center_x, na.rm = TRUE); yr <- range(md$center_y, na.rm = TRUE)
      updateNumericInput(session, "crop_xmin", value = xr[1]); updateNumericInput(session, "crop_xmax", value = xr[2])
      updateNumericInput(session, "crop_ymin", value = yr[1]); updateNumericInput(session, "crop_ymax", value = yr[2])
    }
  })

  observe({
    req(rv$dataset, input$condition_column)
    req(input$condition_column %in% names(rv$dataset$object[[]]))
    vals <- unique(as.character(rv$dataset$object[[input$condition_column, drop = TRUE]]))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    treatment <- isolate(input$condition_1)
    control <- isolate(input$condition_2)
    if (is.null(treatment) || !treatment %in% vals)
      treatment <- if ("Treatment" %in% vals) "Treatment" else vals[min(2, length(vals))]
    if (is.null(control) || !control %in% vals)
      control <- if ("Control" %in% vals) "Control" else vals[1]
    updateSelectInput(session, "condition_1", choices = vals, selected = treatment)
    updateSelectInput(session, "condition_2", choices = vals, selected = control)
  })

  # Levels for the marker volcano: the clusters / cell types of the current markers.
  observe({
    req(rv$dataset); md <- rv$dataset$object[[]]; m <- rv$markers
    cls <- if (!is.null(m) && nrow(m)) xs_natural_levels(m$cluster) else
      if ("seurat_clusters" %in% names(md)) xs_natural_levels(md$seurat_clusters) else character()
    updateSelectInput(session, "marker_cluster", choices = cls,
                      selected = choice(isolate(input$marker_cluster), cls))
  })
  # Condition comparison within one Seurat cluster or annotated cell type.
  observe({
    req(rv$dataset); md <- rv$dataset$object[[]]
    col <- input$condition_identity %||% "seurat_clusters"
    cls <- if (col %in% names(md)) xs_natural_levels(md[[col]]) else character()
    updateSelectInput(session, "condition_cluster", choices = c("All cells", cls),
                      selected = choice(isolate(input$condition_cluster), c("All cells", cls), "All cells"))
  })
  # Clusters / cell types offered on Gene Plots for the selected grouping.
  observe({
    req(rv$dataset)
    vals <- metadata_levels(input$gene_group_by)
    keep <- intersect(isolate(input$gene_clusters) %||% character(), vals)
    updateSelectizeInput(session, "gene_clusters", choices = vals, selected = keep)
  })
  metadata_levels <- function(field) {
    if (is.null(rv$dataset) || is.null(field) || !nzchar(field) ||
        !field %in% names(rv$dataset$object[[]])) return(character())
    z <- as.character(rv$dataset$object[[field, drop = TRUE]])
    xs_natural_levels(z)
  }
  observe({
    vals <- metadata_levels(input$gene_group_by)
    first <- choice(isolate(input$gene_ident_1), vals,
      if ("Treatment" %in% vals) "Treatment" else vals[min(2L, length(vals))])
    second <- choice(isolate(input$gene_ident_2), vals,
      if ("Control" %in% vals) "Control" else vals[1])
    updateSelectInput(session, "gene_ident_1", choices = vals, selected = first)
    updateSelectInput(session, "gene_ident_2", choices = vals, selected = second)
  })
  # root clusters: the groups of the learned trajectory (or of the selected method)
  observe({
    source <- rv$trajectory_model$group_by %||% input$trajectory_group %||%
      if (!is.null(rv$dataset) && "seurat_clusters" %in% names(rv$dataset$object[[]]))
        "seurat_clusters" else ""
    vals <- metadata_levels(source)
    updateSelectInput(session, "trajectory_root", choices = vals,
      selected = choice(isolate(input$trajectory_root), vals))
  })
  for (prefix in c("enrich", "gsea", "pathway")) local({
    p <- prefix
    observe({
      source <- input[[paste0(p, "_identity_source")]]
      vals <- metadata_levels(source)
      selected <- intersect(isolate(input[[paste0(p, "_identities")]]), vals)
      if (!length(selected) && length(vals)) selected <- vals[1]
      updateSelectizeInput(session, paste0(p, "_identities"), choices = vals,
                           selected = selected, server = TRUE)
    })
  })

  observeEvent(input$reset_crop, {
    req(rv$dataset); md <- rv$dataset$object[[]]
    xr <- range(md$center_x, na.rm = TRUE); yr <- range(md$center_y, na.rm = TRUE)
    updateNumericInput(session, "crop_xmin", value = xr[1]); updateNumericInput(session, "crop_xmax", value = xr[2])
    updateNumericInput(session, "crop_ymin", value = yr[1]); updateNumericInput(session, "crop_ymax", value = yr[2])
  })

  # QC exports
  xs_plot_box_server("qc_violin", function() if (!is.null(rv$dataset))
    xs_qc_violin_plot(rv$dataset$object, isTRUE(input$qc_violin_points)),
    registry, "QC_Seurat_violins", "Quality_Control",
    default_width = 12, default_height = 7)
  xs_plot_box_server("qc_hist", function() if (!is.null(rv$dataset)) xs_qc_hist_plot(rv$dataset$object),
                     registry, "QC_transcript_distribution", "Quality_Control")
  xs_plot_box_server("qc_scatter", function() if (!is.null(rv$dataset)) xs_qc_scatter_plot(rv$dataset$object),
                     registry, "QC_relationships", "Quality_Control")
  xs_plot_box_server("qc_spatial", function() {
    if (is.null(rv$dataset) || is.null(input$qc_spatial_metric) ||
        !nzchar(input$qc_spatial_metric)) return(NULL)
    xs_spatial_plot(rv$dataset, feature = input$qc_spatial_metric,
                    channel = NULL,
                    show_image = TRUE, show_boundaries = FALSE,
                    title = paste("Spatial QC:", input$qc_spatial_metric), split_by = "condition")
  }, registry, "QC_spatial_metric", "Quality_Control", default_width = 12,
  default_height = 7)
  xs_table_box_server("qc_table", function() if (!is.null(rv$dataset)) xs_qc_metrics(rv$dataset$object),
                      registry, "Per_cell_QC", "Quality_Control")
  xs_table_box_server("sample_mapping_table", sample_mapping_fun, registry,
                      "Sample_condition_mapping", "Data_Upload")

  # Preprocessing
  observeEvent(input$run_preprocess, {
    req(rv$dataset)
    tryCatch({
      run_job("preprocess", "Normalization and PCA",
        function(tick) {
          tick("Select retained cells")
          # Rebuild from the selected raw cells so old clusters, UMAPs and
          # annotations cannot survive a change of normalization/PCA.
          base <- subset(rv$dataset$raw_object,
                         cells = colnames(rv$dataset$object))
          o <- xs_preprocess(base, input$norm_method,
                             input$n_variable, input$n_pcs, input$scale_all,
                             progress = function(label) tick(label),
                             integration = input$norm_integration %||% "none",
                             batch_col = input$norm_batch %||% "sample")
          o
        }, function(obj) {
          rv$dataset$object <- obj; reset_downstream("preprocess")
        }, fields = c("norm_method", "n_variable", "n_pcs", "scale_all", "norm_integration", "norm_batch"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$preprocess_summary <- renderText({
    req(rv$dataset); obj <- rv$dataset$object
    if (!"pca" %in% names(obj@reductions)) return("PCA has not been run.")
    paste("Normalization:", obj@misc$xs_normalization %||% "unknown", "\n",
          "Feature selection:", obj@misc$xs_feature_selection %||% "unknown", "\n",
          "Variable genes:", length(VariableFeatures(obj)), "\n",
          "Genes used for PCA:", length(obj@misc$xs_pca_features), "\n",
          "PCs:", ncol(Embeddings(obj, "pca")), "\n",
          "Integration:", obj@misc$davis_integration %||% "none",
          if (!identical(davis_reduction(obj), "pca")) paste0("(clustering uses the '", davis_reduction(obj), "' reduction)") else "")
  })
  pca_elbow_fun <- function() {
    if (is.null(rv$dataset) || !"pca" %in% names(rv$dataset$object@reductions)) return(NULL)
    sd <- Stdev(rv$dataset$object, "pca")
    ggplot(data.frame(PC = seq_along(sd), SD = sd), aes(PC, SD)) +
      geom_line(color = "#18a6a6") + geom_point(color = "#e05263") +
      theme_classic() + labs(title = "PCA elbow", y = "Standard deviation")
  }
  pca_loading_fun <- function() {
    if (is.null(rv$dataset) || !"pca" %in% names(rv$dataset$object@reductions)) return(NULL)
    ld <- Loadings(rv$dataset$object, "pca")[, 1]
    z <- head(sort(abs(ld), decreasing = TRUE), 25)
    d <- data.frame(gene = factor(names(z), levels = rev(names(z))), loading = ld[names(z)])
    ggplot(d, aes(gene, loading, fill = loading > 0)) + geom_col(show.legend = FALSE) +
      coord_flip() + scale_fill_manual(values = c("#527aa3", "#e05263")) +
      theme_classic() + labs(title = "PC1 loadings", x = NULL)
  }
  xs_plot_box_server("pca_elbow", pca_elbow_fun, registry, "PCA_elbow", "Preprocessing")
  xs_plot_box_server("pca_scatter", function() if (!is.null(rv$dataset))
    xs_pca_plot(rv$dataset$object, input$pca_group %||% "sample"),
    registry, "PCA_scatter", "Preprocessing")
  xs_plot_box_server("pca_loadings", pca_loading_fun, registry, "PCA_loadings", "Preprocessing")

  # Clustering
  observeEvent(input$run_doublet_screen, {
    req(rv$dataset)
    tryCatch({
      if (!isTRUE(input$doublet_consent)) stop("Acknowledge the exploratory Xenium limitations first.")
      run_job("doublets", "Exploratory mixed-cell screen", function(tick)
        xs_doublet_screen(rv$dataset$object, input$doublet_rate,
          progress = function(frac, label) tick(label, frac)),
        function(z) {
          rv$doublets <- z; rv$doublet_map <- NULL; rv$doublet_removed <- NULL
          # cells before the removal: a light per-cell snapshot (not a copy of the object)
          rv$doublet_before <- xs_doublet_snapshot(rv$dataset$object, z); rv$doublet_after <- NULL
        },
        fields = c("doublet_rate", "doublet_consent"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error"))
  })
  output$doublet_review_table <- renderDT({
    validate(need(!is.null(rv$doublets),
      "Run the optional mixed-cell screen first (left panel); the screened cells are listed here for review."))
    z <- rv$doublets
    score_col <- match("score", names(z)) - 1L
    dt <- datatable(z, rownames = FALSE, selection = "multiple", class = "display nowrap",
      options = list(pageLength = 10, scrollX = TRUE, lengthMenu = c(10, 25, 50, 100),
        order = if (!is.na(score_col)) list(list(score_col, "desc")) else list()))
    if (!is.na(score_col)) dt <- DT::formatRound(dt, "score", 4)
    dt
  })
  doublet_proxy <- DT::dataTableProxy("doublet_review_table")
  observeEvent(input$doublet_select_flagged, {
    z <- rv$doublets
    if (is.null(z)) {
      showNotification("Run the optional mixed-cell screen first.", type = "warning")
      return()
    }
    idx <- which(tolower(as.character(z$flag)) == "doublet")
    if (!length(idx)) {
      showNotification("No cells were flagged as doublet; select rows by hand if needed.", type = "message")
      return()
    }
    DT::selectRows(doublet_proxy, idx)
    showNotification(sprintf("%s flagged cells selected. Review them before removal.",
      format(length(idx), big.mark = ",")), type = "message")
  })
  observeEvent(input$doublet_clear_selection, DT::selectRows(doublet_proxy, NULL))
  output$doublet_selection_summary <- renderUI({
    z <- rv$doublets
    if (is.null(z)) return(NULL)
    idx <- input$doublet_review_table_rows_selected
    n_flag <- sum(tolower(as.character(z$flag)) == "doublet")
    n_sel_flag <- sum(tolower(as.character(z$flag[idx])) == "doublet")
    tags$p(class = "xs-help", tags$b(sprintf("%s of %s cells selected", format(length(idx), big.mark = ","),
      format(nrow(z), big.mark = ","))),
      sprintf(" (%s of the %s flagged cells).", format(n_sel_flag, big.mark = ","), format(n_flag, big.mark = ",")))
  })
  observeEvent(input$remove_doublets, {
    req(rv$dataset)
    tryCatch({
      if (is.null(rv$doublets)) stop("Run the optional mixed-cell screen first, then select the cells to remove.")
      selected <- rv$doublets$cell[input$doublet_review_table_rows_selected]
      if (!length(selected))
        stop("No cells are selected. In the Mixed-cell review table, click the rows to remove or click Select all flagged cells, then try again.")
      if (!isTRUE(input$doublet_remove_confirm)) stop("Tick 'Remove my selected cells and rerun preprocessing / clustering' first.")
      run_job("doublets", "Remove reviewed cells and recluster", function(tick)
        xs_remove_reviewed_cells(rv$dataset, rv$doublets, selected,
          function(frac, label) tick(label, frac)), function(z) {
            before <- isolate(rv$doublet_before)
            rv$dataset <- z$dataset; reset_downstream("cluster")
            rv$doublet_map <- z$mapping; rv$doublet_removed <- z$removed
            rv$doublets <- NULL
            if (!is.null(before)) before$removal <- ifelse(before$cell %in% selected, "Removed", "Kept")
            rv$doublet_before <- before
            rv$doublet_after <- xs_doublet_snapshot(z$dataset$object, z$removed, before = before)
          }, extra = list(selected = selected))
    }, error = function(e) showNotification(conditionMessage(e), type = "error"))
  })
  xs_table_box_server("doublet_table", function() rv$doublets, registry, "Mixture_screen", "Doublet_Review")
  xs_table_box_server("doublet_cluster_map", function() rv$doublet_map, registry, "Cluster_correspondence", "Doublet_Review")
  xs_table_box_server("doublet_removed", function() rv$doublet_removed, registry, "Reviewed_removed_cells", "Doublet_Review")
  # Before / after views: UMAP and tissue, coloured and split by any grouping
  observe({
    snaps <- list(rv$doublet_before, rv$doublet_after)
    snaps <- snaps[!vapply(snaps, is.null, logical(1))]
    obj <- if (is.null(rv$dataset)) NULL else rv$dataset$object
    gc <- if (is.null(obj)) character() else xs_grouping_choices(obj)
    cols <- unique(unlist(lapply(snaps, names)))
    colour <- c("Doublet call" = "doublet_call", "Removed / kept" = "removal",
                "Seurat cluster (before removal)" = "xs_cluster_before_removal", gc, "Mixed-cell score" = "doublet_score")
    colour <- colour[!duplicated(colour)]
    if (length(cols)) colour <- colour[colour %in% cols]
    if (!length(colour)) colour <- c("Doublet call" = "doublet_call", "Seurat cluster" = "seurat_clusters")
    split <- c("None" = "none", gc[gc %in% c("condition", "sample", "batch", "donor")])
    updateSelectInput(session, "doublet_color_by", choices = colour,
      selected = if (isolate(input$doublet_color_by) %in% colour) isolate(input$doublet_color_by) else colour[[1]])
    updateSelectInput(session, "doublet_split_by", choices = split,
      selected = if (isolate(input$doublet_split_by) %in% split) isolate(input$doublet_split_by) else "none")
  })
  doublet_view <- function(when, kind) function() {
    snap <- rv[[paste0("doublet_", when)]]
    if (is.null(snap)) return(NULL)
    davis_snapshot_plot(snap, kind, input$doublet_color_by %||% "doublet_call", input$doublet_split_by %||% "none",
      title = paste(if (kind == "umap") "UMAP" else "Tissue", if (when == "before") "before" else "after", "doublet removal",
                    sprintf("(%s cells)", format(nrow(snap), big.mark = ","))))
  }
  xs_plot_box_server("doublet_umap_before", doublet_view("before", "umap"), registry, "UMAP_before_doublet_removal", "Doublet_Review")
  xs_plot_box_server("doublet_umap_after", doublet_view("after", "umap"), registry, "UMAP_after_doublet_removal", "Doublet_Review")
  xs_plot_box_server("doublet_spatial_before", doublet_view("before", "spatial"), registry, "Tissue_before_doublet_removal", "Doublet_Review")
  xs_plot_box_server("doublet_spatial_after", doublet_view("after", "spatial"), registry, "Tissue_after_doublet_removal", "Doublet_Review")
  xs_table_box_server("doublet_counts", function() {
    if (is.null(rv$doublet_before) || is.null(rv$doublet_after)) return(NULL)
    davis_snapshot_counts(rv$doublet_before, rv$doublet_after, "seurat_clusters", "xs_cluster_before_removal")
  }, registry, "Cells_before_and_after_removal", "Doublet_Review")
  # per-cell tables (ZIP only): every screened cell before, and every cell kept after the removal
  registry$tables[["Cells_before_doublet_removal"]] <- list(key = "Cells_before_doublet_removal", page = "Doublet_Review",
    fun = function() rv$doublet_before)
  registry$tables[["Cells_after_doublet_removal"]] <- list(key = "Cells_after_doublet_removal", page = "Doublet_Review",
    fun = function() rv$doublet_after)
  observeEvent(input$run_cluster, {
    req(rv$dataset)
    tryCatch({
      run_job("cluster", "Clustering and UMAP",
        function(tick) {
          tick("Read PCA coordinates")
          o <- xs_clear_generated_labels(rv$dataset$object)
          o <- xs_cluster(o, input$cluster_dims, input$cluster_resolution,
                          input$cluster_k, input$umap_min_dist,
                          progress = function(label) tick(label),
                          algorithm = as.integer(input$cluster_algorithm %||% "1"),
                          sketch_cells = if (isTRUE(input$cluster_sketch)) input$cluster_sketch_cells else 0L)
          o
        }, function(obj) {
          rv$dataset$object <- obj; reset_downstream("cluster")
        }, fields = c("cluster_dims", "cluster_resolution", "cluster_k", "cluster_algorithm", "umap_min_dist",
                      "cluster_sketch", "cluster_sketch_cells"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$cluster_summary <- renderUI({
    req(rv$dataset); md <- rv$dataset$object[[]]
    if (!"seurat_clusters" %in% names(md)) return(tags$p("Clustering has not been run."))
    tagList(tags$h3(length(unique(md$seurat_clusters)), " clusters"),
            tags$p(paste(format(nrow(md), big.mark = ","), "cells embedded.")))
  })
  cluster_table_fun <- function() {
    if (is.null(rv$dataset) || is.null(input$cluster_group_by)) return(NULL)
    xs_abundance_table(rv$dataset$object, input$cluster_group_by,
                       input$cluster_split_by %||% "")
  }
  xs_plot_box_server("umap_clusters", function() if (!is.null(rv$dataset))
    xs_umap_plot(rv$dataset$object, group_by = "seurat_clusters",
      labels = isTRUE(input$cluster_labels),
      split_by = input$cluster_split_by %||% "",
      title = paste("UMAP by", input$cluster_group_by %||% "seurat_clusters")),
    registry, "UMAP_grouped_split", "Clustering")
  xs_plot_box_server("spatial_clusters", function() if (!is.null(rv$dataset) &&
    !is.null(input$cluster_group_by) && input$cluster_group_by %in% names(rv$dataset$object[[]]))
      xs_spatial_plot(rv$dataset, group_by = input$cluster_group_by,
                      labels = isTRUE(input$cluster_labels),
                      title = paste("Spatial", input$cluster_group_by)),
    registry, "Spatial_grouped_cells", "Clustering", default_width = 11)
  xs_table_box_server("cluster_table", cluster_table_fun, registry,
                      "Cluster_abundance", "Clustering")

  # Spatial explorer
  observeEvent(list(input$spatial_group, input$spatial_feature, input$spatial_channel,
    input$show_image, input$image_opacity, input$spatial_point_size,
    input$show_boundaries, input$crop_xmin, input$crop_xmax, input$crop_ymin,
    input$crop_ymax, input$molecule_genes, input$spatial_dark, input$spatial_labels), {
    rv$spatial_plot <- NULL
    xs_stage_set(shared, "spatial", 0, "Ready — render the selected view", "idle")
  }, priority = 10)
  observeEvent(input$render_spatial, {
    req(rv$dataset)
    rv$spatial_plot <- NULL
    tryCatch({
      run_job("spatial", "Rendering spatial view", function(tick) {
          tick(); tick(); tick(); tick()
          crop <- c(input$crop_xmin, input$crop_xmax, input$crop_ymin, input$crop_ymax)
          feature <- input$spatial_feature
          if (is.null(feature) || !nzchar(feature)) feature <- NULL
          p <- xs_spatial_plot(
            rv$dataset, group_by = input$spatial_group, feature = feature,
            channel = if (nzchar(input$spatial_channel %||% "")) input$spatial_channel else NULL,
            show_image = input$show_image,
            image_opacity = input$image_opacity, point_size = input$spatial_point_size,
            show_boundaries = input$show_boundaries, crop = crop,
            molecule_genes = input$molecule_genes, dark = input$spatial_dark,
            labels = isTRUE(input$spatial_labels)
          ); tick(); p
        }, function(p) rv$spatial_plot <- p,
        fields = c("spatial_group", "spatial_feature", "spatial_channel", "show_image",
          "image_opacity", "spatial_point_size", "show_boundaries", "crop_xmin",
          "crop_xmax", "crop_ymin", "crop_ymax", "molecule_genes", "spatial_dark", "spatial_labels"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$image_status <- renderUI({
    req(rv$dataset)
    contexts <- rv$dataset$context_images %||% list()
    if (!nzchar(input$spatial_channel %||% "") && length(rv$dataset$images))
      return(tags$div(class = "callout callout-info",
        "All samples: each tissue section is drawn in its own labeled panel, with a shared physical scale. Control and treatment are separate images, not one combined tissue image."))
    selected <- choice(input$spatial_channel,
      c(names(rv$dataset$images), names(contexts)))
    if (length(selected) && selected %in% names(contexts))
      return(tags$div(class = "callout callout-info",
        tags$b("Derived spatial image context: "), contexts[[selected]]$kind,
        ". This layer is aligned to the matching sample coordinates."))
    if (!length(rv$dataset$images)) return(tags$div(class = "callout callout-warning",
      "No mosaic image or derived context image is attached. Centroid spatial plots remain available."))
    ex <- rv$dataset$extents[[selected]]
    tags$div(class = if (isTRUE(ex$aligned)) "callout callout-success" else "callout callout-warning",
             if (isTRUE(ex$aligned)) "Affine micron-to-pixel transform loaded." else
               "Image has no verified registration; supply a transform before overlaying.")
  })
  output$image_info <- renderTable({
    req(rv$dataset)
    contexts <- rv$dataset$context_images %||% list()
    if (!nzchar(input$spatial_channel %||% "") && length(rv$dataset$images))
      return(do.call(rbind, lapply(names(rv$dataset$images), function(key) {
        im <- rv$dataset$images[[key]]
        data.frame(Sample = im$sample %||% key, Channel = im$name %||% key,
          Original_pixels = paste(im$original_width, "x", im$original_height),
          Preview_pixels = paste(im$width, "x", im$height),
          Registered = isTRUE(rv$dataset$extents[[key]]$aligned))
      })))
    selected <- choice(input$spatial_channel,
      c(names(rv$dataset$images), names(contexts)))
    if (length(selected) && selected %in% names(contexts)) {
      ctx <- contexts[[selected]]
      return(data.frame(
        Property = c("Layer", "Type", "Source field", "Samples", "Raster tiles"),
        Value = c(ctx$name, ctx$kind, ctx$source_field,
                  length(unique(ctx$data$sample)), format(nrow(ctx$data), big.mark = ","))
      ))
    }
    if (!length(rv$dataset$images)) return(NULL)
    im <- rv$dataset$images[[selected]]
    data.frame(Property = c("Channel", "Original pixels", "Preview pixels"),
               Value = c(im$name, paste(im$original_width, "×", im$original_height),
                         paste(im$width, "×", im$height)))
  }, striped = TRUE)
  spatial_cells_fun <- function() {
    if (is.null(rv$dataset)) return(NULL)
    md <- rv$dataset$object[[]]
    data.frame(cell = rownames(md), md, check.names = FALSE, row.names = NULL)
  }
  xs_plot_box_server("spatial_explorer", function() rv$spatial_plot, registry,
                     "Spatial_explorer", "Spatial_Images", 11, 9)
  xs_table_box_server("spatial_cell_table", spatial_cells_fun, registry,
                      "Spatial_cell_metadata", "Spatial_Images")

  # Markers
  observeEvent(list(input$markers_test, input$markers_positive, input$markers_min_pct,
      input$markers_logfc, input$markers_max_cells), {
    rv$markers <- NULL
    xs_stage_set(shared, "markers", 0, "Ready — run the selected marker test", "idle")
  }, priority = 10)
  observeEvent(input$run_markers, {
    req(rv$dataset)
    rv$markers <- NULL
    tryCatch({
      group_by <- input$markers_group_by %||% "seurat_clusters"
      run_job("markers", if (identical(group_by, "xs_cell_type")) "Cell-type markers" else "Cluster markers", function(tick) {
          tick(paste("Find markers for", if (identical(input$markers_group_by, "xs_cell_type"))
            "annotated cell types" else "Seurat clusters"), .2)
          z <- xs_find_markers(rv$dataset$object, input$markers_positive,
                               input$markers_min_pct, input$markers_logfc,
                               if (isTRUE(input$markers_max_cells > 0)) input$markers_max_cells else Inf,
                               group_by = input$markers_group_by %||% "seurat_clusters",
                               test = input$markers_test %||% "wilcox")
          tick("Markers found", .95); z
        }, function(z) rv$markers <- z,
        fields = c("markers_group_by", "markers_test", "markers_positive", "markers_min_pct", "markers_logfc", "markers_max_cells"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$marker_summary <- renderUI({
    if (is.null(rv$markers)) return(tags$p("Run marker analysis to see results."))
    by <- unique(rv$markers$group_by %||% "seurat_clusters")[1]
    tags$p(tags$b(format(nrow(rv$markers), big.mark = ",")), " marker results for ",
           tags$b(if (identical(by, "xs_cell_type")) "annotated cell types" else "Seurat clusters", .noWS = "after"),
           " (", length(unique(rv$markers$cluster)), " groups).")
  })
  marker_heatmap_fun <- function() {
    if (is.null(rv$markers) || !nrow(rv$markers) || is.null(rv$dataset)) return(NULL)
    z <- rv$markers[order(rv$markers$cluster, -rv$markers$avg_log2FC), ]
    gs <- unique(unlist(lapply(split(z, z$cluster), function(x) head(x$gene, 5))))
    gs <- intersect(gs, rownames(rv$dataset$object))
    if (!length(gs)) return(NULL)
    obj <- rv$dataset$object
    scaled <- rownames(SeuratObject::LayerData(obj, layer = "scale.data"))
    if (!all(gs %in% scaled)) obj <- Seurat::ScaleData(obj, features = gs, verbose = FALSE)
    by <- unique(rv$markers$group_by %||% "seurat_clusters")[1]
    if (!by %in% names(obj[[]])) return(NULL)
    obj[[by]] <- factor(as.character(obj[[by, drop = TRUE]]), levels = xs_natural_levels(obj[[by, drop = TRUE]]))
    Seurat::DoHeatmap(obj, features = gs, group.by = by,
                      raster = TRUE) + NoLegend() +
      ggtitle(if (identical(by, "xs_cell_type")) "Top markers per cell type" else "Top markers per cluster")
  }
  xs_plot_box_server("marker_volcano", function() xs_marker_volcano(rv$markers, input$marker_cluster),
                     registry, "Marker_volcano", "Markers_DE")
  xs_plot_box_server("marker_heatmap", marker_heatmap_fun, registry,
                     "Marker_heatmap", "Markers_DE", 11, 9)
  xs_table_box_server("marker_table", function() rv$markers, registry,
                      "All_cluster_markers", "Markers_DE")

  # Gene Plots: cluster-based plots as in VisiumFlow (group.by, clusters, top N
  # marker genes per cluster or a gene list, plot type, split.by) and a direct
  # two-level volcano comparison. The worker only finds genes / statistics; the
  # figure is drawn here from rv$gene_plot (the plot specification).
  observeEvent(list(input$gene_plot_type, input$gene_group_by, input$gene_clusters,
                    input$gene_n_features, input$gene_list_text, input$gene_split_by,
                    input$gene_ident_1, input$gene_ident_2, input$gene_violin_points), {
    rv$gene_plot <- NULL; rv$gene_de <- NULL; rv$gene_table <- NULL; rv$gene_sources <- NULL
    xs_stage_set(shared, "geneplot", 0, "Ready — click Generate plots", "idle")
  }, priority = 10, ignoreInit = TRUE)
  observeEvent(input$run_gene_plot, {
    req(rv$dataset, input$gene_group_by, input$gene_plot_type)
    rv$gene_plot <- NULL; rv$gene_de <- NULL; rv$gene_table <- NULL; rv$gene_sources <- NULL
    tryCatch({
      plot_type <- input$gene_plot_type
      group_by <- input$gene_group_by
      clusters <- intersect(input$gene_clusters %||% character(), metadata_levels(group_by))
      if (identical(plot_type, "volcano")) {
        highlight <- xs_parse_gene_list(input$gene_list_text)
        run_job("geneplot", "Gene volcano comparison", function(tick) {
            tick(paste("Compare", input$gene_ident_1, "versus", input$gene_ident_2), .3)
            de <- xs_two_level_de(rv$dataset$object, input$gene_group_by,
                                  input$gene_ident_1, input$gene_ident_2)
            tick("Publish comparison result", .95)
            de
          }, function(de) {
            rv$gene_de <- de
            rv$gene_plot <- list(type = "volcano", highlight = highlight, genes = highlight,
                                 group_by = group_by)
          }, fields = c("gene_plot_type", "gene_group_by", "gene_ident_1", "gene_ident_2", "gene_list_text"))
        return(invisible())
      }
      mode <- input$gene_n_features %||% "3"
      split <- if (plot_type %in% c("ridge", "spatial")) "" else input$gene_split_by %||% ""
      # Top-N genes use existing markers of the same grouping when available.
      markers <- NULL
      if (!identical(mode, "gene_name_list")) {
        m <- rv$markers
        if (!is.null(m) && nrow(m) && identical(unique(m$group_by %||% "seurat_clusters")[1], group_by)) {
          markers <- m
        } else if (identical(group_by, "xs_cell_type") && !is.null(rv$annotation_markers) &&
                   nrow(rv$annotation_markers)) {
          markers <- rv$annotation_markers
        }
      }
      need_markers <- !identical(mode, "gene_name_list") && is.null(markers)
      run_job("geneplot", "Cluster based gene plots", function(tick) {
          mk <- markers
          if (is.null(mk) && !identical(mode, "gene_name_list")) {
            tick("Find marker genes for the selected grouping (up to 1,000 cells per cluster)", .1)
            mk <- xs_find_markers(rv$dataset$object, TRUE, .1, .25, 1000L, group_by = group_by)
          }
          tick("Select genes", .75)
          sel <- xs_select_plot_genes(rv$dataset$object, mode, input$gene_list_text, mk, clusters)
          tick("Percentage of cells expressing each gene", .85)
          obj <- xs_gene_plot_object(rv$dataset$object, group_by, clusters)
          tab <- xs_gene_expression_table(obj, sel$genes, group_by, split)
          tick("Genes ready; drawing the plot", .95)
          list(selection = sel, table = tab)
        }, function(result) {
          sel <- result$selection
          limit <- XS_GENE_PLOT_LIMITS[[plot_type]]
          rv$gene_sources <- sel$source
          rv$gene_table <- result$table
          rv$gene_plot <- list(type = plot_type, genes = sel$genes, shown = head(sel$genes, limit),
            missing = sel$missing, group_by = group_by, clusters = clusters, split = split,
            show_points = isTRUE(input$gene_violin_points), mode = mode)
          if (length(sel$genes) > limit)
            showNotification(sprintf("%d genes selected; the %s plot shows the first %d. Use a dot plot or fewer genes per cluster to see all.",
              length(sel$genes), plot_type, limit), type = "warning", duration = 10)
          if (length(sel$missing))
            showNotification(paste("Not in the measured panel:", paste(head(sel$missing, 15), collapse = ", ")),
                             type = "warning", duration = 10)
        }, extra = list(markers = markers, mode = mode, group_by = group_by, clusters = clusters,
                        split = split),
        fields = c("gene_group_by", "gene_clusters", "gene_n_features", "gene_list_text",
                   "gene_plot_type", "gene_split_by", "gene_violin_points"),
        background = need_markers)
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  gene_plot_obj <- reactive({
    s <- rv$gene_plot
    if (is.null(s) || is.null(rv$dataset)) return(NULL)
    if (identical(s$type, "volcano")) return(xs_gene_volcano_plot(rv$gene_de, s$highlight))
    xs_cluster_gene_plot(rv$dataset, s$shown, s$type, s$group_by, s$clusters, s$split, s$show_points)
  })
  gene_plot_height <- function() {
    s <- rv$gene_plot
    if (is.null(s) || identical(s$type, "volcano") || is.null(rv$dataset)) return(560)
    n_split <- if (nzchar(s$split %||% "") && s$split %in% names(rv$dataset$object[[]]))
      length(unique(rv$dataset$object[[s$split, drop = TRUE]])) else 1L
    xs_gene_plot_height(length(s$shown), s$type, n_split)
  }
  output$gene_plot_summary <- renderUI({
    s <- rv$gene_plot
    if (is.null(s)) return(tags$p("Choose the grouping, clusters, genes and plot type, then click ", tags$b("Generate plots", .noWS = "after"), "."))
    if (identical(s$type, "volcano"))
      return(tags$p(tags$b(format(nrow(rv$gene_de), big.mark = ",")),
                    " genes tested in the selected two-level comparison."))
    group_label <- c(seurat_clusters = "Seurat clusters", xs_cell_type = "annotated cell types")[s$group_by]
    if (is.na(group_label)) group_label <- s$group_by
    text <- paste0(length(s$genes),
      if (identical(s$mode, "gene_name_list")) " gene(s) from your list" else
        paste0(" gene(s): top ", s$mode, " marker gene(s) per cluster"),
      ", grouped by ", group_label,
      if (length(s$clusters)) paste0(" (", length(s$clusters), " selected)") else " (all)",
      if (nzchar(s$split %||% "")) paste0(", split by ", s$split) else "", ".")
    tagList(
      tags$p(text),
      if (length(s$shown) < length(s$genes))
        tags$p(class = "xs-help", sprintf("The plot shows the first %d genes; all %d are in the tables below.",
          length(s$shown), length(s$genes))),
      if (length(s$missing))
        tags$p(class = "xs-help", "Not in the measured panel: ", paste(s$missing, collapse = ", ")))
  })
  xs_plot_box_server("gene_expression_plot", function() gene_plot_obj(), registry,
                     "Gene_expression_plot", "Gene_Plots", 11, 8, height = gene_plot_height)
  xs_table_box_server("gene_expression_table", function() rv$gene_table, registry,
                      "Gene_percent_expressing", "Gene_Plots")
  xs_table_box_server("gene_selected_genes", function() rv$gene_sources, registry,
                      "Gene_plot_genes", "Gene_Plots")
  xs_table_box_server("gene_de_table", function() rv$gene_de, registry,
                      "Gene_two_level_DE", "Gene_Plots")

  # Condition comparison
  # Biological replicate IDs per compared condition (both selected levels, or
  # every level until two are chosen). Pseudobulk needs >= 2 per condition.
  condition_replicates <- reactive({
    if (is.null(rv$dataset)) return(integer())
    md <- rv$dataset$object[[]]
    group_col <- input$condition_column %||% "condition"
    if (!group_col %in% names(md)) return(integer())
    sample_col <- input$condition_sample_col %||% "sample"
    ids <- if (sample_col %in% names(md)) as.character(md[[sample_col]]) else rep("sample_1", nrow(md))
    grp <- as.character(md[[group_col]])
    keep <- !is.na(grp) & !is.na(ids) & nzchar(ids)
    if (!any(keep)) return(integer())
    n <- tapply(ids[keep], grp[keep], function(x) length(unique(x)))
    chosen <- intersect(c(input$condition_1, input$condition_2), names(n))
    if (length(chosen) == 2L) n <- n[chosen]
    n
  })
  output$condition_replicated <- reactive({
    n <- condition_replicates()
    length(n) >= 2L && all(n >= 2L)
  })
  outputOptions(output, "condition_replicated", suspendWhenHidden = FALSE)
  output$condition_design <- renderUI({
    req(rv$dataset); md <- rv$dataset$object[[]]
    if (is.null(input$condition_column) || !input$condition_column %in% names(md))
      return(tags$p("No metadata column with at least two levels is available."))
    sample_col <- input$condition_sample_col %||% "sample"
    ids <- if (sample_col %in% names(md)) md[[sample_col]] else rep("sample_1", nrow(md))
    tab <- table(ids, md[[input$condition_column]])
    n <- condition_replicates()
    tagList(tags$pre(paste(capture.output(print(tab)), collapse = "\n")),
            tags$p("Replicate IDs in selected column: ", length(unique(ids)),
                   ". Verify that these represent independent biological samples, not cells or fields of view."),
            if (!(length(n) >= 2L && all(n >= 2L)))
              tags$p(class = "xs-help", paste0(
                "Pseudobulk result boxes are hidden: there is only one biological replicate in ",
                if (length(n) && all(n <= 1L)) "each condition" else "at least one compared condition",
                ". They appear when each compared condition has two or more replicate IDs.")))
  })
  observeEvent(list(input$condition_method, input$condition_column, input$condition_1,
                    input$condition_2, input$condition_sample_col, input$condition_block_col,
                    input$condition_min_cells, input$condition_cluster, input$condition_identity,
                    input$condition_min_pct, input$condition_logfc), {
    rv$condition_de <- NULL; rv$pseudobulk <- NULL
    xs_stage_set(shared, "condition", 0, "Ready — run the selected comparison", "idle")
  }, priority = 10)
  observeEvent(input$run_condition, {
    req(rv$dataset, input$condition_column, input$condition_1, input$condition_2)
    rv$condition_de <- NULL; rv$pseudobulk <- NULL
    tryCatch({
      if (identical(input$condition_method, "pseudobulk")) {
        run_job("condition", "Replicated pseudobulk comparison",
          function(tick) xs_pseudobulk_de(rv$dataset$object, input$condition_column,
            input$condition_1, input$condition_2, input$condition_sample_col %||% "sample",
            input$condition_block_col, input$condition_cluster,
            input$condition_min_cells %||% 20L,
            progress = function(frac, label) tick(label, frac),
            cluster_col = input$condition_identity %||% "seurat_clusters"),
          function(pb) { rv$pseudobulk <- pb; rv$condition_de <- pb$table })
      } else {
        run_job("condition", "Exploratory cell-level comparison", function(tick) {
            tick(); tick(); tick()
            z <- xs_condition_de(rv$dataset$object, input$condition_column,
                                 input$condition_1, input$condition_2,
                                 input$condition_cluster, input$condition_min_pct,
                                 input$condition_logfc,
                                 cluster_col = input$condition_identity %||% "seurat_clusters")
            tick(); tick(); z
          }, function(z) rv$condition_de <- z)
      }
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  condition_counts_fun <- function() {
    if (is.null(rv$dataset)) return(NULL); md <- rv$dataset$object[[]]
    group_col <- input$condition_column %||% "condition"
    sample_col <- input$condition_sample_col %||% "sample"
    if (!group_col %in% names(md)) return(NULL)
    ids <- if (sample_col %in% names(md)) md[[sample_col]] else rep("sample_1", nrow(md))
    as.data.frame(table(sample = ids, condition = md[[group_col]]),
                  stringsAsFactors = FALSE)
  }
  xs_plot_box_server("condition_volcano", function() xs_marker_volcano(rv$condition_de),
                     registry, "Condition_DE_volcano", "Condition_Comparison")
  xs_plot_box_server("condition_spatial", function() if (!is.null(rv$dataset) &&
    !is.null(input$condition_column) && input$condition_column %in% names(rv$dataset$object[[]]))
      xs_spatial_plot(rv$dataset, group_by = input$condition_column,
                      show_image = TRUE, show_boundaries = FALSE,
                      title = "Condition spatial distributions"),
    registry, "Condition_spatial_map", "Condition_Comparison", 12, 7)
  xs_table_box_server("condition_table", function() rv$condition_de, registry,
                      "Condition_DE_results", "Condition_Comparison")
  xs_table_box_server("condition_counts", condition_counts_fun, registry,
                      "Condition_cell_counts", "Condition_Comparison")
  xs_plot_box_server("pseudobulk_pca", function() xs_pseudobulk_pca_plot(rv$pseudobulk),
                    registry, "Pseudobulk_replicate_PCA", "Condition_Comparison")
  for (item in c("samples", "counts", "design", "settings")) local({
    field <- item
    xs_table_box_server(paste0("pseudobulk_", field), function() rv$pseudobulk[[field]],
                        registry, paste0("Pseudobulk_", field), "Condition_Comparison")
  })

  # Annotation
  observeEvent(input$annotation_species, {
    if (identical(input$annotation_species, "human")) {
      updateSelectInput(session, "singler_reference",
        choices = DAVIS_SINGLER_REFERENCES$human, selected = "human_hpca")
    } else {
      updateSelectInput(session, "singler_reference",
        choices = DAVIS_SINGLER_REFERENCES$mouse, selected = "mouse_rnaseq")
    }
  }, ignoreInit = FALSE)

  observeEvent(input$run_annotation, {
    req(rv$dataset)
    method <- input$annotation_method %||% "singler"
    gpt_key <- NULL
    if (identical(method, "gptcelltype")) {
      gpt_key <- isolate(input$gpt_api_key) %||% ""
      session$sendCustomMessage("xs-clear-secret", list(id = "gpt_api_key"))
      updateTextInput(session, "gpt_api_key", value = "")
      on.exit({ gpt_key <- NULL }, add = TRUE)
    }
    tryCatch({
      run_job("annotation", "Cell annotation",
        function(tick) {
          tick(paste("Validate", method), 0.04)
          if (identical(method, "singler")) {
            xs_annotate_singler(
              rv$dataset$object, input$singler_reference %||% "mouse_rnaseq",
              progress = function(frac, label) tick(label, frac)
            )
          } else if (identical(method, "gptcelltype")) {
            if (!isTRUE(input$gpt_consent))
              stop("Confirm consent before sending marker names and context to OpenAI.")
            markers <- rv$markers
            if (is.null(markers) || !nrow(markers)) {
              tick("Calculate positive cluster markers for GPTCelltype", 0.12)
              markers <- xs_find_markers(rv$dataset$object, only_positive = TRUE,
                                         min_pct = 0.1, logfc = 0.25,
                                         max_cells = Inf)
              rv$markers <- markers
            }
            xs_annotate_gptcelltype(
              rv$dataset$object, markers, gpt_key,
              tissue = input$gpt_tissue %||% "",
              species = input$gpt_species %||% "mouse",
              model = davis_gpt_model_value(input$gpt_model, input$gpt_model_other),
              top_n = input$gpt_top_genes %||% 10L,
              progress = function(frac, label) tick(label, frac)
            )
          } else if (identical(method, "manual")) {
            xs_annotate_manual(
              rv$dataset$object, input$manual_label_text,
              progress = function(frac, label) tick(label, frac)
            )
          } else {
            tick("Parse custom marker signatures", 0.20)
            sig <- xs_parse_signatures(input$signature_text)
            tick("Score normalized expression", 0.48)
            o <- xs_annotate_signatures(rv$dataset$object, sig)
            o$xs_annotation_method <- rep("Custom marker signatures", ncol(o))
            o@misc$xs_annotation_method <- "Custom marker signatures"
            md <- o[[]]
            cluster <- if ("seurat_clusters" %in% names(md))
              as.character(md$seurat_clusters) else rep("not clustered", nrow(md))
            details <- as.data.frame(table(cluster = cluster,
              assigned_label = as.character(md$xs_cell_type)), stringsAsFactors = FALSE)
            details <- details[details$Freq > 0, , drop = FALSE]
            names(details)[3] <- "cells"
            details$method <- "Custom marker signatures"
            o@misc$xs_annotation_table <- details
            tick("Publish custom marker labels", 0.96)
            list(object = o, table = details, method = "Custom marker signatures")
          }
        }, function(result) {
      obj <- result$object
      if ("xs_niche" %in% names(obj[[]])) obj$xs_niche <- NULL
      rv$dataset$object <- obj
      rv$annotation <- result$table
      rv$annotation_markers <- NULL
      if (identical(unique(rv$markers$group_by %||% "")[1], "xs_cell_type")) {
        rv$markers <- NULL; xs_stage_set(shared, "markers", 0, "Ready — cell types changed", "idle")
      }
      rv$niches <- NULL; rv$neighborhood <- NULL; rv$lr <- NULL; rv$spatial_plot <- NULL
      rv$trajectory_model <- NULL; rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL; clear_published_trajectory()
      rv$enrichment <- NULL; rv$gsea <- NULL; rv$pathway <- NULL
      if (identical(input$gene_group_by, "xs_cell_type")) {
        rv$gene_plot <- NULL; rv$gene_de <- NULL; rv$gene_table <- NULL; rv$gene_sources <- NULL
      }
      for (id in c("niches", "neighborhood", "communication", "spatial", "trajectory",
                   "enrichment", "gsea", "pathway", "geneplot"))
        xs_stage_set(shared, id, 0, "Ready", "idle")
      if (any(c(input$condition_column, input$condition_sample_col, input$condition_block_col) %in%
              c("xs_cell_type", "xs_niche"))) {
        rv$condition_de <- NULL; rv$pseudobulk <- NULL
        xs_stage_set(shared, "condition", 0, "Ready — labels changed", "idle")
      }
      }, extra = list(method = method),
      secrets = if (identical(method, "gptcelltype")) list(gpt_key = gpt_key) else list(),
      fields = c("annotation_method", "singler_reference", "manual_label_text", "signature_text",
        "gpt_consent", "gpt_species", "gpt_tissue", "gpt_model", "gpt_model_other", "gpt_top_genes"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  annotation_table_fun <- function() {
    if (is.null(rv$dataset) || !"xs_cell_type" %in% names(rv$dataset$object[[]])) return(NULL)
    z <- as.data.frame(table(cell_type = rv$dataset$object$xs_cell_type), stringsAsFactors = FALSE)
    names(z)[2] <- "cells"; z$percent <- round(100 * z$cells / sum(z$cells), 2); z
  }
  output$annotation_summary <- renderUI({
    z <- annotation_table_fun(); if (is.null(z)) return(tags$p("No annotation yet."))
    method <- rv$dataset$object@misc$xs_annotation_method %||% "Unknown"
    unassigned <- sum(z$cells[as.character(z$cell_type) == "Unassigned"])
    tagList(
      tags$p(tags$b(method), " assigned ", length(unique(z$cell_type)),
             " labels across ", sum(z$cells), " cells."),
      if (unassigned > 0) tags$p(class = "text-warning",
        format(unassigned, big.mark = ","), " cells remain Unassigned.")
    )
  })
  xs_plot_box_server("annotation_umap", function() if (!is.null(rv$dataset) &&
    "xs_cell_type" %in% names(rv$dataset$object[[]]))
      xs_umap_plot(rv$dataset$object, "xs_cell_type", title = "Predicted cell types",
        labels = isTRUE(input$annotation_labels), split_by = input$annotation_split %||% ""),
    registry, "Annotated_UMAP", "Cell_Annotation")
  xs_plot_box_server("annotation_spatial", function() if (!is.null(rv$dataset) &&
    "xs_cell_type" %in% names(rv$dataset$object[[]]))
      xs_spatial_plot(rv$dataset, group_by = "xs_cell_type", title = "Predicted cell types",
        labels = isTRUE(input$annotation_labels), split_by = input$annotation_split %||% ""),
    registry, "Annotated_spatial_map", "Cell_Annotation", 11, 8)
  xs_table_box_server("annotation_details", function() rv$annotation, registry,
                      "Cluster_annotation_diagnostics", "Cell_Annotation")
  xs_table_box_server("annotation_table", annotation_table_fun, registry,
                      "Cell_type_abundance", "Cell_Annotation")
  observeEvent(list(input$annotation_marker_pct, input$annotation_marker_logfc), {
    rv$annotation_markers <- NULL
  }, ignoreInit = TRUE, priority = 10)
  observeEvent(input$run_annotation_markers, {
    req(rv$dataset)
    tryCatch(run_job("annotation", "Annotated cell-type markers", function(tick) {
      tick("Test each annotated cell type against the rest using all retained cells", .05)
      xs_celltype_markers(rv$dataset$object, input$annotation_marker_pct %||% .1,
        input$annotation_marker_logfc %||% .25)
    }, function(z) rv$annotation_markers <- z,
      fields = c("annotation_marker_pct", "annotation_marker_logfc")),
      error = function(e) showNotification(conditionMessage(e), type = "error"))
  })
  xs_plot_box_server("annotation_heatmap", function() if (!is.null(rv$dataset))
    xs_celltype_heatmap(rv$dataset$object, rv$annotation_markers,
      input$annotation_marker_top %||% 5L), registry, "Cell_type_marker_heatmap", "Cell_Annotation", 12, 10)
  xs_table_box_server("annotation_markers", function() rv$annotation_markers, registry,
    "Annotated_cell_type_markers", "Cell_Annotation")

  # Moran's I
  observeEvent(list(input$moran_k, input$moran_perm, input$moran_genes), {
    rv$moran <- NULL
    xs_stage_set(shared, "spstats", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_moran, {
    req(rv$dataset)
    if (identical(input$autocorr_method, "geary")) {
      rv$geary <- NULL
      # same progress bar as Moran's I: one bar for spatial autocorrelation
      return(tryCatch(run_job("spstats", "Geary's C", function(tick)
        davis_geary(rv$dataset$object, k = input$moran_k, permutations = input$moran_perm,
                    max_genes = input$moran_genes, progress = function(frac, label) tick(label, frac)),
        function(z) rv$geary <- z, fields = c("autocorr_method", "moran_k", "moran_perm", "moran_genes")),
        error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL)))
    }
    rv$moran <- NULL
    tryCatch({
      run_job("spstats", "Spatial autocorrelation", function(tick) {
          z <- xs_moran(rv$dataset$object, input$moran_k, input$moran_perm,
                        input$moran_genes,
                        progress = function(frac, label) tick(label, frac))
          tick("Adjust P values", 0.98); z
        }, function(z) rv$moran <- z,
        fields = c("autocorr_method", "moran_k", "moran_perm", "moran_genes"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  # one figure and one table for the method chosen in Spatial autocorrelation
  moran_plot_fun <- function() {
    method <- input$autocorr_method %||% "moran"
    xs_autocorr_plot(if (identical(method, "geary")) rv$geary else rv$moran, method,
                     input$moran_style %||% "bar", rv$dataset)
  }
  xs_plot_box_server("moran_plot", moran_plot_fun, registry,
                     "Spatially_variable_genes", "Spatial_Statistics")
  xs_table_box_server("moran_table", function() if (identical(input$autocorr_method, "geary")) rv$geary else rv$moran,
                      registry, "Spatial_autocorrelation_results", "Spatial_Statistics")
  # Moran's I table in the ZIP also when Geary's C is the method shown
  registry$tables[["Moran_I_results"]] <- list(key = "Moran_I_results", page = "Spatial_Statistics", fun = function() rv$moran)

  # Niches
  observeEvent(input$run_niches, {
    req(rv$dataset, input$niche_group)
    tryCatch({
      run_job("niches", "Spatial niches", function(tick) {
          tick(); tick(); tick()
          z <- xs_build_niches(rv$dataset$object, input$niche_group,
                               input$niche_k, input$niche_n)
          tick(); tick(); z
        }, function(nr) {
      rv$niches <- nr; rv$dataset$object <- nr$object
      # A label can change without its column name or levels changing. Input
      # observers alone cannot invalidate results computed from old assignments.
      if (identical(input$neighborhood_group, "xs_niche")) {
        rv$neighborhood <- NULL
        xs_stage_set(shared, "neighborhood", 0, "Ready — niches changed", "idle")
      }
      if (identical(input$lr_group, "xs_niche")) {
        rv$lr <- NULL
        xs_stage_set(shared, "communication", 0, "Ready — niches changed", "idle")
      }
      if ("xs_niche" %in% c(input$condition_column, input$condition_sample_col, input$condition_block_col)) {
        rv$condition_de <- NULL; rv$pseudobulk <- NULL
        xs_stage_set(shared, "condition", 0, "Ready — niches changed", "idle")
      }
      rv$spatial_plot <- NULL
      if (identical(input$gene_group_by, "xs_niche")) { rv$gene_plot <- NULL; rv$gene_de <- NULL; rv$gene_table <- NULL; rv$gene_sources <- NULL }
      xs_stage_set(shared, "spatial", 0, "Ready — niches changed", "idle")
      }, fields = c("niche_group", "niche_k", "niche_n"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  niche_table_fun <- function() {
    if (is.null(rv$niches)) return(NULL); md <- rv$dataset$object[[]]
    data.frame(cell = rownames(md), niche = md$xs_niche,
               label = md[[rv$niches$group_by]], row.names = NULL)
  }
  xs_plot_box_server("niche_spatial", function() if (!is.null(rv$niches))
    xs_spatial_plot(rv$dataset, group_by = "xs_niche", title = "Spatial niches"),
    registry, "Spatial_niches", "Neighborhoods_Niches", 11, 8)
  xs_plot_box_server("niche_heatmap", function() xs_niche_heatmap(rv$niches),
                     registry, "Niche_composition", "Neighborhoods_Niches")
  xs_table_box_server("niche_table", niche_table_fun, registry,
                      "Niche_assignments", "Neighborhoods_Niches")

  observeEvent(list(input$neighborhood_group, input$neighborhood_k,
                    input$neighborhood_permutations, input$neighborhood_seed), {
    rv$neighborhood <- NULL
    xs_stage_set(shared, "neighborhood", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_neighborhood, {
    req(rv$dataset, input$neighborhood_group)
    rv$neighborhood <- NULL
    tryCatch({
      run_job("neighborhood", "Neighborhood enrichment",
        function(tick) xs_neighborhood_enrichment(rv$dataset$object,
          input$neighborhood_group, input$neighborhood_k %||% 12L,
          input$neighborhood_permutations %||% 199L, input$neighborhood_seed %||% 1234L,
          progress = function(frac, label) tick(label, frac)),
        function(z) rv$neighborhood <- z,
        fields = c("neighborhood_group", "neighborhood_k", "neighborhood_permutations", "neighborhood_seed"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  xs_plot_box_server("neighborhood_heatmap", function() xs_neighborhood_enrichment_plot(rv$neighborhood),
                    registry, "Neighborhood_enrichment_heatmap", "Neighborhoods_Niches", 11, 8)
  xs_table_box_server("neighborhood_table", function() rv$neighborhood,
                     registry, "Neighborhood_enrichment_results", "Neighborhoods_Niches")

  # Trajectory
  clear_published_trajectory <- function() {
    if (is.null(rv$dataset)) return(invisible(NULL))
    obj <- rv$dataset$object
    for (field in intersect(c("xs_pseudotime", "xs_pseudotime_raw",
        "xs_trajectory_reachable", "xs_trajectory_partition", "xs_trajectory_root"),
        names(obj[[]]))) obj[[field]] <- NULL
    obj@misc$xs_trajectory <- NULL
    rv$dataset$object <- obj
    rv$trajectory_ordered <- FALSE
    invisible(NULL)
  }
  observeEvent(list(input$trajectory_group, input$trajectory_k, input$trajectory_partition,
                    input$trajectory_close_loop, input$trajectory_max_nodes), {
    rv$trajectory_model <- NULL; rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL
    clear_published_trajectory()
    xs_stage_set(shared, "trajectory", 0, "Ready — learn the trajectory", "idle")
  }, priority = 10)
  observeEvent(input$trajectory_root, {
    if (!is.null(rv$trajectory_model) && isTRUE(rv$trajectory_ordered)) {
      clear_published_trajectory(); rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL
    }
    if (!is.null(rv$trajectory_model) && !isTRUE(rv$trajectory_ordered))
      xs_stage_set(shared, "trajectory", 0, "Trajectory learned — choose the root cluster and run Pseudotime analysis", "idle")
  }, ignoreInit = TRUE, priority = 10)
  observeEvent(input$trajectory_neighbor_graph, rv$trajectory_genes <- NULL, ignoreInit = TRUE)
  observeEvent(input$learn_trajectory, {
    req(rv$dataset, input$trajectory_group)
    rv$trajectory_model <- NULL; rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL
    clear_published_trajectory()
    tryCatch({
      xs_trajectory_require()
      run_job("trajectory", "Learning the Monocle 3 trajectory",
        function(tick) xs_trajectory_learn_graph(
          traj_obj, k = input$trajectory_k %||% 20L,
          use_partition = identical(input$trajectory_partition, "TRUE"),
          close_loop = !identical(input$trajectory_close_loop, "FALSE"),
          group_by = input$trajectory_group,
          learn_graph_control = {
            nodes <- suppressWarnings(as.integer(input$trajectory_max_nodes %||% 0L))
            if (length(nodes) == 1L && !is.na(nodes) && nodes >= 10L) list(ncenter = nodes) else NULL
          },
          progress = function(frac, label) tick(label, frac)
        ), extra = list(traj_obj = xs_slim_object(rv$dataset$object, "counts", "umap")),
        rv_fields = character(), success = function(model) {
      rv$trajectory_model <- model
      xs_stage_set(shared, "trajectory", 1,
                   "Trajectory learned — choose the root cluster and run Pseudotime analysis", "complete")
      }, fields = c("trajectory_group", "trajectory_k", "trajectory_partition", "trajectory_close_loop",
                    "trajectory_max_nodes"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  observeEvent(input$order_trajectory, {
    req(rv$dataset)
    if (is.null(rv$trajectory_model)) {
      showNotification("Learn the trajectory first (step 1).", type = "warning"); return()
    }
    req(input$trajectory_root)
    clear_published_trajectory(); rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL
    tryCatch({
      run_job("trajectory", "Pseudotime analysis", rv_fields = "trajectory_model", code = function(tick) {
          ordered <- xs_trajectory_order_cells(rv$trajectory_model,
            rv$trajectory_model$group_by %||% "seurat_clusters", input$trajectory_root,
            progress = function(frac, label) tick(label, frac))
          tick("Publish pseudotime", 0.96)
          ordered
        }, function(model) {
      rv$trajectory_model <- model
      rv$dataset$object <- xs_trajectory_publish(rv$dataset$object, model)
      rv$trajectory_ordered <- TRUE
      rv$spatial_plot <- NULL
      xs_stage_set(shared, "spatial", 0, "Ready — pseudotime changed", "idle")
      }, fields = c("trajectory_root"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  observeEvent(input$trajectory_find_genes, {
    req(rv$dataset)
    if (is.null(rv$trajectory_model) || !isTRUE(rv$trajectory_ordered)) {
      showNotification("Run Pseudotime analysis first (step 2).", type = "warning"); return()
    }
    rv$trajectory_genes <- NULL; rv$trajectory_plot_genes <- NULL
    tryCatch({
      run_job("trajectory", "Find genes that change along the pseudotime", rv_fields = "trajectory_model",
        code = function(tick) {
          cores <- if (.Platform$OS.type == "windows") 1L else
            max(1L, min(4L, parallel::detectCores(logical = FALSE) %/% 2L, na.rm = TRUE))
          xs_trajectory_graph_test(rv$trajectory_model, input$trajectory_neighbor_graph %||% "principal_graph",
            cores = cores, progress = function(frac, label) tick(label, frac))
        }, function(z) {
      rv$trajectory_genes <- z
      rv$trajectory_plot_genes <- head(z$gene, as.integer(if (identical(input$trajectory_n_genes, "gene_name_list")) 5L else input$trajectory_n_genes %||% 5L))
      xs_log(shared, session, paste0("Trajectory genes: ", sum(z$q_value < 0.05), " genes with q < 0.05 (",
                                     input$trajectory_neighbor_graph, ")"), "DONE")
      }, fields = c("trajectory_neighbor_graph"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  observeEvent(input$trajectory_plot_genes, {
    if (is.null(rv$trajectory_model) || !isTRUE(rv$trajectory_ordered)) {
      showNotification("Run Pseudotime analysis first (step 2).", type = "warning"); return()
    }
    genes <- if (identical(input$trajectory_n_genes, "gene_name_list")) {
      g <- xs_parse_gene_list(input$trajectory_gene_text %||% "")
      found <- g[g %in% rownames(rv$dataset$object)]
      missing <- setdiff(g, found)
      if (length(missing)) showNotification(paste("Not in the panel:", paste(missing, collapse = ", ")), type = "warning")
      unique(found)
    } else {
      if (is.null(rv$trajectory_genes)) {
        showNotification("Run Find genes first (step 3), or choose 'List of gene names'.", type = "warning"); return()
      }
      head(rv$trajectory_genes$gene, as.integer(input$trajectory_n_genes %||% 5L))
    }
    if (!length(genes)) { showNotification("Enter at least one gene of the panel.", type = "warning"); return() }
    rv$trajectory_plot_genes <- head(genes, 12L)
    xs_log(shared, session, paste("Trajectory gene plots:", paste(rv$trajectory_plot_genes, collapse = ", ")))
    xs_console_event(session, paste0("[Trajectory] Plot genes: ", paste(rv$trajectory_plot_genes, collapse = ", ")), "run")
  })
  output$trajectory_summary <- renderUI({
    m <- rv$trajectory_model
    if (is.null(m)) return(tags$p(class = "text-info", if (requireNamespace("monocle3", quietly = TRUE))
      "Select the cell type method and click Learn Trajectory." else
      "Monocle 3 is not installed: see Installation in the README, then restart XeniumFlow."))
    grp <- xs_trajectory_group_label(m$group_by)
    nodes <- tryCatch(igraph::vcount(monocle3::principal_graph(m$cds)[["UMAP"]]), error = function(e) NA)
    learned <- tags$p(HTML(paste0("Trajectory learned on the UMAP of <b>", format(ncol(m$cds), big.mark = ","),
      "</b> cells with ", xs_trajectory_group_plural(m$group_by), " as groups; ", nodes, " principal graph nodes; use_partition = ",
      m$parameters$use_partition, ", close_loop = ", m$parameters$close_loop, ".")))
    if (!isTRUE(rv$trajectory_ordered))
      return(tagList(learned, tags$p(class = "text-info", "Choose the root cluster and click Pseudotime analysis.")))
    z <- xs_trajectory_metadata(m)
    tagList(learned,
      tags$p(HTML(paste0("Root: <b>", htmltools::htmlEscape(m$root_identity), "</b> (", sub("^Cell", "cell", grp), "). <b>",
             format(sum(z$xs_trajectory_reachable), big.mark = ","), "</b> cells reached; ",
             sum(!z$xs_trajectory_reachable), " cells are in partitions without the root."))),
      if (!is.null(rv$trajectory_genes)) tags$p(paste0(sum(rv$trajectory_genes$q_value < 0.05),
        " genes change along the trajectory (q < 0.05, ", gsub("_", " ", rv$trajectory_genes$neighbor_graph[1]), ").")))
  })
  trajectory_table_fun <- function() {
    if (is.null(rv$trajectory_model) || !isTRUE(rv$trajectory_ordered)) return(NULL)
    z <- xs_trajectory_metadata(rv$trajectory_model)
    md <- rv$dataset$object[[]]
    for (f in intersect(c("seurat_clusters", "xs_cell_type", "sample", "condition"), names(md)))
      z[[f]] <- as.character(md[z$cell, f])
    z
  }
  yes <- function(id, default = TRUE) if (is.null(input[[id]])) default else !identical(input[[id]], "FALSE")
  traj_ordered <- function() !is.null(rv$dataset) && !is.null(rv$trajectory_model) && isTRUE(rv$trajectory_ordered)
  xs_plot_box_server("trajectory_graph", function() if (!is.null(rv$trajectory_model))
      xs_trajectory_cells_plot(rv$trajectory_model, "cluster",
        label_groups_by_cluster = yes("trajectory_label_groups", FALSE),
        label_branch_points = yes("trajectory_label_branch"), label_roots = yes("trajectory_label_roots"),
        label_leaves = yes("trajectory_label_leaves", FALSE)),
    registry, "Trajectory_plot", "Trajectory", 9, 7)
  xs_plot_box_server("trajectory_umap", function() if (traj_ordered())
      xs_trajectory_cells_plot(rv$trajectory_model, "pseudotime",
        label_groups_by_cluster = yes("trajectory_pt_label_groups"),
        label_branch_points = yes("trajectory_pt_label_branch"), label_roots = yes("trajectory_pt_label_roots", FALSE),
        label_leaves = yes("trajectory_pt_label_leaves", FALSE)),
    registry, "Trajectory_cells_in_pseudotime", "Trajectory", 9, 7)
  xs_plot_box_server("trajectory_box", function() if (traj_ordered())
      xs_trajectory_pseudotime_boxplot(rv$trajectory_model),
    registry, "Trajectory_pseudotime_by_cluster", "Trajectory", 12, 6)
  xs_plot_box_server("trajectory_feature", function() if (traj_ordered() && !is.null(rv$trajectory_genes) &&
      "xs_pseudotime_raw" %in% names(rv$dataset$object[[]]))
      xs_trajectory_feature_pseudotime(rv$dataset$object, rv$trajectory_model, yes("trajectory_feature_label")),
    registry, "Trajectory_pseudotime_UMAP", "Trajectory", 8, 7)
  xs_plot_box_server("trajectory_spatial", function() if (traj_ordered() && !is.null(rv$trajectory_genes) &&
      "xs_pseudotime_raw" %in% names(rv$dataset$object[[]]))
      xs_spatial_plot(rv$dataset, feature = "xs_pseudotime_raw", show_image = TRUE,
                      show_boundaries = FALSE, title = "Pseudotime"),
    registry, "Trajectory_pseudotime_spatial", "Trajectory", 11, 8)
  xs_table_box_server("trajectory_genes_table", function() rv$trajectory_genes, registry,
                      "Trajectory_genes", "Trajectory")
  traj_genes <- function() {
    g <- rv$trajectory_plot_genes
    if (!traj_ordered() || !length(g)) return(NULL)
    intersect(g, rownames(rv$dataset$object))
  }
  ds_samples <- function() if (is.null(rv$dataset)) 1L else
    max(1L, length(unique(rv$dataset$object$sample %||% "Sample")))
  xs_plot_box_server("trajectory_gene_umap", function() {
    g <- traj_genes(); if (!length(g)) return(NULL)
    xs_cluster_gene_plot(rv$dataset, g, "feature", rv$trajectory_model$group_by %||% "seurat_clusters")
  }, registry, "Trajectory_top_genes_UMAP", "Trajectory", 12, 9,
    height = function() xs_gene_plot_height(length(traj_genes()) %||% 1L, "feature"))
  xs_plot_box_server("trajectory_gene_spatial", function() {
    g <- traj_genes(); if (!length(g)) return(NULL)
    xs_cluster_gene_plot(rv$dataset, g, "spatial", rv$trajectory_model$group_by %||% "seurat_clusters")
  }, registry, "Trajectory_top_genes_spatial", "Trajectory", 12, 9,
    height = function() xs_gene_plot_height(length(traj_genes()) %||% 1L, "spatial", n_samples = ds_samples()))
  xs_plot_box_server("trajectory_gene_trend", function() {
    g <- traj_genes(); if (!length(g)) return(NULL)
    xs_trajectory_genes_trend(rv$dataset$object, rv$trajectory_model, g)
  }, registry, "Trajectory_top_genes_trend", "Trajectory", 12, 7,
    height = function() as.integer(min(3000, 120 + 260 * ceiling(max(1L, length(traj_genes())) / 3))))
  xs_table_box_server("trajectory_table", trajectory_table_fun, registry,
                      "Pseudotime_values", "Trajectory")

  # Cell-cell communication (CellChat, as in VisiumFlow) --------------------
  lr_compute_fields <- c("lr_group", "lr_exclude_unassigned", "lr_organism", "lr_thresh_pc",
    "lr_thresh_fc", "lr_thresh_p", "lr_mean_method", "lr_trim", "lr_distance_use",
    "lr_scale_distance", "lr_interaction_range", "lr_contact_dependent", "lr_contact_range",
    "lr_min_cells", "lr_pattern_k")
  observeEvent(lapply(lr_compute_fields, function(id) input[[id]]), {
    rv$lr <- NULL; rv$lr_pathway <- NULL
    xs_stage_set(shared, "communication", 0, "Ready", "idle")
  }, priority = 10, ignoreInit = TRUE)
  # organism follows the dataset species
  observeEvent(rv$dataset$loaded_at, {
    sp <- tolower(rv$dataset$species %||% rv$dataset$object@misc$xs_species %||% "mouse")
    updateSelectInput(session, "lr_organism", selected = if (grepl("^h", sp)) "human" else "mouse")
  }, ignoreNULL = TRUE)
  observeEvent(input$run_lr, {
    req(rv$dataset, input$lr_group)
    rv$lr <- NULL; rv$lr_pathway <- NULL
    tryCatch({
      xs_cellchat_require()
      run_job("communication", "Cell-cell communication (CellChat)", rv_fields = character(),
        extra = list(cc_obj = xs_slim_object(rv$dataset$object, "data")), code = function(tick) {
          xs_cellchat_run(cc_obj, group_by = input$lr_group,
            species = input$lr_organism %||% "mouse",
            thresh_pc = input$lr_thresh_pc, thresh_fc = input$lr_thresh_fc,
            thresh_p = input$lr_thresh_p, mean_method = input$lr_mean_method %||% "truncatedMean",
            trim = input$lr_trim, distance_use = identical(input$lr_distance_use, "TRUE"),
            scale_distance = as.numeric(input$lr_scale_distance %||% 0.1),
            interaction_range = input$lr_interaction_range,
            contact_dependent = !identical(input$lr_contact_dependent, "FALSE"),
            contact_range = input$lr_contact_range, min_cells = input$lr_min_cells,
            pattern_k = input$lr_pattern_k,
            exclude_unassigned = isTRUE(input$lr_exclude_unassigned),
            progress = function(label, frac) tick(label, frac))
        }, success = function(z) {
          rv$lr <- z
          pw <- z$pathways$pathway
          updateSelectInput(session, "lr_pathway", choices = pw, selected = pw[1])
          rv$lr_pathway <- list(pathway = pw[1], label = !identical(input$lr_pathway_label, "FALSE"))
          xs_log(shared, session, paste0("CellChat: ", length(pw), " significant signaling pathway(s): ",
                                         paste(pw, collapse = ", ")), "DONE")
        }, fields = lr_compute_fields)
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  observeEvent(input$run_lr_pathway, {
    if (is.null(rv$lr)) {
      showNotification("Run the cell-cell communication analysis first.", type = "warning"); return()
    }
    pw <- input$lr_pathway %||% ""
    if (!pw %in% rv$lr$pathways$pathway) {
      showNotification("Select one of the significant signaling pathways.", type = "warning"); return()
    }
    rv$lr_pathway <- list(pathway = pw, label = !identical(input$lr_pathway_label, "FALSE"))
    xs_log(shared, session, paste("Visualize signaling pathway", pw))
    xs_console_event(session, paste0("[Cell-Cell Communication] Visualize pathway ", pw), "run")
  })
  output$lr_summary <- renderUI({
    z <- rv$lr
    if (is.null(z)) return(tags$p(class = "text-info",
      if (xs_cellchat_available()) "Choose the settings and click Cell-Cell communication analysis." else
        "CellChat is not installed: install it with remotes::install_github('jinworks/CellChat') and restart XeniumFlow."))
    grouping <- names(XS_CELLCHAT_GROUPS)[match(z$group_by, XS_CELLCHAT_GROUPS)]
    tagList(
      tags$p(HTML(paste0("<b>", format(z$n_cells, big.mark = ","), "</b> cells in <b>", nlevels(z$cellchat@idents),
             "</b> groups (", htmltools::htmlEscape(if (is.na(grouping)) z$group_by else grouping), "); CellChatDB ", z$species,
             "; ", z$n_lr, " over-expressed ligand-receptor pairs; <b>", length(z$pathways$pathway),
             "</b> significant signaling pathway(s): ", htmltools::htmlEscape(paste(z$pathways$pathway, collapse = ", ")), "."))),
      if (length(z$notes)) tags$p(class = "text-warning", paste(z$notes, collapse = " ")),
      tags$p(class = "small text-muted", paste0("CellChat ", z$version, ". Section tolerance (half the median distance to the nearest cell, µm): ",
             paste(paste(names(z$parameters$tol), z$parameters$tol, sep = " "), collapse = ", "), ".")))
  })
  output$lr_pathway_summary <- renderUI({
    if (is.null(rv$lr)) return(tags$p("Run the cell-cell communication analysis first."))
    sel <- rv$lr_pathway
    if (is.null(sel)) return(tags$p("Select a pathway and click Visualize selected pathway."))
    row <- rv$lr$pathways[rv$lr$pathways$pathway == sel$pathway, , drop = FALSE]
    tags$p(HTML(paste0("<b>", htmltools::htmlEscape(sel$pathway), "</b>", if (nrow(row)) htmltools::htmlEscape(paste0(
      " (", row$annotation, "): ", row$ligand_receptor_pairs,
      " ligand-receptor pair(s), ", row$significant_links, " significant links; strongest sender ",
      row$top_sender, ", strongest receiver ", row$top_receiver, ".")))))
  })
  lr_label <- function() !identical(input$lr_show_label, "FALSE")
  lr_sel <- function() rv$lr_pathway$pathway
  xs_plot_box_server("lr_circle_count", function() xs_cellchat_circle_plot(rv$lr, "count", lr_label()),
                     registry, "CellChat_interactions_count", "Cell_Cell_Communication", 8, 8)
  xs_plot_box_server("lr_circle_weight", function() xs_cellchat_circle_plot(rv$lr, "weight", lr_label()),
                     registry, "CellChat_interactions_weight", "Cell_Cell_Communication", 8, 8)
  xs_plot_box_server("lr_heatmap", function() xs_cellchat_heatmap_plot(rv$lr),
                     registry, "CellChat_interaction_heatmap", "Cell_Cell_Communication", 9, 8)
  xs_plot_box_server("lr_roles", function() xs_cellchat_roles_plot(rv$lr),
                     registry, "CellChat_signaling_roles", "Cell_Cell_Communication", 10, 9,
                     height = function() if (is.null(rv$lr$cellchat)) 620L else
                       as.integer(min(4000, 105 * xs_cellchat_roles_size(rv$lr$cellchat)$inches[2])))
  xs_plot_box_server("lr_river", function() xs_cellchat_river_plot(rv$lr),
                     registry, "CellChat_communication_patterns", "Cell_Cell_Communication", 11, 12)
  xs_table_box_server("lr_table", function() rv$lr$interactions, registry,
                      "CellChat_interactions", "Cell_Cell_Communication")
  xs_table_box_server("lr_pathway_table", function() rv$lr$pathways, registry,
                      "CellChat_significant_pathways", "Cell_Cell_Communication")
  lr_path_box <- function(id, key, fun, w, h) xs_plot_box_server(id, function() {
    if (is.null(rv$lr) || is.null(lr_sel())) return(NULL)
    fun(rv$lr, lr_sel())
  }, registry, key, "Cell_Cell_Communication", w, h)
  xs_plot_box_server("lr_path_spatial", function() {
    if (is.null(rv$lr) || is.null(lr_sel())) return(NULL)
    xs_cellchat_spatial_plot(rv$lr, lr_sel())
  }, registry, "CellChat_pathway_spatial", "Cell_Cell_Communication", 11, 9,
    height = function() if (is.null(rv$lr$cellchat)) 650L else {
      lay <- xs_cellchat_spatial_layout(rv$lr$cellchat)
      rows <- ceiling(length(lay$aspect) / lay$ncol)
      as.integer(min(4000, max(400, rows * (700 / lay$ncol * stats::median(lay$aspect) + 90) + 60)))
    })
  lr_path_box("lr_path_circle", "CellChat_pathway_circle",
              function(r, p) xs_cellchat_pathway_circle(r, p, isTRUE(rv$lr_pathway$label)), 8, 8)
  lr_path_box("lr_path_chord", "CellChat_pathway_chord", xs_cellchat_chord_plot, 9, 9)
  lr_path_box("lr_path_heatmap", "CellChat_pathway_heatmap",
              function(r, p) xs_cellchat_heatmap_plot(r, p), 9, 8)
  lr_path_box("lr_path_hierarchy", "CellChat_pathway_hierarchy", xs_cellchat_hierarchy_plot, 12, 7)
  lr_path_box("lr_path_bubble", "CellChat_pathway_bubble", xs_cellchat_bubble_plot, 10, 6)
  lr_path_box("lr_path_contribution", "CellChat_pathway_contribution", xs_cellchat_contribution_plot, 8, 5)
  lr_path_box("lr_path_expression", "CellChat_pathway_gene_expression", xs_cellchat_expression_plot, 9, 7)
  xs_table_box_server("lr_path_table", function() {
    if (is.null(rv$lr) || is.null(lr_sel())) return(NULL)
    xs_cellchat_pathway_interactions(rv$lr, lr_sel())
  }, registry, "CellChat_pathway_interactions", "Cell_Cell_Communication")

  # Gene network
  observeEvent(list(input$network_genes, input$network_threshold), {
    rv$network <- NULL
    xs_stage_set(shared, "network", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_network, {
    req(rv$dataset)
    rv$network <- NULL
    tryCatch({
      run_job("network", "Gene network", function(tick) {
          tick(); tick(); z <- xs_gene_network(rv$dataset$object,
                                               input$network_genes, input$network_threshold)
          tick(); tick(); tick(); z
        }, function(z) rv$network <- z, fields = c("network_genes", "network_threshold"))
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  xs_plot_box_server("network_plot", function() xs_network_plot(rv$network, "Gene co-expression network"),
                     registry, "Gene_network", "Gene_Network", 10, 9)
  xs_table_box_server("network_table", function() rv$network, registry,
                      "Gene_network_edges", "Gene_Network")

  # Enrichment
  for (prefix in c("enrich", "gsea", "pathway")) local({
    p <- prefix
    field <- switch(p, enrich = "enrichment", gsea = "gsea", pathway = "pathway")
    observeEvent(xs_enrichment_settings(input, p), {
      rv[[field]] <- NULL
      xs_stage_set(shared, field, 0, "Parameters changed — run analysis", "idle")
    }, ignoreInit = TRUE, priority = 10)
    output[[paste0(p, "_diagnostics")]] <- renderPrint({
      result <- rv[[field]]
      if (is.null(result)) cat("Run analysis to see per-identity diagnostics.") else {
        print(xs_enrichment_diagnostics(result), row.names = FALSE)
        cat("\n", result$provenance$targeted_panel_warning, "\n")
        if (!is.null(result$provenance$cache_coverage)) print(result$provenance$cache_coverage)
      }
    })
    registry$tables[[paste0(p, "_diagnostics")]] <- list(page = "Enrichment_Diagnostics",
      fun = function() xs_enrichment_diagnostics(rv[[field]]))
  })
  observeEvent(list(input$enrich_identities, input$enrich_identity_source,
      input$enrich_top_genes, input$enrich_species, input$enrich_ontology), {
    rv$enrichment <- NULL
    xs_stage_set(shared, "enrichment", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_enrichment, {
    req(rv$dataset, input$enrich_identity_source, length(input$enrich_identities))
    rv$enrichment <- NULL
    tryCatch({
      run_job("enrichment", "GO enrichment",
        function(tick) xs_enrichment_run(rv$dataset$object,
          identities = input$enrich_identities,
          identity_source = input$enrich_identity_source,
          analysis = "go_ora", species = input$enrich_species,
          ontology = input$enrich_ontology, top_n = input$enrich_top_genes,
          settings = xs_enrichment_settings(input, "enrich"),
          progress = function(frac, label) tick(label, frac)), function(z) {
      rv$enrichment <- z
      if (length(rv$enrichment$errors))
        showNotification(paste(names(rv$enrichment$errors), rv$enrichment$errors,
                               collapse = "; "), type = "warning", duration = NULL)
      })
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  functional_plot <- function(result, style, identity, term) {
    if (is.null(result) || !inherits(result, "xs_enrichment_result"))
      return(NULL)
    detailed <- style %in% c("emap", "network", "cnet", "box", "ridge", "running",
                             "cnet_circular", "heat", "upset", "tree", "goplot", "gsea_table")
    prefix <- switch(result$analysis, GO_ORA = "enrich", GSEA = "gsea", PATHWAY_ORA = "pathway", KEGG_ORA = "pathway")
    xs_enrichment_safe_plot(result, style = style,
      identity = if (detailed) identity else NULL,
      term = term, obj = rv$dataset$object, max_terms = input[[paste0(prefix, "_max_terms")]] %||% 12L)
  }
  xs_plot_box_server("enrich_plot", function() functional_plot(
    rv$enrichment, input$enrich_plot_style %||% "dot",
    input$enrich_result_identity, input$enrich_term), registry,
                     "GO_enrichment", "GO_Enrichment", 11, 9)
  xs_table_box_server("enrich_table", function() if (!is.null(rv$enrichment)) rv$enrichment$table,
                      registry,
                      "GO_enrichment_results", "GO_Enrichment")

  # Ranked GSEA
  observeEvent(list(input$gsea_identities, input$gsea_identity_source,
                    input$gsea_species, input$gsea_collection, input$gsea_ontology), {
    rv$gsea <- NULL
    xs_stage_set(shared, "gsea", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_gsea, {
    req(rv$dataset, input$gsea_identity_source, length(input$gsea_identities))
    rv$gsea <- NULL
    tryCatch({
      run_job("gsea", "Gene set enrichment analysis",
        function(tick) xs_enrichment_run(rv$dataset$object,
          identities = input$gsea_identities,
          identity_source = input$gsea_identity_source,
          analysis = "gsea", species = input$gsea_species,
          ontology = input$gsea_ontology %||% "BP",
          collection = input$gsea_collection %||% "hallmark",
          settings = xs_enrichment_settings(input, "gsea"),
          progress = function(frac, label) tick(label, frac)), function(z) {
      rv$gsea <- z
      if (length(rv$gsea$errors))
        showNotification(paste(names(rv$gsea$errors), rv$gsea$errors,
                               collapse = "; "), type = "warning", duration = NULL)
      })
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  xs_plot_box_server("gsea_plot", function() functional_plot(
    rv$gsea, input$gsea_plot_style %||% "dot",
    input$gsea_result_identity, input$gsea_term), registry,
    "GSEA", "GSEA", 11, 9)
  xs_table_box_server("gsea_table", function() if (!is.null(rv$gsea)) rv$gsea$table,
    registry, "GSEA_results", "GSEA")

  # Pathway Analysis: over-representation in cached MSigDB KEGG, Reactome,
  # WikiPathways or Hallmark gene sets
  observeEvent(list(input$pathway_identities, input$pathway_identity_source,
                    input$pathway_species, input$pathway_top_genes, input$pathway_database), {
    rv$pathway <- NULL
    xs_stage_set(shared, "pathway", 0, "Ready", "idle")
  }, priority = 10)
  observeEvent(input$run_pathway, {
    req(rv$dataset, input$pathway_identity_source, length(input$pathway_identities))
    rv$pathway <- NULL
    tryCatch({
      run_job("pathway", "Pathway analysis",
        function(tick) xs_enrichment_run(rv$dataset$object,
          identities = input$pathway_identities,
          identity_source = input$pathway_identity_source,
          analysis = "kegg_ora", species = input$pathway_species,
          pathway_db = input$pathway_database %||% "kegg",
          top_n = input$pathway_top_genes,
          settings = xs_enrichment_settings(input, "pathway"),
          progress = function(frac, label) tick(label, frac)), function(z) {
      rv$pathway <- z
      if (length(rv$pathway$errors))
        showNotification(paste(names(rv$pathway$errors), rv$pathway$errors,
                               collapse = "; "), type = "warning", duration = NULL)
      })
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  xs_plot_box_server("pathway_plot", function() functional_plot(
    rv$pathway, input$pathway_plot_style %||% "dot",
    input$pathway_result_identity, input$pathway_term), registry,
    "Pathway_analysis", "Pathway_Analysis", 11, 9)
  xs_table_box_server("pathway_table", function() if (!is.null(rv$pathway)) rv$pathway$table,
    registry, "Pathway_analysis_results", "Pathway_Analysis")

  update_enrichment_detail_controls <- function(result, identity_id, term_id) {
    if (is.null(result) || !inherits(result, "xs_enrichment_result")) {
      updateSelectInput(session, identity_id, choices = character())
      updateSelectInput(session, term_id, choices = character())
      return()
    }
    available <- names(Filter(function(x) !is.null(x) && nrow(as.data.frame(x)), result$results))
    current <- isolate(input[[identity_id]])
    selected <- choice(current, available)
    updateSelectInput(session, identity_id, choices = available, selected = selected)
    native <- if (length(selected)) as.data.frame(result$results[[selected]]) else NULL
    if (is.null(native) || !nrow(native)) {
      updateSelectInput(session, term_id, choices = character()); return()
    }
    term_choices <- stats::setNames(as.character(native$ID), as.character(native$Description))
    updateSelectInput(session, term_id, choices = term_choices,
      selected = choice(isolate(input[[term_id]]), unname(term_choices)))
  }
  observeEvent(list(rv$enrichment, input$enrich_result_identity),
    update_enrichment_detail_controls(rv$enrichment, "enrich_result_identity", "enrich_term"),
    ignoreNULL = FALSE)
  observeEvent(list(rv$gsea, input$gsea_result_identity),
    update_enrichment_detail_controls(rv$gsea, "gsea_result_identity", "gsea_term"),
    ignoreNULL = FALSE)
  observeEvent(list(rv$pathway, input$pathway_result_identity),
    update_enrichment_detail_controls(rv$pathway, "pathway_result_identity", "pathway_term"),
    ignoreNULL = FALSE)

  # Downloads
  xs_table_box_server("qc_audit", function() if (!is.null(rv$dataset))
    rv$dataset$qc_keep, registry, "QC_inclusion_audit", "Quality_Control")
  xs_table_box_server("data_provenance", function() if (!is.null(rv$dataset))
    rv$dataset$provenance %||% rv$dataset$sample_manifest,
    registry, "Input_provenance", "Data_Upload")
  xs_table_box_server("analysis_settings", function() {
    if (is.null(rv$dataset)) return(NULL)
    misc <- rv$dataset$object@misc
    fields <- intersect(c("xs_qc", "xs_normalization", "xs_feature_selection",
      "xs_pca_features", "xs_annotation_method", "xs_trajectory"), names(misc))
    rows <- lapply(fields, function(key) {
      value <- unlist(misc[[key]])
      data.frame(parameter = paste(key, names(value) %||% seq_along(value), sep = "."),
                 value = as.character(value), stringsAsFactors = FALSE)
    })
    if (length(rows)) do.call(rbind, rows) else NULL
  }, registry, "Analysis_parameters", "Session_Info")
  invalidate_downloads <- function() {
    for (p in c(rv$bulk_file, rv$object_file)) if (file.exists(p)) unlink(p)
    rv$bulk_file <- NULL; rv$object_file <- NULL
    shinyjs::hide("download_bulk"); shinyjs::hide("download_object")
  }
  observeEvent(list(rv$dataset, rv$markers, rv$condition_de, rv$pseudobulk, rv$moran,
                    rv$annotation_markers, rv$doublets, rv$doublet_map, rv$doublet_removed,
                    rv$niches, rv$neighborhood, rv$lr, rv$network, rv$enrichment,
                    rv$gsea, rv$pathway, rv$gene_plot, rv$gene_de, rv$trajectory_model,
                    rv$spatial_plot, rv$roi_selection, input$roi_group, input$marker_cluster, input$condition_column,
                    input$qc_spatial_metric, input$cluster_group_by, input$cluster_split_by,
                    input$qc_violin_points, rv$trajectory_genes, rv$trajectory_plot_genes,
                    rv$lr_pathway, input$lr_show_label, input$trajectory_label_groups,
                    input$trajectory_label_branch, input$trajectory_label_roots,
                    input$trajectory_label_leaves, input$trajectory_pt_label_groups,
                    input$trajectory_pt_label_branch, input$trajectory_pt_label_roots,
                    input$trajectory_pt_label_leaves, input$trajectory_feature_label,
                    input$roi_comp_group, input$enrich_plot_style,
                    input$enrich_result_identity, input$enrich_term,
                    input$gsea_plot_style, input$gsea_result_identity, input$gsea_term,
                    input$pathway_plot_style, input$pathway_result_identity,
                    input$pathway_term, input$cluster_labels, input$spatial_labels,
                    input$pca_group, input$moran_style,
                    input$annotation_marker_top, input$annotation_labels,
                    input$annotation_split, input$enrich_max_terms,
                    input$gsea_max_terms, input$pathway_max_terms), {
    invalidate_downloads()
  }, ignoreInit = TRUE, priority = 5)
  observeEvent(list(input$bulk_image_format, input$bulk_image_dpi, input$bulk_all_variants), {
    if (!is.null(rv$bulk_file) && file.exists(rv$bulk_file)) unlink(rv$bulk_file)
    rv$bulk_file <- NULL
    shinyjs::hide("download_bulk")
  }, ignoreInit = TRUE, priority = 5)
  observeEvent(input$prepare_object, {
    req(rv$dataset)
    tryCatch({
      if (!is.null(rv$object_file)) unlink(rv$object_file)
      rv$object_file <- NULL; shinyjs::hide("download_object")
      p <- tempfile("XeniumFlow_object_", tmpdir = session_dir, fileext = ".rds")
      run_job("object", "Preparing Seurat object", function(tick) {
          tick("Serialize current object", .1); saveRDS(rv$dataset$object, path, compress = FALSE)
          if (!file.exists(path) || file.info(path)$size <= 0) stop("Object serialization failed.")
          tick("Object ready", .99); path
        }, function(p) {
      rv$object_file <- p; shinyjs::show("download_object"); shinyjs::click("download_object")
        }, extra = list(path = p), fields = character(), background = FALSE)
    }, error = function(e) showNotification(conditionMessage(e), type = "error", duration = NULL))
  })
  output$download_object <- xs_download_handler(
    filename = function() paste0("XeniumFlow_object_", format(Sys.Date(), "%Y%m%d"), ".rds"),
    content = function(file) {
      req(rv$object_file, file.exists(rv$object_file))
      if (!file.copy(rv$object_file, file, overwrite = TRUE)) stop("Could not copy the prepared object.")
    }
  )
  # Bulk Downloads: one click prepares the ZIP in the background (live progress
  # on this page, in the Run Log and in the bottom-right notification), then the
  # browser download starts automatically.
  observeEvent(input$prepare_bulk, {
    tryCatch({
      if (!is.null(jobs$process)) stop("An analysis is already running; wait for it or cancel it in Run Log.")
      xs_validate_plot_export(input$bulk_image_format %||% "jpg", 10, 8,
        input$bulk_image_dpi %||% 300, multiple_formats = TRUE)
      if (!is.null(rv$bulk_file)) unlink(rv$bulk_file)
      rv$bulk_file <- NULL; shinyjs::hide("download_bulk")
      p <- tempfile("XeniumFlow_results_", tmpdir = session_dir, fileext = ".zip")
      xs_stage_set(shared, "download", 0.02, "Collecting completed figures and tables", "running")
      # Plain list copy of the registry: figures are drawn one by one while the
      # ZIP is written (in this R process), so the progress bar moves per figure.
      frozen <- list(plots = registry$plots, tables = registry$tables)
      run_job("download", "Download completed tables and figures", function(tick) {
        reg <- frozen
        if (isTRUE(input$bulk_all_variants)) {
          tick("Adding plot style and label variants", .03)
          reg <- xs_add_export_variants(reg, rv$dataset, input, rv)
        }
        xs_build_bulk_zip(reg, input$bulk_image_format %||% "jpg", 10, 8,
          input$bulk_image_dpi %||% 300, path, log_lines,
          progress = function(frac, label) tick(label, frac),
          auto_size = TRUE, run_log_lines = run_log_lines, run_history = run_history)
      }, function(path) {
      p <- path
      rv$bulk_file <- p; xs_stage_set(shared, "download", 1, "Bulk ZIP ready - download started", "complete")
      xs_log(shared, session, "Bulk export ready", "DONE")
      shinyjs::show("download_bulk"); shinyjs::click("download_bulk")
      }, extra = list(frozen = frozen, path = p, log_lines = shared$log_lines,
        run_log_lines = xs_console_read(console), run_history = console$history),
      fields = c("bulk_image_format", "bulk_image_dpi", "bulk_all_variants"), background = FALSE)
    }, error = function(e) {
      xs_stage_set(shared, "download", 1, conditionMessage(e), "failed")
      showNotification(conditionMessage(e), type = "error", duration = NULL)
    })
  })
  output$download_bulk <- xs_download_handler(
    filename = xs_bulk_zip_name,
    content = function(file) {
      req(rv$bulk_file, file.exists(rv$bulk_file))
      if (!file.copy(rv$bulk_file, file, overwrite = TRUE)) stop("Could not copy the prepared ZIP.")
    }
  )
  # The hidden download links are clicked from the server once their file is
  # ready, so their URLs must be sent even while they are hidden.
  outputOptions(output, "download_bulk", suspendWhenHidden = FALSE)
  outputOptions(output, "download_object", suspendWhenHidden = FALSE)
  output$export_inventory <- renderText({
    paste("Registered figures:", length(registry$plots), "\n",
          paste(names(registry$plots), collapse = ", "), "\n\n",
          "Registered tables:", length(registry$tables), "\n",
          paste(names(registry$tables), collapse = ", "))
  })

  # Included Analysis Sections (Bulk Downloads page): tables with results and
  # figures registered for each page; refreshed on demand and after each run.
  bulk_page_tab <- XS_PAGE_TABS
  # analysis steps that have completed; changes only when that set changes
  completed_steps <- reactiveVal(character())
  observe({
    z <- shared$stages %||% list()
    done <- sort(names(z)[vapply(z, function(x) identical(x$state, "complete"), logical(1))])
    completed_steps(done)
  })
  # Step-by-step sidebar (davis_lock_server() in davis_common.R): a page
  # unlocks when the step it needs has finished (XS_TAB_NEEDS, R/dashboard.R)
  xs_lock_level <- reactive({
    ds <- rv$dataset
    obj <- if (is.null(ds)) NULL else ds$object
    if (is.null(obj)) return(character())
    red <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character())
    md <- tryCatch(colnames(obj[[]]), error = function(e) character())
    c("loaded", if ("qc" %in% completed_steps() || "pca" %in% red) "qc", if ("pca" %in% red) "pca",
      if ("seurat_clusters" %in% md) "clustered")
  })
  xs_lock_needs <- XS_TAB_NEEDS[names(XS_TAB_NEEDS) %in% XS_TAB_MAP$tab]
  davis_lock_server(session,
    ready = lapply(stats::setNames(nm = names(xs_lock_needs)), function(tab) {
      need <- xs_lock_needs[[tab]]
      function() need %in% xs_lock_level()
    }),
    input_id = "tabs", home = "data", labels = stats::setNames(XS_TAB_MAP$label, XS_TAB_MAP$tab))
  bulk_summary_rows <- reactive({
    input$refresh_bulk_download_table
    rv$dataset; rv$markers; rv$condition_de; rv$moran; rv$niches; rv$neighborhood; rv$lr
    rv$network; rv$enrichment; rv$gsea; rv$pathway; rv$gene_plot; rv$trajectory_model
    rv$annotation_markers; rv$spatial_plot; rv$doublets; rv$pseudobulk; rv$roi_selection
    rv$subcluster; rv$domains; rv$gradient; rv$activity; rv$geary; rv$ripley; rv$lrscreen
    done_steps <- completed_steps()
    isolate({
      pages <- unique(c(vapply(registry$plots, function(x) x$page %||% "", character(1)),
                        vapply(registry$tables, function(x) x$page %||% "", character(1))))
      pages <- pages[nzchar(pages)]
      rows <- lapply(pages, function(pg) {
        tabs <- Filter(function(x) identical(x$page, pg), registry$tables)
        plots <- Filter(function(x) identical(x$page, pg), registry$plots)
        n_tab <- sum(vapply(tabs, function(x) {
          z <- tryCatch(x$fun(), error = function(e) NULL)
          !is.null(z) && (!is.data.frame(z) || nrow(z) > 0L)
        }, logical(1)))
        tab <- unname(bulk_page_tab[pg]); if (is.na(tab)) tab <- ""
        # pages with figures only (e.g. Normalization and PCA) count as done
        # when one of their analysis steps has completed
        step_ids <- names(XS_JOB_TABS)[XS_JOB_TABS == tab]
        step_done <- any(step_ids %in% done_steps)
        done <- n_tab > 0L || (length(plots) > 0L && step_done)
        data.frame(Section = if (nzchar(tab)) xs_tab_path(tab) else gsub("_", " ", pg),
          Folder = xs_export_folder(pg), Page = pg, Status = if (done) "Results available" else "Not run yet",
          Tables = n_tab, Figures = if (done) length(plots) else 0L,
          stringsAsFactors = FALSE)
      })
      out <- do.call(rbind, rows)
      order_key <- match(unname(bulk_page_tab[out$Page]), XS_TAB_MAP$tab)
      out <- out[order(ifelse(is.na(order_key), 99L, order_key), out$Folder), , drop = FALSE]
      # one row per page: pages with several ZIP folders are combined
      sections <- unique(out$Section)
      out <- do.call(rbind, lapply(sections, function(s) {
        z <- out[out$Section == s, , drop = FALSE]
        data.frame(Section = s, Folder = paste(unique(z$Folder), collapse = ", "),
          Status = if (any(z$Status == "Results available")) "Results available" else "Not run yet",
          Tables = sum(z$Tables), Figures = sum(z$Figures), stringsAsFactors = FALSE)
      }))
      session_row <- out$Section == xs_tab_path("session")
      out$Folder[session_row] <- paste0(out$Folder[session_row], "/ (+ session-info.txt)")
      out$Status[session_row] <- "Always included"
      rbind(out, data.frame(Section = c(xs_tab_path("console"), "Run record and export log"),
        Folder = c(paste0(xs_export_folder("Run_Log"), "/run-log.csv"), "RUN_REPORT.txt, EXPORT_LOG.txt, CONSOLE_LOG.txt"),
        Status = "Always included", Tables = c(1L, 0L), Figures = 0L, stringsAsFactors = FALSE))
    })
  })
  output$bulk_download_summary <- renderText({
    rows <- bulk_summary_rows()
    done <- rows[rows$Status == "Results available", , drop = FALSE]
    if (!nrow(done))
      return("No completed analyses are available for bulk download yet.\nThe ZIP always includes RUN_REPORT.txt, the Run Log and Session Info.")
    paste0(nrow(done), " section(s) with results: ", sum(done$Tables), " table(s) and up to ",
      sum(done$Figures), " figure(s) per image format.",
      "\nThe ZIP also includes RUN_REPORT.txt, EXPORT_LOG.txt, CONSOLE_LOG.txt, Run Log/run-log.csv and Session Info/session-info.txt.")
  })
  output$bulk_download_table <- renderDT({
    datatable(bulk_summary_rows(), rownames = FALSE, selection = "none",
      options = list(scrollX = TRUE, pageLength = 25, dom = "lfrtip"))
  })

  # Run Log page: run history, selected run and the full log download
  run_history <- reactive(console$history_rv())
  selected_run <- reactive({
    h <- run_history()
    if (!nrow(h)) return(NULL)
    i <- input$run_history_table_rows_selected
    if (length(i)) h[i[1], , drop = FALSE] else h[1, , drop = FALSE]
  })
  output$run_history_table <- renderDT({
    h <- run_history()[, c("run_id", "started_at", "finished_at", "section", "action",
                          "status", "duration", "message"), drop = FALSE]
    datatable(h, rownames = FALSE, selection = "single",
      options = list(scrollX = TRUE, pageLength = 10, order = list()))
  })
  output$run_history_selected_params <- renderText({
    x <- selected_run(); if (is.null(x)) "No run has been logged yet." else x$parameters[[1]]
  })
  output$run_history_selected_message <- renderText({
    x <- selected_run(); if (is.null(x)) "No run has been logged yet." else x$message[[1]]
  })
  output$download_run_history <- xs_download_handler(
    filename = function() paste0("XeniumFlow_run-log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
    content = function(file) utils::write.csv(isolate(run_history()), file, row.names = FALSE, na = "")
  )
  output$download_log <- xs_download_handler(
    filename = function() paste0("XeniumFlow_run_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"),
    content = function(file) {
      lines <- xs_console_read(console)
      writeLines(if (length(lines)) lines else shared$log_lines, file, useBytes = TRUE)
    }
  )
  key_pkgs <- c("shiny", "shinydashboard", "shinyWidgets", "Seurat", "SeuratObject", "Matrix",
                "ggplot2", "DT", "data.table", "sf", "arrow", "magick",
                "clusterProfiler", "igraph", "FNN", "edgeR", "statmod",
                "SingleR", "celldex", "httr", "jsonlite", "monocle3",
                "SingleCellExperiment", "enrichplot", "fgsea", "msigdbr",
                "ggridges", "ggrepel", "callr", "curl")
  package_table_fun <- function() data.frame(
    package = key_pkgs,
    version = vapply(key_pkgs, function(p) tryCatch(as.character(packageVersion(p)),
      error = function(e) "not installed"), character(1)), row.names = NULL)
  xs_table_box_server("package_table", package_table_fun, registry,
                      "Package_versions", "Session_Info")
  output$session_r <- renderValueBox(valueBox(paste("R", getRversion()), "R version",
                                               icon = icon("r-project"), color = "light-blue"))
  output$session_seurat <- renderValueBox(valueBox(as.character(packageVersion("Seurat")),
                                                    "Seurat", icon = icon("circle-nodes"), color = "green"))
  output$session_memory <- renderValueBox({
    invalidateLater(30000, session)
    mb <- round(sum(gc()[, 2]))
    valueBox(paste(mb, "MB"), "R memory in use", icon = icon("memory"), color = "purple")
  })
  output$session_info <- renderText(paste(capture.output(sessionInfo()), collapse = "\n"))
  output$download_session <- xs_download_handler(
    filename = function() paste0("XeniumFlow_session-info_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"),
    content = function(file) writeLines(c("XeniumFlow session report", paste("Generated:", Sys.time()),
                                          paste("XeniumFlow version:", XS_VERSION),
                                          "", capture.output(sessionInfo())), file)
  )

  last_activity <- reactiveVal(Sys.time())
  idle_closing <- reactiveVal(FALSE)
  close_idle_session <- function() {
    if (isTRUE(idle_closing())) return(invisible(NULL))
    idle_closing(TRUE)
    xs_log(shared, session, "Session closed after 24 hours of inactivity", "SESSION")
    session$sendCustomMessage("xs-idle-close", list())
    showNotification("This XeniumFlow session is closing after 24 hours of inactivity.",
                     type = "warning", duration = 3)
    later::later(function() try(session$close(), silent = TRUE), 2)
  }
  observeEvent(input$xs_activity, {
    last_activity(Sys.time())
  }, ignoreInit = TRUE)
  observe({
    invalidateLater(60000, session)
    if (!isTRUE(idle_closing()) &&
        as.numeric(difftime(Sys.time(), last_activity(), units = "secs")) >= 86400)
      close_idle_session()
  })
  observeEvent(input$xs_idle_timeout, {
    close_idle_session()
  }, ignoreInit = TRUE)

  session$onSessionEnded(function() {
    # Only the generated, session-owned directory is removed; original uploads
    # and the user's source files are never modified.
    try(unlink(session_dir, recursive = TRUE), silent = TRUE)
  })
}
