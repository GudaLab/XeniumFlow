# A private R process keeps Shiny's websocket/event loop free while analyses run.
# The analysis inputs travel in a private RDS file (job_file), not in callr's
# argument list: callr calls the worker through do.call(), which would put the
# whole dataset into the call stack, and Seurat functions that deparse
# sys.calls() (ScaleData via Parenting()) then take many minutes on full-size
# Xenium data.
xs_worker <- function(app_dir, job_file, steps, events, has_secrets = FALSE) {
  setwd(app_dir)
  # The worker never installs packages: the app checked them at start.
  Sys.setenv(DAVIS_WORKER = "1")
  source("global.R", local = globalenv())
  job <- readRDS(job_file)
  unlink(job_file)
  args <- job$args; fun <- job$fun
  rm(job)
  # Credentials travel through an anonymous pipe, never callr's serialized args.
  if (isTRUE(has_secrets)) {
    input_pipe <- file("stdin", open = "r")
    secret_line <- readLines(input_pipe, n = 1L, warn = FALSE)
    close(input_pipe)
    if (length(secret_line) != 1L) stop("Worker credential transfer failed.")
    args$extra <- c(args$extra, jsonlite::fromJSON(secret_line, simplifyVector = FALSE))
    secret_line <- NULL
  }
  environment(fun) <- globalenv()
  emit <- function(kind, text, fraction = NULL) {
    cat(jsonlite::toJSON(list(kind = kind, text = as.character(text),
      fraction = fraction), auto_unbox = TRUE, null = "null"), "\n",
      file = events, append = TRUE, sep = "")
  }
  i <- 0L
  tick <- function(detail = NULL, fraction = NULL) {
    i <<- i + 1L
    emit("progress", detail %||% steps[min(i, length(steps))],
      fraction %||% min(.99, i / max(1L, length(steps))))
  }
  result <- withCallingHandlers(fun(args, tick),
    message = function(m) { emit("MESSAGE", conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { emit("WARNING", conditionMessage(w)); invokeRestart("muffleWarning") })
  # Figures made inside the analysis keep its local variables (the whole
  # dataset, intermediate copies); those are not sent back to the app
  # (davis_drop_hidden_copies(), R/davis_common.R).
  if (exists("davis_drop_hidden_copies", mode = "function")) try(davis_drop_hidden_copies(result), silent = TRUE)
  result
}

# Once the pages have taken the result of an analysis, the memory it used is
# given back to the system (garbage collection, then on Linux malloc_trim) and
# the Run Log says how much this R session now uses (R/davis_common.R).
xs_release_memory_soon <- function(shared, session, delay = 2) {
  if (!exists("davis_release_memory", mode = "function")) return(invisible(FALSE))
  later::later(function() {
    if (isTRUE(tryCatch(session$isClosed(), error = function(e) FALSE))) return(invisible())
    shiny::withReactiveDomain(session, shiny::isolate(davis_release_memory(
      log = function(text) xs_log(shared, session, paste("[Memory]", text)))))
  }, delay)
  invisible(TRUE)
}
# Plain message of an error from the background worker: callr wraps it as
# "! in callr subprocess. Caused by error in `...`: ! <message>"; show only
# the original message.
xs_job_error_text <- function(e) {
  while (inherits(e, "callr_error") && inherits(e$parent, "condition")) e <- e$parent
  msg <- tryCatch(conditionMessage(e), error = function(x) "The analysis failed.")
  msg <- gsub("\033\\[[0-9;]*m", "", paste(msg, collapse = " "))
  msg <- trimws(sub("^!\\s*", "", msg))
  if (grepl("crashed or was killed|could not start R", msg))
    msg <- paste("The background R process stopped unexpectedly, most often because the computer ran",
      "out of memory. Close other programs or analyses and try again; for large datasets use fewer",
      "cells or groups (Trajectory: a smaller 'Maximum principal graph nodes').")
  msg
}
xs_job_manager <- function(shared, session, session_dir) {
  state <- new.env(parent = emptyenv()); state$process <- NULL; state$closed <- FALSE
  state$start <- function(id, title, args, fun, success, valid = function() TRUE, secrets = list(),
                          params = "", commands = character()) {
    if (!is.null(state$process)) stop("An analysis is already running. Wait for completion or cancel it.")
    if (!requireNamespace("callr", quietly = TRUE)) stop("Install the optional callr package to run background analyses.")
    events <- tempfile("events_", session_dir)
    out <- tempfile("stdout_", session_dir); err <- tempfile("stderr_", session_dir)
    environment(fun) <- globalenv()
    state$id <- id
    xs_run_begin(session, id, title, params, commands)
    xs_stage_set(shared, id, 0, title, "running", session)
    xs_log(shared, session, paste(title, "started in background"))
    job_file <- tempfile("job_", session_dir, fileext = ".rds")
    saveRDS(list(args = args, fun = fun), job_file, compress = FALSE)
    Sys.chmod(job_file, "0600")
    state$process <- tryCatch(callr::r_bg(xs_worker,
      args = list(app_dir = XS_APP_DIR, job_file = job_file,
        steps = rep(title, 5L), events = events, has_secrets = length(secrets) > 0L),
      stdout = out, stderr = err, stdin = if (length(secrets)) "|" else NULL,
      supervise = TRUE, wd = XS_APP_DIR), error = function(e) {
        unlink(job_file)
        xs_run_end(session, FALSE, paste("Could not start the background R process:", conditionMessage(e)))
        stop(e)
      })
    if (length(secrets)) {
      tryCatch(state$process$write_input(paste0(jsonlite::toJSON(secrets, auto_unbox = TRUE), "\n")),
        error = function(e) {
          state$process$kill(); state$process <- NULL
          xs_run_end(session, FALSE, "Could not securely transfer credentials to the worker.")
          stop("Could not securely transfer credentials to the worker.")
        })
      secrets <- NULL
    }
    owner <- state$process
    session$sendCustomMessage("xs-job-busy", TRUE)
    positions <- c(0L, 0L, 0L)
    drain <- function() {
      for (i in 1:3) {
        path <- c(events, out, err)[i]
        if (!file.exists(path)) next
        lines <- readLines(path, warn = FALSE)
        if (length(lines) <= positions[i]) next
        fresh <- lines[seq.int(positions[i] + 1L, length(lines))]
        positions[i] <<- length(lines)
        if (i > 1L) {
          # text progress bars of R packages (pbapply, pbmcapply, txtProgressBar)
          # would add hundreds of lines to the Run Log; keep other output
          fresh <- sub(".*\r", "", fresh)
          fresh <- fresh[!grepl("^\\s*\\|[ =>+*-]*\\|?\\s*([0-9]+%.*)?$", fresh)]
        }
        for (line in fresh[nzchar(trimws(fresh))]) {
          event <- if (i == 1L) tryCatch(jsonlite::fromJSON(line), error = function(e) NULL) else NULL
          if (is.null(event)) xs_log(shared, session, line, if (i == 3L) "MESSAGE" else "OUTPUT") else {
            xs_log(shared, session, event$text, if (event$kind == "progress") "INFO" else event$kind)
            if (event$kind == "progress") {
              xs_stage_set(shared, id, event$fraction, event$text, "running", session)
              xs_run_update(session, event$fraction, event$text)
            }
          }
        }
      }
      xs_console_flush(xs_console_get(session))
    }
    poll <- function() {
      if (state$closed || is.null(state$process) || !identical(state$process, owner)) return(invisible(NULL))
      shiny::withReactiveDomain(session, shiny::isolate({
        drain()
        if (state$process$is_alive()) {
          later::later(poll, .3)
        } else {
          process <- state$process; state$process <- NULL
          session$sendCustomMessage("xs-job-busy", FALSE)
          if (id == "load") shiny::removeNotification("example_download", session = session)
          tryCatch({
            result <- process$get_result()
            if (!isTRUE(valid())) stop("Inputs changed during analysis; stale result discarded. Please run again.")
            success(result)
            diagnostic <- if (inherits(result, "xs_enrichment_result")) xs_enrichment_diagnostics(result) else NULL
            failed <- !is.null(diagnostic) && all(diagnostic$status == "failed")
            label <- if (is.null(diagnostic)) "Complete" else paste(
              sum(diagnostic$enriched_terms), "enriched terms;",
              sum(diagnostic$status == "failed"), "failed identities")
            xs_stage_set(shared, id, 1, label, if (failed) "failed" else "complete", session)
            xs_log(shared, session, paste(title, label), if (failed) "ERROR" else "DONE")
            xs_run_end(session, !failed, if (failed) label else paste(title, "-", label))
          }, error = function(e) {
            msg <- xs_job_error_text(e)
            xs_stage_set(shared, id, 1, msg, "failed", session)
            xs_log(shared, session, paste(title, msg), "ERROR")
            xs_run_end(session, FALSE, msg)
            shiny::showNotification(msg, type = "error", duration = NULL, session = session)
          })
          unlink(c(events, out, err, job_file))
          process <- NULL
          xs_release_memory_soon(shared, session)
        }
      }))
    }
    later::later(poll, .1)
    invisible(TRUE)
  }
  state$cancel <- function() {
    if (is.null(state$process)) return(invisible(FALSE))
    state$process$kill(); state$process <- NULL
    unlink(list.files(session_dir, pattern = "^job_.*[.]rds$", full.names = TRUE))
    xs_release_memory_soon(shared, session)
    if (state$id == "load") shiny::removeNotification("example_download", session = session)
    session$sendCustomMessage("xs-job-busy", FALSE)
    xs_stage_set(shared, state$id, 0, "Cancelled; previous data preserved", "idle", session)
    xs_log(shared, session, "Background analysis cancelled", "WARNING")
    xs_run_end(session, FALSE, "Cancelled by the user; previous data preserved.", status = "Cancelled")
  }
  session$onSessionEnded(function() {
    state$closed <- TRUE
    if (!is.null(state$process)) state$process$kill()
  })
  state
}

# A copy of a Seurat object with only what a background analysis needs (the
# default assay with the given layers, the given reductions and the metadata),
# so the worker process does not load the whole dataset (raw object, images,
# boundaries, transcripts, scaled data).
xs_slim_object <- function(obj, layers = c("counts", "data"), reductions = character()) {
  assay <- if ("Xenium" %in% names(obj@assays) && "counts" %in% layers) "Xenium" else Seurat::DefaultAssay(obj)
  slim <- obj
  Seurat::DefaultAssay(slim) <- assay
  for (a in setdiff(names(slim@assays), assay)) slim[[a]] <- NULL
  keep <- intersect(layers, SeuratObject::Layers(slim[[assay]]))
  if (!length(keep)) keep <- "counts"
  for (l in setdiff(SeuratObject::Layers(slim[[assay]]), keep))
    suppressWarnings(SeuratObject::LayerData(slim, assay = assay, layer = l) <- NULL)
  slim@reductions <- slim@reductions[intersect(reductions, names(slim@reductions))]
  slim@graphs <- list(); slim@neighbors <- list(); slim@images <- list(); slim@commands <- list()
  slim
}

# ---------------------------------------------------------------------------
# Cancel running analysis for runs in this R process (Bulk ZIP and the .rds
# export, which draw every figure of the session). Shiny reads no input while
# such a run is busy, so the Cancel button also calls a session URL
# (session$registerDataObj); the run checks it at each figure or table
# (xs_sync_cancel_point) and stops there. Earlier results are kept.
# ---------------------------------------------------------------------------
xs_sync_cancel_init <- function(session) {
  cc <- new.env(parent = emptyenv())
  cc$active <- FALSE; cc$requested <- FALSE; cc$polled <- 0
  cc$url <- tryCatch(session$registerDataObj("xs_cancel_sync", cc, function(data, req) {
    running <- isTRUE(data$active)
    if (running) data$requested <- TRUE
    shiny::httpResponse(200L, "application/json", sprintf('{"running":%s}', if (running) "true" else "false"),
                        headers = list("Cache-Control" = "no-store"))
  }), error = function(e) NULL)
  if (!is.null(cc$url)) session$sendCustomMessage("xs-cancel-url", list(url = cc$url))
  session$userData$xs_sync_cancel <- cc
  cc
}

# A safe point: lets R answer the Cancel request (at most every 0.25 s) and
# stops the run here when it was pressed.
xs_sync_cancel_point <- function(cc) {
  if (!is.environment(cc) || !isTRUE(cc$active)) return(invisible(FALSE))
  if (!isTRUE(cc$requested)) {
    now <- as.numeric(Sys.time())
    if (now - cc$polled < 0.25) return(invisible(FALSE))
    cc$polled <- now
    tryCatch({
      ran <- later::run_now(0); k <- 0L
      while (isTRUE(ran) && k < 10L && !isTRUE(cc$requested)) { ran <- later::run_now(0.05); k <- k + 1L }
    }, error = function(e) NULL)
  }
  if (isTRUE(cc$requested))
    stop(structure(class = c("xs_cancelled", "condition"),
                   list(message = "Cancelled by the user; previous data preserved.", call = NULL)))
  invisible(FALSE)
}
