# =============================================================================
# R/run_log.R  (XeniumFlow)
#
# Live run log, live progress bar and run history, in the style of the
# VisiumFlow / GeomxFlow Run Log page.
#
# Every Shiny session gets its own plain-text run log (in the private session
# folder). It records page changes, button clicks, the parameters and R code of
# every analysis run, and everything the background analysis worker prints:
# output, messages, warnings and errors. Lines stream to the Live Console on the
# Run Log page (custom message "xs-console-append") and the whole log is saved
# as CONSOLE_LOG.txt in the Bulk Downloads ZIP.
#
# Each analysis run (one click of a run button) also drives
#   * the live progress bar and Current Run fields of the Run Log page
#     ("xs-run-progress" / "xs-run-meta"),
#   * the percentage badge of the Run Log item in the sidebar,
#   * Shiny's progress notification in the bottom-right corner,
#   * the Run History table.
# =============================================================================

xs_console_timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

xs_console_strip_ansi <- function(x) gsub("\033\\[[0-9;]*[A-Za-z]", "", x, perl = TRUE)

xs_console_empty_history <- function() data.frame(
  run_id = character(), started_at = character(), finished_at = character(),
  section = character(), action = character(), status = character(),
  duration = character(), parameters = character(), message = character(),
  stringsAsFactors = FALSE)

xs_console_start <- function(session, dir = tempdir(), app_name = "XeniumFlow") {
  logger <- new.env(parent = emptyenv())
  logger$session <- session
  logger$path <- file.path(dir, paste0(app_name, "_run_log.txt"))
  logger$pending <- list()
  logger$last_send <- 0
  logger$counter <- 0L
  logger$run <- NULL
  logger$history <- xs_console_empty_history()
  logger$history_rv <- shiny::reactiveVal(logger$history)
  file.create(logger$path, showWarnings = FALSE)
  try(session$userData$xs_console <- logger, silent = TRUE)
  shiny_version <- tryCatch(as.character(utils::packageVersion("shiny")), error = function(e) "unknown")
  xs_console_write(logger, c(
    sprintf("==================== %s run log ====================", app_name),
    paste("Session started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0(R.version.string, " | ", R.version$platform, " | shiny ", shiny_version,
           " | XeniumFlow ", if (exists("XS_VERSION")) XS_VERSION else ""),
    paste("App folder:", if (exists("XS_APP_DIR")) XS_APP_DIR else getwd()),
    "Lines starting with '>' are the R code an analysis runs in the background worker. Printed",
    "output, messages, warnings and errors of the worker follow. [Navigation], [Button] and",
    "[Download] lines record what was clicked; every run lists the parameters it used.",
    "====================================================================="), "info", flush = TRUE)
  logger
}

xs_console_get <- function(session = shiny::getDefaultReactiveDomain()) {
  if (is.null(session)) return(NULL)
  if (is.environment(session) && !is.null(session$path) && !is.null(session$pending)) return(session)
  tryCatch(session$userData$xs_console, error = function(e) NULL)
}

xs_console_open <- function(logger) {
  !is.null(logger$session) &&
    !isTRUE(tryCatch(logger$session$isClosed(), error = function(e) FALSE))
}

xs_console_send <- function(logger) {
  if (is.null(logger) || !length(logger$pending)) return(invisible(FALSE))
  entries <- logger$pending
  logger$pending <- list()
  logger$last_send <- as.numeric(Sys.time())
  if (!xs_console_open(logger)) return(invisible(FALSE))
  for (start in seq(1L, length(entries), by = 1000L)) {
    chunk <- entries[start:min(length(entries), start + 999L)]
    tryCatch(logger$session$sendCustomMessage("xs-console-append", list(entries = chunk)),
             error = function(e) NULL)
  }
  invisible(TRUE)
}

# type: cmd, out, message, warning, error, event, nav, click, success, info.
# It only sets the colour in the browser.
xs_console_write <- function(logger, text, type = "out", flush = NULL) {
  if (is.null(logger)) return(invisible(FALSE))
  tryCatch({
    text <- as.character(unlist(text, use.names = FALSE))
    text <- text[!is.na(text)]
    if (!length(text)) return(invisible(FALSE))
    text <- iconv(enc2utf8(text), from = "UTF-8", to = "UTF-8", sub = "?")
    text[is.na(text)] <- ""
    lines <- unlist(strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE), use.names = FALSE)
    if (!length(lines)) lines <- ""
    lines <- sub("^.*\r", "", sub("\r+$", "", xs_console_strip_ansi(lines)))
    cat(paste0(lines, "\n"), file = logger$path, append = TRUE, sep = "")
    shown <- ifelse(nchar(lines, allowNA = TRUE) > 4000, paste0(substr(lines, 1, 4000), " ... [line truncated]"), lines)
    logger$pending <- c(logger$pending, lapply(shown, function(line) list(t = type, x = line)))
    if (is.null(flush)) {
      recent <- (as.numeric(Sys.time()) - logger$last_send) < 0.1
      flush <- !(type %in% c("out", "message") && recent && length(logger$pending) < 200L)
    }
    if (isTRUE(flush)) xs_console_send(logger)
    invisible(TRUE)
  }, error = function(e) invisible(FALSE))
}

xs_console_flush <- function(logger) xs_console_send(logger)

# Timestamped line for user actions (navigation, clicks, downloads, runs).
xs_console_event <- function(session, text, type = "event") {
  logger <- xs_console_get(session)
  if (is.null(logger)) return(invisible(FALSE))
  text <- as.character(unlist(text, use.names = FALSE))
  if (!length(text)) return(invisible(FALSE))
  text[1] <- paste0("[", xs_console_timestamp(), "] ", text[1])
  xs_console_write(logger, text, type, flush = TRUE)
}

# xs_log() levels -> console colours
xs_console_type <- function(level) {
  switch(toupper(as.character(level %||% "INFO")),
    MESSAGE = "message", WARNING = "warning", ERROR = "error", DONE = "success",
    OUTPUT = "out", SESSION = "info", CMD = "cmd", NAV = "nav", CLICK = "click",
    "event")
}

xs_console_read <- function(logger) {
  if (is.null(logger) || !file.exists(logger$path)) return(character())
  xs_console_flush(logger)
  tryCatch(readLines(logger$path, warn = FALSE, encoding = "UTF-8"), error = function(e) character())
}

xs_console_format_seconds <- function(start_time) {
  secs <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  if (!is.finite(secs)) return("")
  if (secs < 60) sprintf("%.1f s", secs) else if (secs < 3600)
    sprintf("%d min %02d s", as.integer(secs %/% 60), as.integer(round(secs %% 60))) else
    sprintf("%d h %02d min", as.integer(secs %/% 3600), as.integer(round((secs %% 3600) / 60)))
}

xs_console_sensitive <- function(x) grepl("api_key|apikey|password|secret|token", x, ignore.case = TRUE)

# Short readable value of an input for the log.
xs_console_format_value <- function(value) {
  if (is.null(value) || !length(value)) return("(none)")
  if (is.data.frame(value)) {
    if ("name" %in% names(value)) return(paste0("uploaded: ", paste(value$name, collapse = ", ")))
    return(sprintf("<data.frame %d x %d>", nrow(value), ncol(value)))
  }
  if (is.list(value)) value <- unlist(value, use.names = FALSE)
  if (is.atomic(value)) {
    text <- as.character(value); text[is.na(text)] <- "NA"
    text <- paste(text, collapse = ", ")
    if (nchar(text) > 300) text <- paste0(substr(text, 1, 297), "...")
    return(if (nzchar(text)) text else "\"\"")
  }
  sprintf("<%s>", class(value)[1])
}

xs_console_format_params <- function(inputs, fields) {
  fields <- unique(fields[!is.na(fields) & nzchar(fields)])
  fields <- fields[!xs_console_sensitive(fields)]
  if (!length(fields)) return("No parameters for this run.")
  values <- vapply(fields, function(f) xs_console_format_value(inputs[[f]]), character(1))
  paste0(fields, " = ", values, collapse = "\n")
}

# "> code" lines for the function an analysis runs (like the R console).
xs_console_code_lines <- function(code, max_lines = 40L) {
  lines <- tryCatch({
    b <- body(code)
    stmts <- if (is.call(b) && identical(b[[1]], as.name("{"))) as.list(b)[-1] else list(b)
    unlist(lapply(stmts, function(s) {
      d <- deparse(s, width.cutoff = 100L)
      c(paste0("> ", d[1]), if (length(d) > 1L) paste0("+ ", d[-1]))
    }), use.names = FALSE)
  }, error = function(e) character())
  if (length(lines) > max_lines)
    lines <- c(lines[seq_len(max_lines - 1L)], sprintf("+ ... (%d more lines)", length(lines) - max_lines + 1L))
  paste0("    ", lines)
}

# ---------------------------------------------------------------------------
# Runs: live progress, Current Run fields, notification and history
# ---------------------------------------------------------------------------
xs_run_send_meta <- function(logger, ...) {
  meta <- list(...)
  meta <- meta[!vapply(meta, is.null, logical(1))]
  if (xs_console_open(logger))
    tryCatch(logger$session$sendCustomMessage("xs-run-meta", meta), error = function(e) NULL)
  invisible(NULL)
}

xs_run_send_progress <- function(logger, force = FALSE) {
  run <- logger$run
  if (is.null(run) || !xs_console_open(logger)) return(invisible(FALSE))
  now <- as.numeric(Sys.time())
  if (!force && now - (run$last_sent %||% 0) < 0.15) return(invisible(FALSE))
  run$last_sent <- now
  activity <- gsub("[[:space:]]+", " ", trimws(run$activity %||% ""))
  if (nchar(activity) > 240) activity <- paste0(substr(activity, 1, 237), "...")
  tryCatch(logger$session$sendCustomMessage("xs-run-progress", list(
    run = run$run_id, state = run$state, title = run$title, section = run$section,
    percent = round(run$percent, 1), step_label = run$step_label %||% "", activity = activity,
    elapsed_ms = round(1000 * as.numeric(difftime(Sys.time(), run$started, units = "secs"))))),
    error = function(e) NULL)
  invisible(TRUE)
}

xs_run_history_set <- function(logger, history) {
  logger$history <- history
  tryCatch(logger$history_rv(history), error = function(e) NULL)
  invisible(history)
}

xs_run_begin <- function(session, id, title, params = "", commands = character()) {
  logger <- xs_console_get(session)
  if (is.null(logger)) return(invisible(NULL))
  if (!is.null(logger$run) && identical(logger$run$state, "running")) xs_run_end(session, FALSE, "Superseded by a new run.")
  logger$counter <- logger$counter + 1L
  run <- new.env(parent = emptyenv())
  run$run_id <- sprintf("run_%03d", logger$counter)
  run$id <- id; run$title <- title; run$section <- xs_job_section(id)
  run$started <- Sys.time(); run$state <- "running"; run$percent <- 0
  run$step_label <- "Starting"; run$activity <- "Preparing..."; run$last_sent <- 0
  run$params <- if (nzchar(params %||% "")) params else "No parameters for this run."
  logger$run <- run
  started <- format(run$started, "%Y-%m-%d %H:%M:%S")
  entry <- data.frame(run_id = run$run_id, started_at = started, finished_at = "",
    section = run$section, action = title, status = "Running", duration = "",
    parameters = run$params, message = "Run started.", stringsAsFactors = FALSE)
  xs_run_history_set(logger, rbind(entry, logger$history))
  xs_console_event(session, sprintf("[Run] %s started (%s)", title, run$section), "event")
  xs_console_write(logger, c("    Parameters:", paste0("      ", strsplit(run$params, "\n", fixed = TRUE)[[1]])),
                   "event", flush = TRUE)
  if (length(commands)) xs_console_write(logger, commands, "cmd", flush = TRUE)
  xs_run_send_meta(logger, section = run$section, action = title, status = "Running",
                   started = started, finished = "", params = run$params)
  run$notice <- tryCatch({
    p <- shiny::Progress$new(logger$session, min = 0, max = 100)
    tab <- xs_job_tab(id)
    page <- if (nzchar(tab)) xs_tab_label(tab) else "XeniumFlow"
    p$set(message = if (identical(tolower(page), tolower(title))) title else paste(page, title, sep = " - "),
          detail = "Starting...", value = 0)
    p
  }, error = function(e) NULL)
  xs_run_send_progress(logger, force = TRUE)
  invisible(run)
}

xs_run_update <- function(session, fraction = NULL, text = NULL) {
  logger <- xs_console_get(session)
  run <- if (is.null(logger)) NULL else logger$run
  if (is.null(run) || !identical(run$state, "running")) return(invisible(FALSE))
  if (!is.null(fraction) && length(fraction) == 1L && is.finite(as.numeric(fraction)))
    run$percent <- max(run$percent, min(99, 100 * as.numeric(fraction)))
  if (!is.null(text) && length(text) && nzchar(text[1])) {
    run$step_label <- as.character(text[1]); run$activity <- ""
  }
  if (!is.null(run$notice)) {
    detail <- run$step_label %||% ""
    if (nchar(detail) > 160) detail <- paste0(substr(detail, 1, 157), "...")
    tryCatch(run$notice$set(value = run$percent, detail = sprintf("%d%% | %s", floor(run$percent), detail)),
             error = function(e) NULL)
  }
  xs_run_send_progress(logger, force = FALSE)
}

xs_run_end <- function(session, ok = TRUE, message = NULL, status = NULL) {
  logger <- xs_console_get(session)
  run <- if (is.null(logger)) NULL else logger$run
  if (is.null(run) || !identical(run$state, "running")) return(invisible(FALSE))
  status <- status %||% if (isTRUE(ok)) "Completed" else "Failed"
  elapsed <- xs_console_format_seconds(run$started)
  message <- message %||% if (isTRUE(ok)) "Completed successfully." else "Run failed."
  run$state <- switch(status, Completed = "completed", Cancelled = "cancelled", "failed")
  if (identical(run$state, "completed")) {
    run$percent <- 100; run$step_label <- "All steps finished"; run$activity <- sprintf("Finished in %s", elapsed)
  } else {
    run$step_label <- sprintf("%s after %s", if (status == "Cancelled") "Cancelled" else "Stopped", elapsed)
    run$activity <- message
  }
  finished <- xs_console_timestamp()
  history <- logger$history
  i <- match(run$run_id, history$run_id)
  if (!is.na(i)) {
    history$status[i] <- status; history$finished_at[i] <- finished
    history$duration[i] <- elapsed; history$message[i] <- message
    xs_run_history_set(logger, history)
  }
  if (!is.null(run$notice)) tryCatch(run$notice$close(), error = function(e) NULL)
  run$notice <- NULL
  xs_console_event(session, sprintf("[Run] %s %s after %s%s", run$title, tolower(status), elapsed,
    if (identical(run$state, "completed")) "" else paste0(": ", message)),
    if (identical(run$state, "completed")) "success" else if (status == "Cancelled") "warning" else "error")
  xs_run_send_meta(logger, status = status, finished = finished)
  xs_run_send_progress(logger, force = TRUE)
  invisible(TRUE)
}
