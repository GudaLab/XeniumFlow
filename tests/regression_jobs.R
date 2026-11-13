#!/usr/bin/env Rscript
source("global.R")
local({
  tmp <- tempfile("xs_jobs_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  seen_running <- FALSE; result <- NULL
  shiny::testServer(function(input, output, session) {
    shared <- reactiveValues(stages = list(), log_lines = character())
    jobs <- xs_job_manager(shared, session, tmp)
  }, {
    jobs$start("test", "Live logging fixture", list(), function(args, tick) {
      for (i in 1:6) { tick(paste("live phase", i), i/7); Sys.sleep(.3) }
      42L
    }, function(value) result <<- value)
    deadline <- Sys.time() + 90
    while (!is.null(jobs$process) && Sys.time() < deadline) {
      later::run_now(.1); session$flushReact()
      if (any(grepl("live phase", isolate(shared$log_lines))) &&
          !is.null(jobs$process) && jobs$process$is_alive()) seen_running <- TRUE
    }
    stopifnot(is.null(jobs$process), seen_running, identical(result, 42L),
      identical(isolate(shared$stages)$test$state, "complete"))
    # Credentials use stdin, not serialized worker arguments or log files.
    secret_ok <- FALSE
    jobs$start("private", "Private transfer fixture", list(extra = list()),
      function(args, tick) {
        tick("Private input received", .5)
        is.character(args$extra$credential) && nchar(args$extra$credential) == 27L
      }, function(value) secret_ok <<- value,
      secrets = list(credential = "test-only-private-token-123"))
    deadline <- Sys.time() + 90
    while (!is.null(jobs$process) && Sys.time() < deadline) {
      later::run_now(.1); session$flushReact()
    }
    stopifnot(isTRUE(secret_ok),
      !any(grepl("test-only-private-token", isolate(shared$log_lines), fixed = TRUE)))
    # A stale result must never be published.
    jobs$start("stale", "Stale fixture", list(), function(args, tick) 99L,
      function(value) stop("Stale callback must not run"), valid = function() FALSE)
    deadline <- Sys.time() + 90
    while (!is.null(jobs$process) && Sys.time() < deadline) {
      later::run_now(.1); session$flushReact()
    }
    stopifnot(identical(isolate(shared$stages)$stale$state, "failed"))
    jobs$start("cancel", "Cancellation fixture", list(), function(args, tick) {
      Sys.sleep(30); 1
    }, function(value) stop("Cancelled callback must not run"))
    jobs$cancel()
    stopifnot(is.null(jobs$process), isolate(shared$stages)$cancel$state == "idle")
    message("PASS: progress before worker completion, stale-result rejection, cancellation")
  })
})
