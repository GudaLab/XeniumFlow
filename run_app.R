#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
app_dir <- if (length(script_arg)) dirname(sub("^--file=", "", script_arg[[1]])) else "."
app_dir <- normalizePath(app_dir, mustWork = TRUE)
port <- suppressWarnings(as.numeric(Sys.getenv("XS_DAVIS_PORT", "3838")))
if (length(port) != 1L || !is.finite(port) || port != floor(port) || port < 1 || port > 65535)
  stop("XS_DAVIS_PORT must be an integer between 1 and 65535.")
shiny::runApp(app_dir, host = Sys.getenv("XS_DAVIS_HOST", "127.0.0.1"),
              port = as.integer(port),
              launch.browser = interactive())
