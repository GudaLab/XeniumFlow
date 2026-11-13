#!/usr/bin/env Rscript
# Mixed-cell review in the Shiny server: removal needs selected cells, the
# selection helpers work, and background-worker errors are shown without the
# callr wrapper. Does not need scDblFinder (the screen result is a fixture).
source("global.R")
options(xs.jobs.synchronous = TRUE)
local({
  set.seed(20)
  counts <- matrix(rnbinom(100 * 400, mu = 5, size = 2), nrow = 100,
    dimnames = list(paste0("G", 1:100), paste0("fixture_", 1:400)))
  md <- data.frame(sample = rep(c("S1", "S2"), each = 200),
    condition = rep(c("Control", "Treatment"), each = 200),
    center_x = rep(1:200, 2), center_y = rnorm(400), cell_area = 100,
    row.names = colnames(counts))
  raw <- CreateSeuratObject(Matrix(counts, sparse = TRUE), assay = "Xenium", meta.data = md)
  obj <- xs_cluster(xs_preprocess(raw, nfeatures = 50, npcs = 10), dims = 10, k = 10)
  ds <- list(object = obj, raw_object = raw, images = list(), extents = list())
  review <- data.frame(cell = colnames(obj), sample = obj$sample,
    previous_cluster = as.character(obj$seurat_clusters), score = runif(400),
    flag = ifelse(seq_len(400) %% 40 == 0, "doublet", "singlet"),
    expected_fraction = .05, method = "fixture", stringsAsFactors = FALSE)

  tmp <- tempfile("xs_doublet_ui_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  Sys.setenv(XS_DAVIS_VISITOR_FILE = file.path(tmp, "visits.txt"))
  server <- source("server.R", local = TRUE)$value
  shiny::testServer(server, {
    rv$dataset <- ds; rv$doublets <- review
    session$flushReact()
    # No selection: nothing is removed and no worker is started.
    session$setInputs(doublet_remove_confirm = TRUE, remove_doublets = 1L)
    stopifnot(ncol(rv$dataset$object) == 400L, !is.null(rv$doublets))
    # Selected rows, but no confirmation: nothing is removed.
    session$setInputs(doublet_review_table_rows_selected = c(40L, 80L, 120L),
                      doublet_remove_confirm = FALSE, remove_doublets = 2L)
    stopifnot(ncol(rv$dataset$object) == 400L)
    # Selected and confirmed: the reviewed cells are removed and cells reclustered.
    session$setInputs(doublet_remove_confirm = TRUE, remove_doublets = 3L)
    stopifnot(ncol(rv$dataset$object) == 397L, is.null(rv$doublets),
      !any(c("fixture_40", "fixture_80", "fixture_120") %in% colnames(rv$dataset$object)),
      nrow(rv$doublet_removed) == 3L)
  })
  # Worker errors are reported with the original message only.
  p <- callr::r_bg(function() stop("Run the screen and explicitly select reviewed cells to remove."))
  p$wait()
  e <- tryCatch(p$get_result(), error = function(e) e)
  stopifnot(identical(xs_job_error_text(e), "Run the screen and explicitly select reviewed cells to remove."))
  message("PASS: mixed-cell removal requires selected and confirmed cells; worker errors are shown plainly")
})
