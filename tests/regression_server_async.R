#!/usr/bin/env Rscript
source("global.R")
options(xs.jobs.synchronous = FALSE)
local({
  tmp <- tempfile("xs_async_server_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  set.seed(18)
  counts <- matrix(rpois(30*160, 4), nrow = 30,
    dimnames = list(paste0("G",1:30), paste0("fixture_",1:160)))
  md <- data.frame(sample = rep(c("S1","S2"),each=80),
    condition = rep(c("Control","Treatment"),each=80), center_x=1:160,
    center_y=rnorm(160), cell_area=100, row.names=colnames(counts))
  obj <- CreateSeuratObject(Matrix(counts,sparse=TRUE),assay="Xenium",meta.data=md)
  obj$seurat_clusters <- rep(c("0","1"),80)
  file <- file.path(tmp,"fixture.rds"); saveRDS(obj,file)
  Sys.setenv(XS_DAVIS_VISITOR_FILE=file.path(tmp,"visits.txt"))
  on.exit(Sys.unsetenv("XS_DAVIS_VISITOR_FILE"),add=TRUE)
  server <- source("server.R",local=TRUE)$value
  shiny::testServer(server, {
    wait_job <- function() {
      deadline <- Sys.time()+120
      while (!is.null(jobs$process) && Sys.time()<deadline) {
        later::run_now(.1); session$flushReact()
      }
      stopifnot(is.null(jobs$process))
      session$flushReact()
    }
    session$setInputs(data_source="rds",rds_upload=data.frame(name="fixture.rds",
      size=file.info(file)$size, type="application/octet-stream",datapath=file), load_data=1)
    wait_job()
    stopifnot(ncol(rv$dataset$object)==160L, shared$stages$load$state=="complete",
      !"seurat_clusters" %in% names(rv$dataset$raw_object[[]]))
    session$setInputs(loaded_map_editor_cell_edit = list(row = 2L, col = 1L, value = "Drug"))
    session$setInputs(apply_sample_groups = 1)
    stopifnot(all(rv$dataset$object$condition[rv$dataset$object$sample == "S2"] == "Drug"),
      identical(rv$dataset$object$condition, rv$dataset$raw_object$condition),
      ncol(rv$dataset$object) == 160L)
    session$setInputs(norm_method="LogNormalize", n_variable=20, n_pcs=5,
      scale_all=TRUE,run_preprocess=1)
    wait_job()
    stopifnot("pca" %in% names(rv$dataset$object@reductions),
      shared$stages$preprocess$state=="complete")
    session$setInputs(bulk_formats="jpg", bulk_width=5, bulk_height=4,
      bulk_dpi=72, bulk_auto_size=TRUE, bulk_all_variants=FALSE,prepare_bulk=1)
    wait_job()
    stopifnot(file.exists(rv$bulk_file), shared$stages$download$state=="complete")
    members <- unzip(rv$bulk_file,list=TRUE)$Name
    stopifnot(any(grepl("PCA_scatter.jpg",members)), "SESSION_INFO.txt" %in% members)
    message("PASS: actual asynchronous RDS import, preprocessing and bulk download server callbacks")
  })
})
