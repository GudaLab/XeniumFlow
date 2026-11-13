#!/usr/bin/env Rscript
dir.create("tests/artifacts", recursive=TRUE, showWarnings=FALSE)
tests <- commandArgs(trailingOnly=TRUE)
if(!length(tests)) tests <- c("regression_revision.R","regression_jobs.R","regression_server_async.R",
  "regression_doublet_review.R", "regression_example_archive.R",
  "regression_home_manual.R","regression_xenium.R","regression_full_example.R","smoke_analysis.R","smoke_shiny.R",
  "regression_preprocess_import.R","regression_advanced.R","regression_enrichment.R",
  "regression_trajectory_monocle.R","regression_trajectory_ui.R","regression_cellchat.R",
  "regression_export_safety.R","regression_roi.R","smoke_local_http.R")
results <- list()
for (test in tests) {
  message("RUN ",test)
  log <- file.path("tests/artifacts",paste0(test,".log"))
  start <- Sys.time()
  status <- system2(file.path(R.home("bin"),"Rscript"),shQuote(file.path("tests",test)),stdout=log,stderr=log)
  results[[length(results)+1L]] <- data.frame(test=test,status=status,
    seconds=as.numeric(difftime(Sys.time(),start,units="secs")),finished=as.character(Sys.time()))
  write.csv(do.call(rbind,results),"tests/artifacts/test_results.csv",row.names=FALSE)
  message(if(status==0) "PASS " else "FAIL ",test)
}
quit(status=if(any(vapply(results,function(x)x$status!=0,logical(1)))) 1L else 0L)
