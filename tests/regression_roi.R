source("global.R")
server <- source("server.R",local=TRUE)$value
Sys.setenv(XS_DAVIS_VISITOR_FILE=tempfile("xs_roi_visitors_"))
shiny::testServer(server,{
  ds <- xs_load_condition_example()
  rv$dataset <- ds
  session$setInputs(tabs="roi",roi_sample="Mock",roi_group="sample",roi_gene="",
    roi_display_limit=1000,roi_show_image=TRUE,roi_label="Selected_region")
  session$flushReact()
  # Build/serialize the Plotly widget including registered microscopy.
  canvas <- output$roi_canvas
  stopifnot(is.character(canvas),grepl("data:image/png;base64",canvas,fixed=TRUE))
  widget <- jsonlite::fromJSON(canvas, simplifyVector = FALSE)
  stopifnot(identical(widget$x$config$toImageButtonOptions$format, "jpeg"))
  ids <- head(colnames(ds$object),3)
  event <- data.frame(curveNumber=0,pointNumber=0:2,key=ids)
  session$setInputs(`plotly_selected-xs_roi`=jsonlite::toJSON(event))
  session$flushReact()
  stopifnot(length(rv$roi_selection)==3)
  tab <- registry$tables$ROI_selected_cells$fun()
  stopifnot(nrow(tab)==3,identical(tab$cell,ids))
  session$setInputs(label_roi=1)
  session$flushReact()
  stopifnot(all(rv$dataset$object$xs_roi[match(ids,colnames(rv$dataset$object))]=="Selected_region"),
    all(rv$dataset$raw_object$xs_roi[match(ids,colnames(rv$dataset$raw_object))]=="Selected_region"))
  # Saving a label keeps the selection and adds the saved-region outputs,
  # which do not depend on the current selection (Bulk Downloads: Interactive_ROI).
  stopifnot(length(rv$roi_selection)==3)
  session$setInputs(roi_group="seurat_clusters", roi_comp_group="seurat_clusters")
  session$flushReact()
  stopifnot(length(rv$roi_selection)==3)
  saved <- registry$tables$ROI_saved_region_cells$fun()
  stopifnot(nrow(saved)==3, all(saved$region=="Selected_region"), identical(sort(saved$cell), sort(ids)))
  comp <- registry$tables$ROI_saved_region_composition$fun()
  stopifnot(sum(comp$cells)==3, all(comp$region=="Selected_region"), abs(sum(comp$percent_of_region)-100)<.1)
  stopifnot(inherits(registry$plots$ROI_saved_regions_map$fun(), "ggplot"),
    inherits(registry$plots$ROI_saved_region_composition$fun(), "ggplot"))
  rois <- Filter(function(x) identical(x$page, "Interactive_ROI"), c(registry$plots, registry$tables))
  stopifnot(all(c("ROI_saved_regions_map", "ROI_saved_region_composition", "ROI_saved_region_cells") %in% names(rois)))
  zip_file <- tempfile(fileext = ".zip")
  xs_build_bulk_zip(list(plots = Filter(function(x) identical(x$page, "Interactive_ROI"), registry$plots),
    tables = Filter(function(x) identical(x$page, "Interactive_ROI"), registry$tables)),
    "png", 6, 5, 72, zip_file)
  files <- zip::zip_list(zip_file)$filename
  stopifnot(all(c("Interactive_ROI/ROI_saved_regions_map.png", "Interactive_ROI/ROI_saved_region_composition.png",
    "Interactive_ROI/ROI_saved_region_composition.csv", "Interactive_ROI/ROI_saved_region_cells.csv",
    "Interactive_ROI/ROI_selected_cells.csv", "Interactive_ROI/ROI_spatial.png") %in% files))
  unlink(zip_file)
  # A second region, then removal of the first label.
  session$setInputs(`plotly_selected-xs_roi`=jsonlite::toJSON(data.frame(curveNumber=0,pointNumber=0:1,key=colnames(ds$object)[10:11])))
  session$setInputs(roi_label="Region_2", label_roi=2)
  session$flushReact()
  stopifnot(identical(xs_roi_saved_labels(rv$dataset$object), c("Region_2", "Selected_region")) ||
    identical(xs_roi_saved_labels(rv$dataset$object), c("Selected_region", "Region_2")))
  session$setInputs(roi_remove_label="Selected_region", remove_roi=1)
  session$flushReact()
  stopifnot(identical(xs_roi_saved_labels(rv$dataset$object), "Region_2"),
    nrow(registry$tables$ROI_saved_region_cells$fun())==2)
  session$setInputs(roi_sample="SspA_HDM")
  session$flushReact()
  stopifnot(length(rv$roi_selection)==0)
})
Sys.unsetenv("XS_DAVIS_VISITOR_FILE")
message("ROI widget serialization, registered image, selection, label persistence, saved-region outputs, bulk ZIP folder and sample reset passed.")
