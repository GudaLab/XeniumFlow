# Rebuild full-section morphology previews without rescanning transcript files.
source("global.R")
ds <- xs_load_condition_example()
for (i in seq_len(nrow(ds$sample_manifest))) {
  s <- ds$sample_manifest$sample[i]
  directory <- file.path(XS_EXAMPLE_DIR, s)
  info_path <- file.path(directory,"image_metadata.json")
  previous <- jsonlite::fromJSON(info_path)
  scale <- previous$pixel_size_um
  if (is.null(scale) || !is.finite(scale)) stop("Missing verified OME calibration")
  source <- file.path("data/public_source",c("GSM9305563_Mock_morphology_focus.ome.tif",
                                           "GSM9305564_SH_morphology_focus.ome.tif")[i])
  jpg <- file.path(directory,"morphology_preview.jpg")
  status <- system2(Sys.getenv("XS_DAVIS_PYTHON",Sys.which("python3")),
    shQuote(c("scripts/xenium_image_preview.py",source,jpg,info_path,"--max-dim","2000")))
  if(status!=0L) stop("Full-section morphology conversion failed")
  info <- jsonlite::fromJSON(info_path)
  sx <- info$width/(info$original_width*scale); sy <- info$height/(info$original_height*scale)
  tr <- matrix(c(sx,0,-info$crop_x*scale*sx,0,sy,-info$crop_y*scale*sy,0,0,1),3,byrow=TRUE)
  write.table(tr,file.path(directory,"micron_to_pixel.csv"),sep=",",row.names=FALSE,col.names=FALSE)
  idx <- which(vapply(ds$images,function(im)identical(im$sample,s),logical(1)))
  im <- xs_read_image_preview(jpg); im$sample <- s
  ds$images[[idx]] <- im; ds$extents[[idx]] <- xs_image_extent(im,tr)
}
saveRDS(ds,file.path(XS_EXAMPLE_DIR,"xenium_skin_example.rds"),compress="gzip")
message("Registered full-section morphology images saved; all example cells retained.")
