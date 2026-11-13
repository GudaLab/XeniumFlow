# Reusable plot/table panels and export registry --------------------------------

xs_new_registry <- function() {
  e <- new.env(parent = emptyenv())
  e$plots <- list(); e$tables <- list()
  e
}

# Figure box (orange) with a show / hide button and "Download plot", which opens
# a dialog for height, width, resolution and format (VisiumFlow / GeomxFlow).
#   controls  optional inputs shown in the box toolbar (e.g. a plot style)
xs_plot_box_ui <- function(id, title, height = 430L, controls = NULL) {
  ns <- NS(id)
  b <- box(
    title = title, width = 12, status = "warning", solidHeader = TRUE, collapsible = TRUE,
    div(class = "xs-result-toolbar",
        if (!is.null(controls)) div(class = "xs-result-select", controls),
        div(class = "xs-result-actions",
            shinyWidgets::actionBttn(ns("download_plot"), "Download plot", style = "unite",
              color = "primary", icon = icon("download"), size = "sm"))),
    div(class = "xs-plot-wrap",
        # height = "auto": the server sets the height (e.g. from the number of genes)
        shinycssloaders::withSpinner(plotOutput(ns("plot"), height = height),
                                     color = "#FFA500",
                                     proxy.height = if (identical(height, "auto")) "430px" else NULL))
  )
  xs_box_kind(b, "figure")
}

xs_validate_plot_export <- function(formats, width, height, dpi,
                                    multiple_formats = FALSE) {
  if (!is.character(formats) || !is.null(dim(formats)) ||
      !length(formats) || anyNA(formats) ||
      (!multiple_formats && length(formats) != 1L)) {
    stop(if (multiple_formats) "Select at least one valid image format." else
      "Image format must be a single supported format.")
  }
  formats <- tolower(formats)
  formats[formats == "jpeg"] <- "jpg"
  supported <- c("jpg", "png", "pdf", "svg", "tiff", "bmp", "eps", "ps")
  if (any(!formats %in% supported))
    stop("Unsupported image format. Choose JPG, PNG, PDF, SVG, TIFF, BMP, EPS or PS.")
  formats <- unique(formats)

  numeric_scalar <- function(value) is.numeric(value) && !is.complex(value) &&
    !inherits(value, "integer64") && is.null(dim(value)) &&
    length(value) == 1L && is.finite(value)
  # Programmatic exports may be smaller than the UI's 3-inch minimum; the
  # shared maximum retains the bulk export controls' 40-inch canvas size.
  for (name in c("width", "height")) {
    value <- if (name == "width") width else height
    if (!numeric_scalar(value) || value <= 0 || value > 40)
      stop("Export ", name, " must be a single finite number greater than 0 and at most 40 inches.")
  }
  if (!numeric_scalar(dpi) || dpi < 72 || dpi > 1200)
    stop("Export DPI must be a single finite number from 72 to 1200.")

  if (any(formats %in% c("jpg", "png", "tiff", "bmp"))) {
    if (width * dpi < 1 || height * dpi < 1)
      stop("Raster export width and height must each produce at least one pixel. Increase the dimensions or DPI.")
    # A 50MP canvas uses about 200MB for an RGBA pixel buffer alone, before
    # rendering/device overhead. Check rounded-up dimensions conservatively.
    pixels <- ceiling(width * dpi) * ceiling(height * dpi)
    if (pixels > 50e6)
      stop("Raster export exceeds the 50 million pixel limit (",
        format(round(pixels / 1e6, 2), trim = TRUE),
        " million pixels). Reduce width, height or DPI, or use PDF/SVG/EPS/PS.")
  }
  list(formats = formats, width = width, height = height, dpi = dpi)
}

# Keep platform-specific graphics decisions in one place so individual and bulk
# downloads use the same devices. Cairo is reliable in headless Linux sessions;
# Windows can fall back to its native bitmap implementation when Cairo is absent.
xs_bmp_device <- function(filename, width, height, units = "in", res = 300,
                          bg = "white", ...) {
  if (isTRUE(base::capabilities("cairo"))) {
    return(grDevices::bmp(filename = filename, width = width, height = height,
      units = units, res = res, bg = bg, type = "cairo", ...))
  }
  if (identical(.Platform$OS.type, "windows")) {
    return(grDevices::bmp(filename = filename, width = width, height = height,
      units = units, res = res, bg = bg, ...))
  }
  has_x11 <- isTRUE(base::capabilities("X11")) && nzchar(Sys.getenv("DISPLAY"))
  if (has_x11) {
    return(grDevices::bmp(filename = filename, width = width, height = height,
      units = units, res = res, bg = bg, type = "Xlib", ...))
  }
  stop("BMP export requires Cairo graphics support (or an active X11 display on Unix). ",
       "Use PNG/TIFF or install R with Cairo support.")
}

xs_postscript_device <- function(encapsulated = FALSE) {
  force(encapsulated)
  function(filename, width, height, bg = "white", ...) {
    onefile <- !encapsulated
    if (isTRUE(base::capabilities("cairo"))) {
      grDevices::cairo_ps(filename = filename, width = width, height = height,
        onefile = onefile, bg = bg, ...)
    } else {
      grDevices::postscript(file = filename, width = width, height = height,
        onefile = onefile, horizontal = FALSE, paper = "special", bg = bg, ...)
    }
  }
}

# Figures drawn with base or grid graphics (CellChat circle, chord and
# hierarchy plots, ComplexHeatmap heatmaps) are kept as drawing functions. The
# same function draws into the figure box, the download dialog and the bulk ZIP.
xs_draw_plot <- function(fun, width = 9, height = 8) {
  force(fun)
  structure(function() {
    tryCatch(fun(), error = function(e) {
      if (isTRUE(getOption("xs.draw.strict", FALSE))) stop(e)
      grid::grid.newpage()
      grid::grid.text(paste0("This figure could not be drawn:\n", conditionMessage(e)),
                      gp = grid::gpar(fontsize = 12, col = "#444444"))
    })
    invisible(NULL)
  }, class = c("xs_draw", "function"), xs_export_dims = c(width, height))
}

xs_open_device <- function(file, format, width, height, dpi) {
  switch(format,
    jpg = grDevices::jpeg(file, width = width, height = height, units = "in", res = dpi,
                          quality = 95, bg = "white"),
    png = grDevices::png(file, width = width, height = height, units = "in", res = dpi, bg = "white"),
    tiff = grDevices::tiff(file, width = width, height = height, units = "in", res = dpi,
                           compression = "lzw", bg = "white"),
    bmp = xs_bmp_device(file, width = width, height = height, units = "in", res = dpi),
    pdf = grDevices::cairo_pdf(file, width = width, height = height, bg = "white"),
    svg = if (requireNamespace("svglite", quietly = TRUE))
      svglite::svglite(file, width = width, height = height, bg = "white") else
      grDevices::svg(file, width = width, height = height, bg = "white"),
    eps = xs_postscript_device(encapsulated = TRUE)(file, width = width, height = height),
    ps = xs_postscript_device(encapsulated = FALSE)(file, width = width, height = height),
    stop("Unsupported image format."))
  grDevices::dev.cur()
}

xs_save_plot <- function(plot, file, format = "jpg", width = 9, height = 7,
                         dpi = 300) {
  if (is.null(plot)) stop("This plot has not been generated yet.")
  parameters <- xs_validate_plot_export(format, width, height, dpi)
  format <- parameters$formats
  if (inherits(plot, "xs_draw")) {
    dev <- xs_open_device(file, format, width, height, dpi)
    on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
    plot()
    return(invisible(file))
  }
  device <- switch(format,
    jpg = "jpeg", png = "png", tiff = "tiff", bmp = xs_bmp_device,
    pdf = grDevices::cairo_pdf, svg = if (requireNamespace("svglite", quietly = TRUE))
      svglite::svglite else "svg",
    eps = xs_postscript_device(encapsulated = TRUE),
    ps = xs_postscript_device(encapsulated = FALSE))
  ggplot2::ggsave(file, plot = plot, device = device, width = width,
                  height = height, dpi = dpi, units = "in", limitsize = FALSE,
                  bg = "white")
  invisible(file)
}

# Download handler that also records the download in the Run Log.
xs_download_handler <- function(filename, content, ...) {
  shiny::downloadHandler(
    filename = filename,
    content = function(file) {
      name <- tryCatch(shiny::isolate(if (is.function(filename)) filename() else filename),
                       error = function(e) "file")
      session <- shiny::getDefaultReactiveDomain()
      xs_console_event(session, paste0("[Download] ", name), "click")
      tryCatch(content(file), error = function(e) {
        xs_console_event(session, paste0("[Download] ", name, " failed: ", conditionMessage(e)), "error")
        stop(e)
      })
    },
    ...
  )
}

# height: display height for renderPlot ("auto", pixels, or a function
# returning pixels; use with xs_plot_box_ui(height = "auto")).
xs_plot_box_server <- function(id, plot_fun, registry, key, page,
                               default_width = 9, default_height = 7, height = "auto") {
  moduleServer(id, function(input, output, session) {
    output$plot <- renderPlot({
      p <- plot_fun()
      validate(need(!is.null(p), "Run this analysis to generate the plot."))
      if (inherits(p, "xs_draw")) { p(); return(invisible(NULL)) }
      p
    }, res = 110, height = height)
    outputOptions(output, "plot", suspendWhenHidden = TRUE)
    observeEvent(input$download_plot, {
      p <- tryCatch(plot_fun(), error = function(e) NULL)
      if (is.null(p)) {
        showNotification("No figure is available for download yet. Run this step first.", type = "warning")
        return(invisible(NULL))
      }
      dims <- tryCatch(round(xs_auto_plot_size(p, default_width, default_height, 300), 1),
                       error = function(e) c(default_width, default_height))
      ns <- session$ns
      showModal(modalDialog(
        title = tags$strong(paste("Download", gsub("_", " ", key))),
        numericInput(ns("height"), tags$h5("Figure height (up to 40 inches)"), dims[2], 1, 40, 0.5, width = "300px"),
        numericInput(ns("width"), tags$h5("Figure width (up to 40 inches)"), dims[1], 1, 40, 0.5, width = "300px"),
        numericInput(ns("dpi"), tags$h5("Figure resolution (dpi: 72 to 600)"), 300, 72, 600, 25, width = "300px"),
        selectInput(ns("format"), "Image format", choices = XS_IMAGE_FORMAT_CHOICES, selected = "jpg", width = "300px"),
        shinyWidgets::downloadBttn(ns("download"), "Download", style = "unite", color = "primary"),
        size = "s", easyClose = TRUE, footer = modalButton("Close")
      ))
    }, ignoreInit = TRUE)
    clamp <- function(x, lo, hi, default) {
      x <- suppressWarnings(as.numeric(x %||% default))
      if (!length(x) || !is.finite(x[1])) x <- default
      max(lo, min(hi, x[1]))
    }
    output$download <- xs_download_handler(
      filename = function() paste0(xs_safe_name(key), ".", input$format %||% "jpg"),
      content = function(file) xs_save_plot(
        plot_fun(), file, input$format %||% "jpg",
        clamp(input$width, 1, 40, default_width), clamp(input$height, 1, 40, default_height),
        clamp(input$dpi, 72, 600, 300)
      )
    )
    registry$plots[[key]] <- list(key = key, page = page, fun = plot_fun,
                                  width = default_width, height = default_height)
  })
}

# Table box (green) with a show / hide button and "Download as csv".
xs_table_box_ui <- function(id, title) {
  ns <- NS(id)
  b <- box(
    title = title, width = 12, status = "success", solidHeader = TRUE, collapsible = TRUE,
    div(class = "xs-result-toolbar",
        div(class = "xs-result-actions",
            shinyWidgets::downloadBttn(ns("download"), "Download as csv", style = "unite",
                                       color = "primary", size = "sm"))),
    shinycssloaders::withSpinner(DTOutput(ns("table")), color = "#008000")
  )
  xs_box_kind(b, "table")
}

xs_table_box_server <- function(id, table_fun, registry, key, page) {
  moduleServer(id, function(input, output, session) {
    output$table <- renderDT({
      x <- table_fun()
      validate(need(!is.null(x), "Run this analysis to generate the table."))
      # VisiumFlow / GeomxFlow table look: one search box, no per-column filters
      datatable(x, rownames = FALSE, filter = "none", selection = "none",
                options = list(pageLength = 10, scrollX = TRUE, deferRender = TRUE,
                               lengthMenu = c(10, 25, 50, 100)))
    })
    outputOptions(output, "table", suspendWhenHidden = TRUE)
    output$download <- xs_download_handler(
      filename = function() paste0(xs_safe_name(key), ".csv"),
      content = function(file) {
        x <- table_fun()
        if (is.null(x)) stop("This table has not been generated yet.")
        utils::write.csv(x, file, row.names = FALSE, na = "")
      }
    )
    registry$tables[[key]] <- list(key = key, page = page, fun = table_fun)
  })
}

xs_bulk_zip_name <- function() paste0(
  "XeniumFlow_all_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")

xs_build_bulk_zip <- function(registry, formats, width, height, dpi, out_file,
                              log_lines = character(), progress = NULL, auto_size = FALSE,
                              run_log_lines = NULL, run_history = NULL) {
  parameters <- xs_validate_plot_export(formats, width, height, dpi,
                                        multiple_formats = TRUE)
  formats <- parameters$formats
  # zip changes its working directory to the export root; resolve destination first.
  out_file <- file.path(normalizePath(dirname(out_file), mustWork = TRUE), basename(out_file))
  root <- tempfile("xsdavis_export_")
  dir.create(root, recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE, force = TRUE), add = TRUE)
  items <- c(registry$plots, registry$tables)
  done <- 0L; total <- max(1L, length(registry$plots) * length(formats) +
                             length(registry$tables) + 2L)
  log <- c("XeniumFlow bulk export", paste("Generated:", Sys.time()), "")
  advance <- function(label) {
    done <<- done + 1L
    if (is.function(progress)) progress(done / total, label)
  }
  for (nm in names(registry$plots)) {
    it <- registry$plots[[nm]]
    p <- if ("plot" %in% names(it)) it$plot else tryCatch(it$fun(), error = function(e) e)
    dimensions <- if (isTRUE(auto_size) && !inherits(p, "error") && !is.null(p))
      xs_auto_plot_size(p, it$width %||% width, it$height %||% height, dpi) else c(width, height)
    folder <- file.path(root, xs_export_folder(it$page)); dir.create(folder, showWarnings = FALSE)
    for (fmt in formats) {
      target <- file.path(folder, paste0(xs_safe_name(nm), ".", fmt))
      ok <- tryCatch({
        if (inherits(p, "error")) stop(conditionMessage(p))
        if (is.null(p)) stop("not generated")
        xs_save_plot(p, target, fmt, dimensions[1], dimensions[2], dpi); TRUE
      }, error = function(e) {
        log <<- c(log, paste("SKIP plot", nm, "-", conditionMessage(e))); FALSE
      })
      if (ok) log <- c(log, paste("PLOT", file.path(xs_export_folder(it$page), basename(target)),
        sprintf("[%.2f x %.2f in; %s DPI]", dimensions[1], dimensions[2], dpi)))
      advance(paste("Figure:", nm, paste0("(", fmt, ")")))
    }
  }
  for (nm in names(registry$tables)) {
    it <- registry$tables[[nm]]
    folder <- file.path(root, xs_export_folder(it$page)); dir.create(folder, showWarnings = FALSE)
    target <- file.path(folder, paste0(xs_safe_name(nm), ".csv"))
    ok <- tryCatch({
      x <- if ("data" %in% names(it)) it$data else it$fun()
      if (inherits(x, "error")) stop(conditionMessage(x))
      if (is.null(x)) stop("not generated")
      utils::write.csv(x, target, row.names = FALSE, na = ""); TRUE
    }, error = function(e) {
      log <<- c(log, paste("SKIP table", nm, "-", conditionMessage(e))); FALSE
    })
    if (ok) log <- c(log, paste("TABLE", file.path(xs_export_folder(it$page), basename(target))))
    advance(paste("Table:", nm))
  }
  # Root: EXPORT_LOG.txt, RUN_REPORT.txt and CONSOLE_LOG.txt; "Run Log/run-log.csv"
  # and "Session Info/session-info.txt" (the shared layout, R/davis_common.R).
  extras <- davis_zip_extras(root, "XeniumFlow", if (exists("XS_VERSION")) XS_VERSION else "",
    console_lines = if (length(run_log_lines)) run_log_lines else log_lines, history = run_history,
    run_log_folder = xs_tab_label("console"), session_folder = xs_tab_label("session"))
  advance("Run report, run log and session information")
  writeLines(c(log, paste("FILE", extras), "", "== Analysis console ==", log_lines),
             file.path(root, "EXPORT_LOG.txt"))
  advance("Export log")
  files <- list.files(root, recursive = TRUE, full.names = FALSE, all.files = FALSE)
  if (file.exists(out_file)) unlink(out_file)
  zip::zipr(out_file, files = files, root = root, mode = "mirror")
  out_file
}
