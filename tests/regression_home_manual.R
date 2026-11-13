#!/usr/bin/env Rscript
# Home/Manual rendering, content safety, navigation and persistent session counts.
source("global.R")

local({
  content <- xs_read_site_content()
  modules <- xs_module_catalog()
  stopifnot(nrow(modules) == 21L, !anyDuplicated(modules$id), all(c("data", "qc") %in% modules$id))
  page <- htmltools::renderTags(source("ui.R", local = TRUE)$value)$html
  doc <- xml2::read_html(page)
  ids <- xml2::xml_attr(xml2::xml_find_all(doc, "//*[@id]"), "id")
  new_ids <- ids[grepl("^(home_|manual_|xs-home-)", ids)]
  stopifnot(!anyDuplicated(new_ids),
    all(c("shiny-tab-home", "shiny-tab-manual", "manual_install_tabs",
      "home_visit_total", "home_example", "home_spatial",
      "shiny-tab-console", "shiny-tab-downloads", "shiny-tab-session", "xs-live-console",
      "download_log", "download_run_history", "prepare_bulk", "download_session") %in% ids),
    all(names(xs_home_navigation_targets(content)) %in% ids),
    all(paste0("shiny-tab-", modules$id) %in% ids))
  # All analysis sidebar modules are represented; none of these buttons run a job.
  sidebar <- xml2::xml_attr(xml2::xml_find_all(doc, "//ul[contains(@class,'sidebar-menu')]//a[@data-value]"), "data-value")
  stopifnot(setequal(setdiff(sidebar, c("home", "manual", "about")), modules$id))
  page_text <- function(tab) xml2::xml_text(xml2::xml_find_first(doc, sprintf("//*[@id='shiny-tab-%s']", tab)))
  home <- page_text("home")
  for (text in c("Workflow", "Core workflow", "Spatial Analysis", "Advanced analysis",
    "Quick start", "Run XeniumFlow locally", "Developers and contact", "62,074",
    "Try the example data", "Sankarasubramanian Jagadesan and Babu Guda", "Gudalab-Rtools"))
    stopifnot(grepl(text, home, fixed = TRUE))
  manual <- page_text("manual")
  for (text in c("Windows", "Linux", "GitHub", "example_data")) stopifnot(grepl(text, manual, fixed = TRUE))
  stopifnot(grepl("not unique people", page_text("about"), fixed = TRUE))
  # Figure boxes are orange, table boxes green; each has show/hide and a download button.
  figure_boxes <- xml2::xml_find_all(doc, "//div[contains(@class,'xs-box-figure')]")
  table_boxes <- xml2::xml_find_all(doc, "//div[contains(@class,'xs-box-table')]")
  stopifnot(length(figure_boxes) >= 30L, length(table_boxes) >= 30L)
  for (b in c(figure_boxes, table_boxes))
    stopifnot(length(xml2::xml_find_all(b, ".//button[@data-widget='collapse']")) == 1L)
  stopifnot(sum(vapply(table_boxes, function(b)
    length(xml2::xml_find_all(b, ".//a[contains(@class,'shiny-download-link')]")) >= 1L, logical(1))) >= 30L)
  stopifnot(grepl("HTTPS_REPOSITORY_URL", xs_install_commands()$github, fixed = TRUE))
  configured <- content
  configured$credits$github_url <- "https://github.com/example-org/example-xs"
  configured$credits$deployment_url <- "https://example.org/xs/"
  stopifnot(identical(xs_validate_site_content(configured), configured),
    grepl('git clone "https://github.com/example-org/example-xs"',
      xs_install_commands(configured$credits$github_url)$github, fixed = TRUE))

  expect_bad <- function(x) stopifnot(inherits(try(xs_validate_site_content(x), silent = TRUE), "try-error"))
  bad <- content; bad$credits$github_url <- "javascript:alert(1)"; expect_bad(bad)
  bad <- content; bad$credits$deployment_url <- "javascript:alert(1)"; expect_bad(bad)
  bad <- content; bad$manual$sections[[2]]$id <- bad$manual$sections[[1]]$id; expect_bad(bad)
  bad <- content; bad$manual$sections[[1]]$module <- "not-a-module"; expect_bad(bad)
  bad <- content
  bad$manual$sections[[1]]$images <- list(list(src = "manual/../../private.jpg", alt = "Example", caption = ""))
  expect_bad(bad)
  bad$manual$sections[[1]]$images[[1]]$src <- "https://example.org/tracker.png"; expect_bad(bad)
  bad$manual$sections[[1]]$images[[1]]$src <- "manual/demo.svg"; expect_bad(bad)
  # Plain text is HTML-escaped, never interpreted as raw markup.
  escaped <- content
  escaped$credits$developed_by <- "<script>alert(1)</script>"
  markup <- as.character(xs_credits_ui(escaped))
  stopifnot(grepl("&lt;script&gt;", markup, fixed = TRUE),
    !grepl("<script>", markup, fixed = TRUE))

  tmp <- tempfile("xs_home_manual_"); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dir.create(file.path(tmp, "manual"))
  im <- list(src = "manual/screenshot.png", alt = "Example QC screenshot", caption = "Figure 1")
  placeholder <- as.character(xs_manual_image_ui(im, tmp))
  stopifnot(grepl("Screenshot pending", placeholder), !grepl("<img", placeholder, fixed = TRUE))
  png::writePNG(matrix(0, 2, 2), file.path(tmp, im$src))
  rendered <- as.character(xs_manual_image_ui(im, tmp))
  stopifnot(grepl('alt="Example QC screenshot"', rendered, fixed = TRUE),
    grepl('src="manual/screenshot.png"', rendered, fixed = TRUE))
  # Reordering, replacing instructions and adding screenshots requires only JSON.
  revised <- content
  revised$manual$sections <- rev(revised$manual$sections)
  revised$manual$sections[[1]]$images <- list(im)
  json <- file.path(tmp, "site.json")
  jsonlite::write_json(revised, json, auto_unbox = TRUE, pretty = TRUE)
  reloaded <- xs_read_site_content(json)
  stopifnot(identical(reloaded$manual$sections[[1]]$id, revised$manual$sections[[1]]$id))
  # On platforms supporting symlinks, do not expose assets outside www/manual.
  outside <- file.path(tmp, "outside.png"); png::writePNG(matrix(1, 2, 2), outside)
  link <- file.path(tmp, "manual", "linked.png")
  if (suppressWarnings(file.symlink(outside, link))) {
    im$src <- "manual/linked.png"
    stopifnot(!grepl("<img", as.character(xs_manual_image_ui(im, tmp)), fixed = TRUE))
  }

  # Compile installation R commands without installing anything.
  invisible(parse(text = xs_install_commands()$windows))
  invisible(parse(text = xs_install_commands()$run_github))
  # Existing production counts are never used by this test.
  previous <- Sys.getenv("XS_DAVIS_VISITOR_FILE", unset = NA_character_)
  on.exit({
    if (is.na(previous)) Sys.unsetenv("XS_DAVIS_VISITOR_FILE")
    else Sys.setenv(XS_DAVIS_VISITOR_FILE = previous)
  }, add = TRUE)
  counter <- file.path(tmp, "visits.txt")
  Sys.setenv(XS_DAVIS_VISITOR_FILE = counter)
  server <- source("server.R", local = TRUE)$value
  shiny::testServer(server, {
    session$flushReact()
    stopifnot(visitor_count == 1, identical(output$home_visit_total, "1"))
    navigation_messages <- list()
    session$sendInputMessage <- function(inputId, message) {
      navigation_messages[[length(navigation_messages) + 1L]] <<- list(id = inputId, message = message)
    }
    targets <- xs_home_navigation_targets()
    for (id in names(targets)) {
      navigation_messages <- list()
      do.call(session$setInputs, setNames(list(1L), id))
      session$flushReact()
      hit <- Filter(function(x) identical(x$id, "tabs"), navigation_messages)
      stopifnot(length(hit) == 1L, identical(hit[[1]]$message$value, unname(targets[[id]])),
        is.null(rv$dataset), is.null(rv$markers), is.null(rv$trajectory_model))
    }
    stopifnot(identical(readLines(counter), "1"))
    session$setInputs(home_upload = 1L)
    session$flushReact()
    stopifnot(is.null(rv$dataset), identical(readLines(counter), "1"))
  })
  shiny::testServer(server, {
    session$flushReact()
    stopifnot(visitor_count == 2, identical(output$home_visit_total, "2"))
  })
  stopifnot(identical(readLines(counter), "2"))
  writeLines("invalid-counter", counter)
  shiny::testServer(server, {
    session$flushReact()
    stopifnot(is.na(visitor_count), identical(output$home_visit_total, "Unavailable"),
      identical(readLines(counter), "invalid-counter"))
  })
})
message("XeniumFlow Home and Manual regression passed")
