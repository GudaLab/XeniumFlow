#!/usr/bin/env Rscript
# Local HTTP/resource check only: this does not replace a browser/WebSocket test.
local({
for (pkg in c("callr", "curl", "xml2", "httpuv"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Test requires package: ", pkg)
root <- normalizePath(".")
tmp <- tempfile("xsdavis_http_test_")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
port <- httpuv::randomPort()
proc <- callr::r_bg(function(root, port, visitor) {
  setwd(root)
  Sys.setenv(XS_DAVIS_VISITOR_FILE = visitor)
  shiny::runApp(".", host = "127.0.0.1", port = port, launch.browser = FALSE)
}, args = list(root, port, file.path(tmp, "visits.txt")), supervise = TRUE)
on.exit({
  if (proc$is_alive()) {
    proc$interrupt()
    proc$wait(timeout = 4000)
  }
  if (proc$is_alive()) proc$kill()
  proc$wait(timeout = 5000)
}, add = TRUE, after = FALSE)
base <- paste0("http://127.0.0.1:", port, "/")
response <- NULL
for (i in seq_len(360L)) {
  if (!proc$is_alive()) stop(paste(proc$read_all_error(), collapse = "\n"))
  response <- tryCatch(curl::curl_fetch_memory(base), error = function(e) NULL)
  if (!is.null(response)) break
  Sys.sleep(0.25)
}
if (is.null(response) || response$status_code != 200L)
  stop("Application HTTP startup failed: ", paste(proc$read_error(), collapse = "\n"))
html <- rawToChar(response$content)
stopifnot(grepl("XeniumFlow", html), grepl("condition_method", html),
          grepl("run_neighborhood", html), grepl("shiny-tab-manual", html),
          grepl("home_module_data", html), grepl("home_install_tabs", html))
doc <- xml2::read_html(html)
urls <- c(xml2::xml_attr(xml2::xml_find_all(doc, "//script[@src]"), "src"),
          xml2::xml_attr(xml2::xml_find_all(doc, "//link[@rel='stylesheet']"), "href"))
urls <- unique(urls[!is.na(urls)])
stopifnot(length(urls) > 0L)
if (any(grepl("^(https?:)?//", urls)))
  stop("External JavaScript/CSS resource found: ", paste(urls[grepl("^(https?:)?//", urls)], collapse = ", "))
for (path in urls) {
  url <- paste0(base, sub("^/", "", path))
  resource <- curl::curl_fetch_memory(url)
  if (resource$status_code != 200L) stop("Missing local asset: ", path)
  if (grepl("[.]css($|[?])", path)) {
    css <- rawToChar(resource$content)
    # Ignore URLs in copyright comments, but detect runtime font/import URLs.
    if (grepl("url\\(\\s*[\"']?(https?:)?//|@import\\s+[\"'](https?:)?//", css, perl = TRUE))
      stop("External CSS asset reference found in: ", path)
  }
}
message("XeniumFlow local HTTP smoke test passed: ", length(urls),
        " local JavaScript/CSS assets served without external asset URLs")
})
