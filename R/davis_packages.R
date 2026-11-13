# =============================================================================
# davis_packages.R  (shared by VisiumFlow, GeomxFlow, MerscopeFlow, XeniumFlow and
# CosmxFlow; TetonFlow has the same check in its own global.R)
#
# Checks, before the app attaches any package, that every R package the app
# needs is installed, and installs the missing ones automatically:
#   CRAN packages          utils::install.packages()  (cloud.r-project.org)
#   Bioconductor packages  BiocManager::install(ask = FALSE, update = FALSE)
#   GitHub packages        remotes::install_github(upgrade = "never")
# Only missing packages are installed, so an up-to-date computer pays a fraction
# of a second. Works the same when the app is started from RStudio (Run App) or
# with Rscript -e "shiny::runApp('<app folder>')" on Linux or Windows.
#
#   core      packages the app cannot start without: the app stops with a clear
#             message when one of them is still missing after installation
#   optional  packages that power individual pages (Trajectory, Cell-Cell
#             Communication, ...): a failed install only disables that page
#
# Environment variables
#   DAVIS_SKIP_DEPCHECK=1            skip the check (all apps), e.g. on a server
#   <APP>_SKIP_DEPCHECK=1            skip the check for one app
#   DAVIS_SKIP_OPTIONAL_INSTALL=1    check core packages only
#   DAVIS_WORKER=1                   set inside background R workers, which
#                                    must never install packages
# =============================================================================

davis_pkg_installed <- function(pkgs) {
  pkgs <- as.character(pkgs)
  vapply(pkgs, function(p) length(find.package(p, quiet = TRUE)) > 0L, logical(1))
}

# First writable library; creates the R user library when no library is
# writable (a standard user account on Windows, a shared Linux server).
davis_pkg_library <- function() {
  libs <- .libPaths()
  ok <- libs[vapply(libs, function(p) file.access(p, 2L) == 0L, logical(1))]
  if (length(ok)) return(ok[[1L]])
  user <- Sys.getenv("R_LIBS_USER")
  user <- strsplit(user, .Platform$path.sep, fixed = TRUE)[[1L]]
  user <- path.expand(user[nzchar(user)][1L])
  if (is.na(user) || !nzchar(user)) user <- file.path(tools::R_user_dir("R", "data"), "library")
  dir.create(user, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user, .libPaths()))
  user
}

# Optional packages that could not be installed are remembered for a week
# (a small file in the R user cache), so a package that does not build on this
# computer -- a GitHub package without compilers, say -- does not slow down
# every start. DAVIS_RETRY_OPTIONAL=1 tries them again at once.
davis_pkg_failed_file <- function(app) {
  dir <- tryCatch(tools::R_user_dir("DAVis", which = "cache"), error = function(e) tempdir())
  file.path(dir, paste0("optional-install-failed_", gsub("[^A-Za-z0-9]+", "-", app), ".csv"))
}
davis_pkg_failed_recent <- function(app, days = 7) {
  f <- davis_pkg_failed_file(app)
  if (!file.exists(f)) return(character())
  d <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!is.data.frame(d) || !all(c("package", "time") %in% names(d))) return(character())
  when <- suppressWarnings(as.POSIXct(d$time, tz = "UTC"))
  d$package[!is.na(when) & difftime(Sys.time(), when, units = "days") < days]
}
davis_pkg_failed_save <- function(app, failed) {
  f <- davis_pkg_failed_file(app)
  keep <- setdiff(davis_pkg_failed_recent(app), failed)
  old <- if (file.exists(f)) tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  old <- if (is.data.frame(old)) old[old$package %in% keep, c("package", "time"), drop = FALSE] else NULL
  new <- if (length(failed)) data.frame(package = failed, time = format(Sys.time(), tz = "UTC", usetz = FALSE)) else NULL
  d <- rbind(old, new)
  try({
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    if (is.null(d) || !nrow(d)) unlink(f) else utils::write.csv(d, f, row.names = FALSE)
  }, silent = TRUE)
}

# spec: named character vector, name = package, value = "CRAN", "Bioc" or
# "github:owner/repo".
davis_check_packages <- function(app, core, optional = character(),
                                 skip_var = paste0(gsub("[^A-Z0-9]", "", toupper(app)), "_SKIP_DEPCHECK")) {
  flag <- function(name) tolower(Sys.getenv(name, "")) %in% c("1", "true", "yes")
  if (flag("DAVIS_WORKER") || flag("DAVIS_SKIP_DEPCHECK") || flag(skip_var))
    return(invisible(list(skipped = TRUE, missing_optional = character())))
  say <- function(...) message(sprintf("[%s] %s", app, paste0(...)))
  if (flag("DAVIS_SKIP_OPTIONAL_INSTALL")) optional <- character()
  miss_core <- names(core)[!davis_pkg_installed(names(core))]
  miss_opt <- names(optional)[!davis_pkg_installed(names(optional))]
  if (length(miss_opt) && !flag("DAVIS_RETRY_OPTIONAL")) {
    recent <- intersect(miss_opt, davis_pkg_failed_recent(app))
    if (length(recent))
      say("Not retried this week (their install failed): ", paste(recent, collapse = ", "),
          ". Set DAVIS_RETRY_OPTIONAL=1 to try again.")
    miss_opt <- setdiff(miss_opt, recent)
  }
  if (!length(miss_core) && !length(miss_opt))
    return(invisible(list(skipped = FALSE, missing_optional = names(optional)[!davis_pkg_installed(names(optional))])))

  say(length(miss_core), " required and ", length(miss_opt),
      " optional package(s) are missing and will be installed now. This runs once; ",
      "set DAVIS_SKIP_DEPCHECK=1 to skip.")
  repos <- getOption("repos")
  if (is.null(repos) || is.na(repos["CRAN"]) || identical(unname(repos["CRAN"]), "@CRAN@")) {
    repos["CRAN"] <- "https://cloud.r-project.org"
    options(repos = repos)
  }
  options(timeout = max(1800, getOption("timeout", 60)))
  lib <- davis_pkg_library()
  type <- if (.Platform$OS.type == "windows") "binary" else getOption("pkgType")

  need_helper <- function(helper) {
    if (!davis_pkg_installed(helper))
      try(utils::install.packages(helper, lib = lib, repos = repos, type = type, quiet = TRUE),
          silent = TRUE)
    davis_pkg_installed(helper)
  }
  install_set <- function(pkgs, spec, required) {
    if (!length(pkgs)) return(invisible())
    src <- spec[pkgs]
    cran <- pkgs[src == "CRAN"]
    bioc <- pkgs[src == "Bioc"]
    gh <- pkgs[startsWith(src, "github:")]
    run <- function(label, expr) {
      ok <- tryCatch({ expr; TRUE }, error = function(e) {
        say(label, " failed: ", conditionMessage(e)); FALSE })
      invisible(ok)
    }
    if (length(cran)) {
      say("Installing from CRAN: ", paste(cran, collapse = ", "))
      run("CRAN install", utils::install.packages(cran, lib = lib, repos = repos, type = type))
      # A binary may be missing for a just-released package: retry from source.
      left <- cran[!davis_pkg_installed(cran)]
      if (length(left) && !identical(type, "source"))
        run("CRAN source install", utils::install.packages(left, lib = lib, repos = repos, type = "source"))
    }
    if (length(bioc)) {
      if (need_helper("BiocManager")) {
        say("Installing from Bioconductor: ", paste(bioc, collapse = ", "))
        run("Bioconductor install", BiocManager::install(bioc, lib = lib, ask = FALSE, update = FALSE))
      } else say("BiocManager could not be installed; skipped ", paste(bioc, collapse = ", "))
    }
    if (length(gh)) {
      if (need_helper("remotes")) {
        for (p in gh) {
          repo <- sub("^github:", "", src[[p]])
          say("Installing from GitHub: ", repo)
          run(paste("GitHub install of", repo),
              remotes::install_github(repo, lib = lib, upgrade = "never", dependencies = NA,
                                      build_vignettes = FALSE))
        }
      } else say("remotes could not be installed; skipped ", paste(gh, collapse = ", "))
    }
    still <- pkgs[!davis_pkg_installed(pkgs)]
    if (length(still))
      say(if (required) "Still missing (required): " else "Not installed (optional, the matching page is disabled): ",
          paste(still, collapse = ", "))
    invisible(still)
  }
  install_set(miss_core, core, TRUE)
  failed_opt <- install_set(miss_opt, optional, FALSE)
  davis_pkg_failed_save(app, failed_opt)
  still_core <- names(core)[!davis_pkg_installed(names(core))]
  if (length(still_core))
    stop(sprintf(paste0("[%s] cannot start: required package(s) could not be installed: %s.\n",
                        "Install them manually (see setup/ in the app folder) or check the internet connection, ",
                        "then start the app again."), app, paste(still_core, collapse = ", ")), call. = FALSE)
  invisible(list(skipped = FALSE,
                 missing_optional = names(optional)[!davis_pkg_installed(names(optional))]))
}
