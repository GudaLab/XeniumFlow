# =============================================================================
# R/dashboard.R  (XeniumFlow)
#
# Sidebar dashboard layout in the style of VisiumFlow and GeomxFlow: a left
# sidebar menu grouped into Xenium / Spatial / Advanced Analysis, one page per
# analysis step (settings on the left, figures and tables on the right),
# solid-header boxes, a Home page, a Run Log page with the live progress bar
# and live console, a Bulk Downloads page and a Session Info page.
#
# XS_TAB_MAP is the single source of truth for the sidebar pages. ui.R builds
# the menu from it, the Home page and the module catalogue use it and the Run
# Log uses it to name the page a run belongs to. Columns:
#   tab          tabName of the page (tabItem)
#   label        text shown in the sidebar and in the page header
#   group        sidebar group the page sits under ("" = top level)
#   icon         Font Awesome icon name
#   description  one-line description (Home page, module catalogue)
#
# Box colours (CSS in www/xsdavis.css):
#   settings ("menu") and information boxes   blue    #3c8dbc
#   figure / image boxes                      orange  #FFA500
#   table boxes                               green   #008000
# Every figure, table and information box has a show / hide button.
# =============================================================================

XS_TAB_MAP <- data.frame(
  rbind(
    c("home",          "Home",                     "",                  "house",           "Overview, quick start and installation."),
    c("data",          "Data Upload",              "Xenium Analysis",   "upload",          "Load the built-in example, Xenium files (one ZIP per sample or separate files) or a saved XeniumFlow object, and map samples to conditions, batches and donors."),
    c("qc",            "Quality Control",          "Xenium Analysis",   "filter",          "Review QC distributions and the spatial QC map, set thresholds, filter cells and check the inclusion audit."),
    c("preprocess",    "Normalization and PCA",    "Xenium Analysis",   "sliders",         "LogNormalize or SCTransform, variable genes, scaling, principal component analysis and optional Harmony, CCA or RPCA integration of samples."),
    c("cluster",       "Clustering and UMAP",      "Xenium Analysis",   "braille",         "Neighbour graph, Seurat clusters (Louvain, refined Louvain, SLM or Leiden) and UMAP, split by sample or condition; sketch clustering for very large data."),
    c("doublets",      "Doublet Review",           "Xenium Analysis",   "clone",           "Optional, exploratory mixed-cell screen with scDblFinder: review the flagged cells, remove the ones you select and recluster."),
    c("annotation",    "Cell Annotation",          "Xenium Analysis",   "tags",            "SingleR, GPTCelltype (with consent), custom marker signatures or manual cluster labels."),
    c("markers",       "Markers and DE",           "Xenium Analysis",   "chart-line",      "Markers of Seurat clusters or annotated cell types (Wilcoxon, limma, bimod, ROC, t, LR or MAST), with volcano plots and marker heatmaps."),
    c("geneplots",     "Gene Plots",               "Xenium Analysis",   "chart-area",      "Cluster based plots: choose Seurat clusters or cell types, the top marker genes per cluster or your own gene list; dot, violin, ridge, feature, spatial and volcano plots."),
    c("condition",     "Condition Comparison",     "Xenium Analysis",   "scale-balanced",  "Control-versus-treatment comparison: exploratory cell-level tests or replicate-aware edgeR pseudobulk."),
    c("spatial",       "Spatial Images",           "Spatial Analysis",  "image",           "Cells, genes, segmentation polygons and transcripts on the registered morphology image."),
    c("roi",           "Interactive ROI",          "Spatial Analysis",  "draw-polygon",    "Lasso or box-select cells on a tissue section, inspect them and save region labels."),
    c("spstats",       "Spatial Statistics",       "Spatial Analysis",  "map",             "Spatially variable genes with Moran's I or Geary's C and permutation P values; Ripley's L clustering of cell groups."),
    c("niches",        "Neighborhoods and Niches", "Spatial Analysis",  "people-group",    "Neighbourhood-composition niches and permutation tests of spatial interactions."),
    c("domains",       "Spatial Domains",          "Spatial Analysis",  "layer-group",     "Tissue domains from expression and neighbourhood with BANKSY (or a built-in BANKSY-style method), with domain maps, composition and markers."),
    c("gradients",     "Spatial Gradients",        "Spatial Analysis",  "arrows-left-right-to-line", "Genes whose expression rises or falls with distance to a region (clusters, cell types, domains or ROI labels)."),
    c("subcluster",    "Subclustering",            "Advanced Analysis",   "sitemap",         "Re-cluster selected clusters or cell types on their own variable genes: subclusters, UMAP, tissue map and markers; cell types of the subclusters; labels can be saved to the object."),
    c("trajectory",    "Trajectory and Pseudotime Analysis", "Advanced Analysis", "route", "Monocle 3: learn the trajectory, order cells in pseudotime from a root cluster, find genes that change along the trajectory and plot them on UMAP and tissue."),
    c("communication", "Cell-Cell Communication",  "Advanced Analysis", "comments",        "CellChat with spatial distance constraints: interaction networks, signaling roles, communication patterns and individual signaling pathways; a fast spatial ligand-receptor screen."),
    c("network",       "Gene Network",             "Advanced Analysis", "diagram-project", "Gene co-expression networks from Spearman correlations of variable genes."),
    c("enrichment",    "GO Enrichment",            "Advanced Analysis", "flask",           "Gene Ontology over-representation against the measured Xenium panel."),
    c("gsea",          "GSEA",                     "Advanced Analysis", "ranking-star",    "Ranked gene-set enrichment with cached Hallmark, GO, KEGG, Reactome and WikiPathways collections."),
    c("pathway",       "Pathway Analysis",         "Advanced Analysis", "diagram-project", "Pathway over-representation with KEGG, Reactome, WikiPathways or Hallmark gene sets from the cached MSigDB collections."),
    c("activity",      "Pathway and TF Activity",  "Advanced Analysis", "bolt",            "Per-cell pathway (PROGENy) and transcription-factor (CollecTRI / DoRothEA) activity with decoupleR, or Hallmark and your own gene sets, on UMAP and tissue."),
    c("console",       "Run Log",                  "",                  "terminal",        "Live progress bar, live console of every step, run history and the downloadable run log."),
    c("downloads",     "Bulk Downloads",           "",                  "file-zipper",     "One ZIP with every completed figure and table, the run report, run log and session information; the processed Seurat object and per-cell data (AnnData, 10x, cell table)."),
    c("manual",        "Manual",                   "",                  "book-open",       "Step-by-step instructions for every page."),
    c("session",       "Session Info",             "",                  "circle-info",     "R and package versions, recorded analysis parameters and the session report."),
    c("about",         "About",                    "",                  "book",            "Purpose, data sources, developers and version.")
  ),
  stringsAsFactors = FALSE
)
colnames(XS_TAB_MAP) <- c("tab", "label", "group", "icon", "description")

# Step-by-step sidebar (davis_lock_menu() in davis_common.R): what each page
# needs before it unlocks - loaded: data loaded; qc: QC filtering applied (or
# a processed object loaded); pca: normalization and PCA done; clustered:
# Seurat clusters exist. Pages not listed are always open.
XS_TAB_NEEDS <- c(qc = "loaded", preprocess = "qc", cluster = "pca",
  doublets = "clustered", annotation = "clustered", markers = "clustered", geneplots = "clustered",
  condition = "clustered", spatial = "loaded", roi = "loaded", spstats = "clustered",
  niches = "clustered", domains = "clustered", gradients = "clustered", subcluster = "clustered",
  trajectory = "clustered", communication = "clustered", network = "clustered",
  enrichment = "clustered", gsea = "clustered", pathway = "clustered", activity = "clustered")

XS_GROUP_ICONS <- c(
  "Xenium Analysis" = "layer-group",
  "Spatial Analysis" = "map-location-dot",
  "Advanced Analysis" = "flask"
)

# "Group > Page" pieces for a tabName (Run Log, page headers)
xs_tab_path_parts <- function(tab) {
  tab <- as.character(tab %||% "")[1]
  i <- match(tab, XS_TAB_MAP$tab)
  if (is.na(i)) return(tab)
  parts <- c(XS_TAB_MAP$group[i], XS_TAB_MAP$label[i])
  parts[nzchar(parts)]
}
xs_tab_path <- function(tab) paste(xs_tab_path_parts(tab), collapse = " > ")
xs_tab_label <- function(tab) {
  i <- match(as.character(tab %||% "")[1], XS_TAB_MAP$tab)
  if (is.na(i)) as.character(tab %||% "") else XS_TAB_MAP$label[i]
}

# Page (tab) that a background job belongs to; used for Run Log sections.
XS_JOB_TABS <- c(load = "data", qc = "qc", preprocess = "preprocess", cluster = "cluster",
  doublets = "doublets", spatial = "spatial", markers = "markers", geneplot = "geneplots",
  condition = "condition", subcluster = "subcluster", annotation = "annotation",
  spstats = "spstats", geary = "spstats", ripley = "spstats", niches = "niches",
  neighborhood = "niches", domains = "domains", gradients = "gradients",
  trajectory = "trajectory", communication = "communication", lrscreen = "communication",
  network = "network", enrichment = "enrichment", gsea = "gsea", pathway = "pathway",
  activity = "activity", download = "downloads", object = "downloads", percell = "downloads")

# Export-registry page keys (xs_plot_box_server / xs_table_box_server "page")
# and the menu page each belongs to. The Bulk Downloads ZIP has one folder per
# menu page, named as in the menu (xs_export_folder), as in TetonFlow.
XS_PAGE_TABS <- c(Data_Upload = "data", Quality_Control = "qc", Preprocessing = "preprocess",
  Clustering = "cluster", Doublet_Review = "doublets", Spatial_Images = "spatial",
  Interactive_ROI = "roi", Markers_DE = "markers", Gene_Plots = "geneplots",
  Condition_Comparison = "condition", Subclustering = "subcluster", Cell_Annotation = "annotation",
  Spatial_Statistics = "spstats", Neighborhoods_Niches = "niches", Spatial_Domains = "domains",
  Spatial_Gradients = "gradients", Trajectory = "trajectory",
  Cell_Cell_Communication = "communication", Gene_Network = "network", GO_Enrichment = "enrichment",
  Enrichment_Diagnostics = "enrichment", GSEA = "gsea", KEGG_Pathways = "pathway",
  Pathway_Analysis = "pathway", Pathway_TF_Activity = "activity", Session_Info = "session",
  Run_Log = "console")
xs_export_folder <- function(page) {
  page <- as.character(page %||% "")[1]
  tab <- unname(XS_PAGE_TABS[page])
  davis_safe_dirname(if (length(tab) && !is.na(tab)) xs_tab_label(tab) else gsub("_", " ", page))
}
xs_job_tab <- function(id) {
  tab <- unname(XS_JOB_TABS[as.character(id %||% "")[1]])
  if (!length(tab) || is.na(tab)) "" else tab
}
xs_job_section <- function(id) {
  tab <- xs_job_tab(id)
  if (!nzchar(tab)) return("XeniumFlow")
  xs_tab_path(tab)
}

# ---------------------------------------------------------------------------
# Sidebar menu and page header
# ---------------------------------------------------------------------------
xs_sidebar_menu <- function(id = "tabs") {
  items <- list()
  done_groups <- character()
  for (i in seq_len(nrow(XS_TAB_MAP))) {
    row <- XS_TAB_MAP[i, ]
    if (!nzchar(row$group)) {
      items[[length(items) + 1L]] <- shinydashboard::menuItem(row$label, tabName = row$tab,
        icon = shiny::icon(row$icon))
      next
    }
    if (row$group %in% done_groups) next
    done_groups <- c(done_groups, row$group)
    members <- XS_TAB_MAP[XS_TAB_MAP$group == row$group, , drop = FALSE]
    subs <- lapply(seq_len(nrow(members)), function(j) {
      shinydashboard::menuSubItem(members$label[j], tabName = members$tab[j],
        icon = shiny::icon(members$icon[j]))
    })
    group_icon <- if (row$group %in% names(XS_GROUP_ICONS)) XS_GROUP_ICONS[[row$group]] else "folder"
    items[[length(items) + 1L]] <- do.call(shinydashboard::menuItem, c(
      list(row$group, icon = shiny::icon(group_icon),
           startExpanded = identical(row$group, "Xenium Analysis")),
      subs))
  }
  do.call(shinydashboard::sidebarMenu, c(list(id = id), items))
}

xs_page_header <- function(tab) {
  i <- match(tab, XS_TAB_MAP$tab)
  group <- if (is.na(i)) "" else XS_TAB_MAP$group[i]
  label <- if (is.na(i)) tab else XS_TAB_MAP$label[i]
  icon_name <- if (is.na(i)) "file" else XS_TAB_MAP$icon[i]
  shiny::tags$div(class = "xs-page-header",
    shiny::tags$h2(shiny::icon(icon_name), label),
    if (nzchar(group)) shiny::tags$span(class = "xs-page-group", group))
}

# ---------------------------------------------------------------------------
# Boxes and buttons
# ---------------------------------------------------------------------------
# Adds xs-box-figure / xs-box-table / xs-box-info / xs-box-settings to the
# inner .box element of a shinydashboard::box() so the CSS can colour it.
xs_box_kind <- function(box_tag, kind = c("figure", "table", "info", "settings")) {
  kind <- match.arg(kind)
  inner <- box_tag$children[[1]]
  inner$attribs$class <- paste(inner$attribs$class, paste0("xs-box-", kind))
  box_tag$children[[1]] <- inner
  box_tag
}

# Blue parameter ("menu") box. The main settings box of a page is not
# collapsible; extra settings boxes can be.
xs_settings_box <- function(title, ..., width = 12, collapsible = FALSE, collapsed = FALSE, id = NULL) {
  b <- shinydashboard::box(title = title, width = width, status = "primary", solidHeader = TRUE,
    collapsible = collapsible || collapsed, collapsed = collapsed, id = id,
    shiny::div(class = "xs-settings", ...))
  xs_box_kind(b, "settings")
}

# Blue information / method / status box with a show / hide button.
xs_info_box <- function(title, ..., width = 12, collapsed = FALSE) {
  b <- shinydashboard::box(title = title, width = width, status = "primary", solidHeader = TRUE,
    collapsible = TRUE, collapsed = collapsed, ...)
  xs_box_kind(b, "info")
}

# Main run button of a page (VisiumFlow / GeomxFlow "unite" button).
xs_run_button <- function(id, label, icon_name = "play") {
  shinyWidgets::actionBttn(id, label, style = "unite", color = "primary",
    icon = shiny::icon(icon_name), size = "md", block = TRUE)
}

# Secondary action (reset, clear, apply ...).
xs_secondary_button <- function(id, label, icon_name = NULL) {
  shinyWidgets::actionBttn(id, label, style = "bordered", color = "primary",
    icon = if (!is.null(icon_name)) shiny::icon(icon_name), size = "sm", block = TRUE)
}

# ---------------------------------------------------------------------------
# Analysis pages: settings box(es) on the left, figures and tables on the right
# ---------------------------------------------------------------------------
xs_analysis_page <- function(tab, settings, results, stages = tab, settings_width = 3L) {
  shinydashboard::tabItem(tabName = tab,
    xs_page_header(tab),
    shiny::div(class = "xs-stage-group", lapply(stages, xs_stage_ui)),
    shiny::fluidRow(
      shiny::column(width = settings_width, settings),
      shiny::column(width = 12L - settings_width, results)))
}

# ---------------------------------------------------------------------------
# Home page
# ---------------------------------------------------------------------------
xs_home_ui <- function(content = XS_SITE_CONTENT) {
  n_steps <- sum(nzchar(XS_TAB_MAP$group))
  n_formats <- length(XS_IMAGE_FORMATS)
  cr <- content$credits
  github <- if (nzchar(cr$github_url)) cr$github_url else "https://github.com/GudaLab/XeniumFlow"
  parts <- strsplit(sub("^https://github[.]com/", "", sub("[.]git$|/+$", "", github)), "/", fixed = TRUE)[[1]]
  shinydashboard::tabItem(tabName = "home",
    shiny::fluidRow(shiny::column(width = 12,
      shiny::tags$div(class = "xs-hero",
        shiny::tags$h1("XeniumFlow"),
        shiny::tags$p(
          "A browser-based R Shiny application for 10x Genomics Xenium in situ spatial data.",
          "Upload Xenium cell-feature matrices, cell metadata, morphology images, segmentation and transcripts",
          "(or a saved XeniumFlow object) and move from QC, normalization and clustering to markers, annotation,",
          "condition comparisons, subclustering, spatial statistics, niches, spatial domains and gradients, trajectories,",
          "ligand-receptor, pathway and TF activity and enrichment analysis,",
          "without writing code."),
        shiny::tags$div(class = "xs-hero-actions",
          shiny::actionButton("home_upload", "Start an analysis", icon = shiny::icon("play"),
            class = "btn-primary btn-lg"),
          shiny::actionButton("home_example", "Try the example data", icon = shiny::icon("flask"),
            class = "btn-default btn-lg"),
          shiny::actionButton("home_spatial", "Spatial Analysis", icon = shiny::icon("map-location-dot"),
            class = "btn-default btn-lg"),
          shiny::actionButton("home_manual", "Read the manual", icon = shiny::icon("book-open"),
            class = "btn-default btn-lg"))))),
    shiny::fluidRow(
      shinydashboard::valueBox(n_steps, "Analysis pages, from Data Upload to Pathway and TF Activity",
        icon = shiny::icon("list-check"), color = "light-blue", width = 3),
      shinydashboard::valueBox("62,074", "Cells in the built-in Xenium example (GEO GSE310658)",
        icon = shiny::icon("database"), color = "green", width = 3),
      shinydashboard::valueBox(n_formats, "Figure formats, CSV tables and a one-click bulk ZIP",
        icon = shiny::icon("file-image"), color = "purple", width = 3),
      shinydashboard::valueBox(shiny::textOutput("home_visit_total", inline = TRUE), "Total views",
        icon = shiny::icon("users"), color = "teal", width = 3)),
    shiny::fluidRow(shinydashboard::box(width = 12, title = "Workflow", status = "primary", solidHeader = TRUE,
      shiny::tags$div(class = "xs-flow",
        shiny::tags$div(class = "step", shiny::tags$b("1. Data upload and QC", .noWS = "after"),
          shiny::tags$span("cell_feature_matrix.h5 or CSV, cells.csv(.gz), optional images, boundaries and transcripts, a saved object or the example; QC distributions and filtering")),
        shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
        shiny::tags$div(class = "step", shiny::tags$b("2. Normalize and cluster", .noWS = "after"),
          shiny::tags$span("LogNormalize or SCTransform, PCA, Harmony / CCA / RPCA integration, Louvain or Leiden clusters, sketch clustering, UMAP and doublet review")),
        shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
        shiny::tags$div(class = "step", shiny::tags$b("3. Annotation, markers and gene plots", .noWS = "after"),
          shiny::tags$span("SingleR, GPTCelltype, signatures or manual labels; markers and cluster based gene plots by Seurat cluster or cell type")),
        shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
        shiny::tags$div(class = "step", shiny::tags$b("4. Condition comparison", .noWS = "after"),
          shiny::tags$span("Exploratory cell-level tests or replicate-aware edgeR pseudobulk")),
        shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
        shiny::tags$div(class = "step new", shiny::tags$b("5. Spatial Analysis", .noWS = "after"),
          shiny::tags$span("Morphology overlays, interactive ROI, Moran's I, Geary's C, Ripley's L, niches, BANKSY domains and spatial gradients")),
        shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
        shiny::tags$div(class = "step", shiny::tags$b("6. Advanced and export", .noWS = "after"),
          shiny::tags$span("Trajectory, ligand-receptor, gene networks, GO, GSEA, pathway and TF activity; bulk ZIP, per-cell AnnData and Run Log"))))),
    shiny::fluidRow(
      shinydashboard::box(width = 4, title = "Core workflow", status = "primary", solidHeader = TRUE,
        shiny::tags$ul(class = "xs-feature-list",
          shiny::tags$li(shiny::tags$b("Xenium Analysis:", .noWS = "after"), " data upload, quality control, normalization and PCA with optional sample integration, clustering and UMAP, doublet review, markers, gene plots, condition comparison, subclustering and cell annotation."),
          shiny::tags$li(shiny::tags$b("Inputs:", .noWS = "after"), " cell_feature_matrix.h5 (or a cell-by-gene CSV) with cells.csv.gz / cells.parquet per sample; morphology images, the micron-to-pixel transform, cell boundaries and transcripts are optional. Several samples can be mapped to conditions, batches and donors."),
          shiny::tags$li(shiny::tags$b("Resume:", .noWS = "after"), " a processed object downloaded from Bulk Downloads can be loaded again with all cells, reductions and labels."))),
      shinydashboard::box(width = 4, title = "Spatial Analysis", status = "success", solidHeader = TRUE,
        shiny::tags$ul(class = "xs-feature-list",
          shiny::tags$li(shiny::tags$b("Spatial images:", .noWS = "after"), " cells, genes, segmentation polygons and transcripts on the registered DAPI morphology image."),
          shiny::tags$li(shiny::tags$b("Interactive ROI:", .noWS = "after"), " lasso or box-select cells, inspect them and save region labels."),
          shiny::tags$li(shiny::tags$b("Spatial statistics:", .noWS = "after"), " spatially variable genes with Moran's I or Geary's C and permutation P values; Ripley's L clustering of cell groups."),
          shiny::tags$li(shiny::tags$b("Neighbourhoods and niches:", .noWS = "after"), " niche clustering and within-section enrichment or depletion of neighbouring cell groups."),
          shiny::tags$li(shiny::tags$b("Spatial domains and gradients:", .noWS = "after"), " BANKSY tissue domains and genes that change with distance to a region."))),
      shinydashboard::box(width = 4, title = "Advanced analysis", status = "primary", solidHeader = TRUE,
        shiny::tags$ul(class = "xs-feature-list",
          shiny::tags$li(shiny::tags$b("Trajectory and pseudotime:", .noWS = "after"), " Monocle 3 trajectory, pseudotime from a root cluster and genes that change along it, on UMAP and tissue."),
          shiny::tags$li(shiny::tags$b("Cell-cell communication:", .noWS = "after"), " CellChat with spatial distance constraints and a fast spatial ligand-receptor screen."),
          shiny::tags$li(shiny::tags$b("Gene network, GO, GSEA and pathways:", .noWS = "after"), " co-expression networks and offline enrichment (KEGG, Reactome, WikiPathways, Hallmark) against the measured panel, with every enrichment plot style."),
          shiny::tags$li(shiny::tags$b("Pathway and TF activity:", .noWS = "after"), " PROGENy and CollecTRI activity with decoupleR, Hallmark or your own signatures with UCell, on UMAP and tissue."),
          shiny::tags$li(shiny::tags$b("Run Log and Bulk Downloads:", .noWS = "after"), " live console of every step, Cancel running analysis, and one ZIP with all figures, tables, the run report, run log and session information; per-cell AnnData, 10x and cell table.")))),
    shiny::fluidRow(
      shinydashboard::box(width = 6, title = "Quick start", status = "primary", solidHeader = TRUE,
        shiny::tags$ol(class = "xs-feature-list",
          shiny::tags$li("Open ", shiny::tags$b("Xenium Analysis > Data Upload", .noWS = "after"), ", upload your files or choose the built-in example, then click ", shiny::tags$b("Load dataset", .noWS = "after"), ". The example is downloaded automatically the first time it is used."),
          shiny::tags$li("On ", shiny::tags$b("Quality Control", .noWS = "after"), ", review the QC distributions and click ", shiny::tags$b("Apply QC", .noWS = "after"), ", then work through Normalization and PCA, Clustering and UMAP, Cell Annotation, Markers and DE and Gene Plots with each page's run button. After Cell Annotation, plots and analyses can use Seurat clusters or annotated cell types."),
          shiny::tags$li("Use ", shiny::tags$b("Spatial Analysis", .noWS = "after"), " and ", shiny::tags$b("Advanced Analysis", .noWS = "after"), " for downstream analyses. Every table has ", shiny::tags$b("Download as csv", .noWS = "after"), " and every figure has ", shiny::tags$b("Download plot", .noWS = "after"), "."),
          shiny::tags$li("Watch progress in ", shiny::tags$b("Run Log", .noWS = "after"), " and download everything at once from ", shiny::tags$b("Bulk Downloads", .noWS = "after"), "."))),
      shinydashboard::box(width = 6, title = "Run XeniumFlow locally", status = "primary", solidHeader = TRUE,
        shiny::tags$p(shiny::tags$b("GitHub:"), xs_external_link(github, github)),
        shiny::tags$p("Install the dependencies once (setup/install_packages.R), then launch the app from GitHub or from a local copy of the source code."),
        shiny::tags$pre(paste0("install.packages('shiny')\nshiny::runGitHub('", parts[2] %||% "XeniumFlow",
          "', '", parts[1] %||% "GudaLab", "')")),
        shiny::tags$p("Or download the source code and run:"),
        shiny::tags$pre("library(shiny)\nrunApp('/path/to/XeniumFlow', launch.browser = TRUE)"),
        shiny::tags$p("Windows, Linux and optional-feature instructions are in the ", shiny::tags$b("Manual", .noWS = "after"),
          ". Package and R version details for troubleshooting are on the ", shiny::tags$b("Session Info", .noWS = "after"), " page."))),
    shiny::fluidRow(shinydashboard::box(width = 12, title = "Developers and contact", status = "primary", solidHeader = TRUE,
      shiny::tags$p(
        paste0("XeniumFlow was developed and is maintained by ",
          cr$developed_by %||% "Sankarasubramanian Jagadesan and Babu Guda",
          if (nzchar(cr$affiliation %||% "") && !identical(cr$affiliation, "Details to be provided")) paste0(", ", cr$affiliation),
          ". We share a passion for developing user-friendly tools for biologists, particularly those who do not have access to bioinformaticians or programming expertise. Part of"),
        shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", rel = "noopener noreferrer",
          "Gudalab-Rtools", .noWS = "after"), "."),
      if (nzchar(cr$citation)) shiny::tags$p(shiny::tags$b("How to cite: ", .noWS = "after"), cr$citation))))
}

# ---------------------------------------------------------------------------
# Run Log page (live progress bar, live console, run history)
# ---------------------------------------------------------------------------
xs_runlog_field <- function(id, value = "") shiny::tags$pre(id = id, class = "xs-rl-field", value)

xs_run_progress_ui <- function() {
  shiny::div(class = "xs-run-progress", `data-state` = "idle", role = "status", `aria-live` = "polite",
    shiny::div(class = "progress xs-rp-track",
      shiny::div(class = "progress-bar progress-bar-info xs-rp-bar", role = "progressbar",
        `aria-valuemin` = "0", `aria-valuemax` = "100", `aria-valuenow` = "0",
        style = "width: 0%; min-width: 3em;", "0%")))
}

xs_run_log_console_ui <- function(download_id = "download_log") {
  shiny::tagList(
    shiny::tags$p(class = "xs-console-note",
      "Everything this session does, as it happens: page changes, button clicks with the parameters used, ",
      "the R commands each analysis runs, and the output, messages, warnings and errors shown in the R/RStudio console. ",
      "The full log is included as CONSOLE_LOG.txt, and the run history as Run Log/run-log.csv, in the Bulk Downloads ZIP."),
    shiny::div(class = "xs-console-toolbar",
      shiny::tags$label(shiny::tags$input(type = "checkbox", class = "xs-console-follow", checked = NA), "Auto-scroll"),
      shiny::tags$label(shiny::tags$input(type = "checkbox", class = "xs-console-wrap", checked = NA), "Wrap long lines"),
      shiny::tags$select(class = "form-control input-sm xs-console-filter", `aria-label` = "Show lines",
        shiny::tags$option(value = "all", "Show everything"),
        shiny::tags$option(value = "actions", "Clicks, navigation and status"),
        shiny::tags$option(value = "commands", "Commands only"),
        shiny::tags$option(value = "issues", "Warnings and errors")),
      shiny::tags$button(type = "button", class = "btn btn-default btn-sm xs-console-clear",
        title = "Clears the screen only; the downloaded log keeps every line.",
        shiny::icon("eraser"), "Clear screen"),
      shiny::downloadButton(download_id, "Download log (.txt)", class = "btn-sm"),
      shiny::tags$span(class = "xs-console-count", "0 lines")),
    shiny::div(class = "xs-console-legend",
      shiny::tags$span(class = "cl-cmd", "Command"),
      shiny::tags$span(class = "cl-out", "Output"),
      shiny::tags$span(class = "cl-message", "Message"),
      shiny::tags$span(class = "cl-warning", "Warning"),
      shiny::tags$span(class = "cl-error", "Error"),
      shiny::tags$span(class = "cl-click", "Button / download"),
      shiny::tags$span(class = "cl-nav", "Navigation"),
      shiny::tags$span(class = "cl-event", "Run status")),
    shiny::div(id = "xs-live-console", class = "xs-console", role = "log", tabindex = "0"))
}

xs_runlog_page <- function() {
  shinydashboard::tabItem(tabName = "console",
    xs_page_header("console"),
    shiny::fluidRow(
      shinydashboard::box(width = 4, title = "Current Run", status = "primary", solidHeader = TRUE,
        shiny::tags$b("Section"), xs_runlog_field("xs_rl_section", "Idle"),
        shiny::tags$b("Action"), xs_runlog_field("xs_rl_action", "Waiting for user input"),
        shiny::tags$b("Status"), xs_runlog_field("xs_rl_status", "Idle"),
        shiny::tags$b("Started"), xs_runlog_field("xs_rl_started"),
        shiny::tags$b("Finished"), xs_runlog_field("xs_rl_finished")),
      shinydashboard::box(width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
        xs_run_progress_ui(),
        shiny::tags$b("Running status"), xs_runlog_field("xs_rl_detail", "No analysis is currently running."),
        shiny::tags$b("Latest selected parameters"), xs_runlog_field("xs_rl_params", "No parameters captured yet."),
        shiny::div(class = "xs-cancel-row",
          shinyWidgets::actionBttn("cancel_job", "Cancel running analysis", style = "bordered",
            color = "danger", icon = shiny::icon("stop"), size = "sm")))),
    shiny::fluidRow(shinydashboard::box(width = 12, title = "Live Console", status = "primary",
      solidHeader = TRUE, xs_run_log_console_ui())),
    shiny::fluidRow(xs_box_kind(shinydashboard::box(width = 12, title = "Run History", status = "success",
      solidHeader = TRUE, collapsible = TRUE,
      shiny::div(class = "xs-result-toolbar", shiny::div(class = "xs-result-actions",
        shinyWidgets::downloadBttn("download_run_history", "Download run-log.csv", style = "unite",
          color = "primary", size = "sm"))),
      shinycssloaders::withSpinner(DT::DTOutput("run_history_table"), color = "#3c8dbc")), "table")),
    shiny::fluidRow(
      xs_info_box("Selected Run Parameters", width = 6, shiny::verbatimTextOutput("run_history_selected_params")),
      xs_info_box("Selected Run Messages", width = 6, shiny::verbatimTextOutput("run_history_selected_message"))))
}

# ---------------------------------------------------------------------------
# Bulk Downloads page
# ---------------------------------------------------------------------------
XS_IMAGE_FORMAT_CHOICES <- c("JPG" = "jpg", "PNG" = "png", "TIFF" = "tiff", "PDF" = "pdf",
  "SVG" = "svg", "BMP" = "bmp", "EPS" = "eps", "PS" = "ps")

xs_bulk_page <- function() {
  shinydashboard::tabItem(tabName = "downloads",
    xs_page_header("downloads"),
    shiny::fluidRow(
      xs_settings_box("Bulk Results Download", width = 4,
        shiny::selectInput("bulk_image_format", "Image format", choices = XS_IMAGE_FORMAT_CHOICES, selected = "jpg"),
        shiny::numericInput("bulk_image_dpi", "Image resolution (dpi)", value = 300, min = 72, max = 600),
        shiny::checkboxInput("bulk_all_variants",
          "Also include every plot style and labeled / unlabeled variant", TRUE),
        shiny::helpText("Each figure keeps its automatically fitted width and height. Raster formats (PNG, JPG, TIFF, BMP) use the selected dpi. Variants add UMAP and spatial views split by sample and condition, every gene-plot style for the selected genes and every enrichment style; large term lists produce many files."),
        xs_run_button("prepare_bulk", "Download completed results ZIP", "download"),
        shinyjs::hidden(shiny::downloadButton("download_bulk", "Download ZIP", class = "btn-success btn-block"))),
      xs_box_kind(shinydashboard::box(width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
        shiny::tags$div(class = "progress xs-bulk-track",
          shiny::tags$div(id = "xs_bulk_progress_bar", class = "progress-bar progress-bar-info", role = "progressbar",
            `aria-valuenow` = "0", `aria-valuemin` = "0", `aria-valuemax` = "100",
            style = "width: 0%; min-width: 3em;", "0%")),
        shiny::tags$b("Status"),
        shiny::tags$pre(id = "xs_bulk_status", class = "xs-rl-field", "Idle\nNo bulk download has started."),
        shiny::tags$b("Available completed outputs"),
        shiny::verbatimTextOutput("bulk_download_summary")), "info")),
    shiny::fluidRow(xs_box_kind(shinydashboard::box(width = 12, title = "Included Analysis Sections",
      status = "success", solidHeader = TRUE, collapsible = TRUE,
      shiny::div(class = "xs-result-toolbar", shiny::div(class = "xs-result-actions",
        shinyWidgets::actionBttn("refresh_bulk_download_table", "Refresh table", style = "unite",
          color = "primary", icon = shiny::icon("refresh"), size = "sm"))),
      shinycssloaders::withSpinner(DT::DTOutput("bulk_download_table"), color = "#3c8dbc")), "table")),
    shiny::fluidRow(
      xs_settings_box("Processed Seurat object", width = 4,
        xs_help("Prepare the current object first; the download starts automatically when serialization completes. Load it again later with Data Upload > Resume saved XeniumFlow RDS."),
        xs_run_button("prepare_object", "Prepare and download .rds object", "box-archive"),
        shinyjs::hidden(shiny::downloadButton("download_object", "Download object",
          class = "btn-success btn-block"))),
      xs_percell_box(),
      xs_info_box("Export inventory", width = 4, collapsed = TRUE,
        shiny::verbatimTextOutput("export_inventory"))))
}

# ---------------------------------------------------------------------------
# Session Info and About pages
# ---------------------------------------------------------------------------
xs_session_page <- function() {
  shinydashboard::tabItem(tabName = "session",
    xs_page_header("session"),
    shiny::fluidRow(
      shinydashboard::valueBoxOutput("session_r"),
      shinydashboard::valueBoxOutput("session_seurat"),
      shinydashboard::valueBoxOutput("session_memory")),
    shiny::fluidRow(shinydashboard::box(width = 12, title = "R session", status = "primary", solidHeader = TRUE,
      collapsible = TRUE,
      shinyWidgets::downloadBttn("download_session", "Download session-info.txt", style = "unite",
        color = "primary", size = "sm"),
      shiny::br(), shiny::br(),
      shinycssloaders::withSpinner(shiny::verbatimTextOutput("session_info", placeholder = TRUE),
        color = "#3c8dbc"))),
    shiny::fluidRow(xs_table_box_ui("package_table", "Key package versions")),
    shiny::fluidRow(xs_table_box_ui("analysis_settings", "Recorded analysis parameters")))
}

xs_about_page <- function(content = XS_SITE_CONTENT) {
  shinydashboard::tabItem(tabName = "about",
    xs_page_header("about"),
    shiny::fluidRow(shinydashboard::box(width = 12, title = "About XeniumFlow", status = "primary", solidHeader = TRUE,
      shiny::tags$p(shiny::tags$b("XeniumFlow"), " is an R Shiny application for end-to-end analysis of 10x Genomics Xenium in situ data, built on Seurat and Bioconductor. It combines registered morphology images, cell segmentations, transcript positions, Seurat expression analysis and spatial statistics."),
      shiny::tags$p(shiny::tags$b("Workflow:"), " import Xenium outputs (one or several samples), QC and filtering, normalization (LogNormalize or SCTransform), PCA and Harmony / CCA / RPCA integration, clustering (Louvain, Leiden, sketch) and UMAP, doublet review, markers and gene plots, condition comparisons (cell-level or replicate-aware pseudobulk), subclustering, cell-type annotation, spatial images and interactive regions, spatial statistics (Moran's I, Geary's C, Ripley's L), niches and neighbourhood tests, BANKSY spatial domains, spatial gradients, trajectory, CellChat and spatial ligand-receptor screening, gene networks, GO, GSEA and pathway enrichment, and pathway / TF activity."),
      shiny::tags$p(shiny::tags$b("Outputs:"), " every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS and every table as CSV, one at a time or together in the Bulk Downloads ZIP, which also includes the run report, the session information and the full run log; the processed object and per-cell data (AnnData, 10x, cell table) are downloaded from Bulk Downloads."),
      shiny::tags$p(shiny::tags$b("Data and method provenance:")),
      shiny::tags$ul(
        shiny::tags$li(xs_external_link("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310658", "Public control/treatment example: GEO GSE310658")),
        shiny::tags$li(xs_external_link("https://satijalab.org/seurat/articles/seurat5_spatial_vignette_2", "Seurat v5 image-based spatial analysis vignette")),
        shiny::tags$li(xs_external_link("https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs", "10x Genomics Xenium output documentation"))),
      shiny::tags$p(shiny::tags$b("Session policy:"), " a session closes after 24 hours without mouse, keyboard, touch, scroll or click activity. The visitor counter increments once for every new Shiny session (not unique people) and persists across app restarts; no third-party analytics are used."),
      shiny::tags$p(shiny::tags$b("Developers:"), " Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of ", shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", rel = "noopener noreferrer", "Gudalab-Rtools", .noWS = "after"), "."))))
}
