# =============================================================================
# xs_ports.R  -  pages and boxes added to XeniumFlow from the other SpatioProfiler apps
#
#   Doublet Review           own page (was inside Clustering and UMAP)
#   Subclustering            from VisiumFlow (davis_subcluster)
#   Spatial Domains          BANKSY, from VisiumFlow (davis_domains)
#   Spatial Gradients        from VisiumFlow (davis_gradient)
#   Pathway and TF Activity  decoupleR / PROGENy / CollecTRI, from VisiumFlow
#   Spatial Statistics       + Geary's C and Ripley's L (TetonFlow)
#   Cell-Cell Communication  + spatial ligand-receptor screen (MerscopeFlow)
#   Bulk Downloads           + per-cell data: AnnData, 10x, cell table (TetonFlow)
# The analyses themselves are in R/davis_methods.R (shared with CosmxFlow and
# MerscopeFlow); this file holds only the XeniumFlow pages and their server logic.
# =============================================================================

# ---------------------------------------------------------------------------
# Optional image / transform / boundary / transcript files of an upload with
# several samples: each file goes to the sample whose name (or count file
# name) starts the file name, e.g. Normal_morphology.jpg -> sample Normal.
# Returns one list(images, transform, boundaries, molecules) per sample.
# ---------------------------------------------------------------------------
xs_upload_extras_by_sample <- function(samples, count_names, extras) {
  n <- length(samples)
  stem <- function(x) sub("[.](csv|tsv|txt|h5|parquet|rds)([.]gz)?$", "", basename(x), ignore.case = TRUE)
  keys <- lapply(seq_len(n), function(i)
    unique(tolower(trimws(c(as.character(samples[i]), stem(count_names[i]))))))
  keys <- lapply(keys, function(k) k[nzchar(k)])
  out <- lapply(seq_len(n), function(i) list(images = NULL, transform = NULL, boundaries = NULL, molecules = NULL))
  unmatched <- character()
  for (kind in names(extras)) {
    paths <- extras[[kind]]
    if (!length(paths)) next
    for (j in seq_along(paths)) {
      file <- names(paths)[j] %||% basename(paths[j])
      nm <- tolower(file)
      score <- vapply(keys, function(k) {
        hit <- k[startsWith(nm, k) & (nchar(nm) == nchar(k) |
          substr(nm, nchar(k) + 1L, nchar(k) + 1L) %in% c("_", "-", ".", " "))]
        if (length(hit)) max(nchar(hit)) else 0L
      }, integer(1))
      if (!length(score) || max(score) == 0L) { unmatched <- c(unmatched, file); next }
      if (sum(score == max(score)) > 1L) stop("The file ", file, " starts with more than one sample name.")
      i <- which.max(score)
      if (!identical(kind, "images") && length(out[[i]][[kind]]))
        stop("Two ", kind, " files start with the sample name ", samples[i], ": ",
             names(out[[i]][[kind]]), " and ", file, ".")
      out[[i]][[kind]] <- c(out[[i]][[kind]], paths[j])
    }
  }
  if (length(unmatched))
    stop("With several samples, start each image, transform, boundary or transcript file name with ",
         "its sample name (", paste(samples, collapse = ", "), "), e.g. ", samples[1], "_morphology.jpg. ",
         "Not matched: ", paste(unmatched, collapse = ", "), ".")
  out
}

# ---------------------------------------------------------------------------
# "One ZIP per sample" uploads. Each ZIP holds one sample, named after it
# (Normal.zip -> sample Normal): the count table and the cell metadata, and
# optionally the image(s), the micron-to-pixel transform, the cell boundaries
# and the transcripts. The files are recognized by their names.
# ---------------------------------------------------------------------------
xs_zip_sample_name <- function(x) sub("[.]zip$", "", basename(x), ignore.case = TRUE)

xs_classify_sample_files <- function(files, label = "the ZIP") {
  b <- tolower(basename(files))
  table_ext <- grepl("[.](csv|tsv|txt)([.]gz)?$|[.]parquet$", b)
  kind <- rep(NA_character_, length(files))
  kind[grepl("[.](tif|tiff|png|jpe?g)$", b)] <- "images"
  kind[is.na(kind) & table_ext & grepl("transform|micron_to|pixel_to", b)] <- "transform"
  kind[is.na(kind) & table_ext & grepl("boundar|polygon|segmentation", b)] <- "boundaries"
  kind[is.na(kind) & table_ext & grepl("transcript|molecule|tx_file", b)] <- "molecules"
  kind[is.na(kind) & grepl("[.]h5$", b)] <- "counts"
  kind[is.na(kind) & table_ext & grepl("exprmat|cell_by_gene|cell_feature_matrix|count|expression", b)] <- "counts"
  kind[is.na(kind) & table_ext & grepl("metadata|cells", b)] <- "metadata"
  # a 10x matrix folder (matrix.mtx, features.tsv, barcodes.tsv) is a count table
  mtx <- grepl("^matrix[.]mtx([.]gz)?$", b)
  if (any(mtx) && !any(kind %in% "counts", na.rm = TRUE)) {
    d <- dirname(files[mtx][1])
    kind[dirname(files) == d] <- "mtx_part"
    files <- c(files, d); kind <- c(kind, "counts")
  }
  # the one table left without a name keyword (e.g. Normal.csv.gz) is the count table
  rest <- which(is.na(kind) & c(table_ext, rep(FALSE, length(kind) - length(table_ext))))
  if (!any(kind %in% "counts") && length(rest) == 1L) { kind[rest] <- "counts"; rest <- integer() }
  if (!any(kind %in% "metadata") && length(rest) == 1L) kind[rest] <- "metadata"
  pick <- function(k) files[kind %in% k]
  out <- list(counts = pick("counts"), metadata = pick("metadata"), images = pick("images"),
              transform = pick("transform"), boundaries = pick("boundaries"), molecules = pick("molecules"))
  if (length(out$counts) != 1L)
    stop(label, ": ", if (length(out$counts)) "more than one" else "no", " count table found (",
         "name it with counts, exprMat, cell_by_gene or cell_feature_matrix; files: ",
         paste(basename(files), collapse = ", "), ").")
  if (length(out$metadata) != 1L)
    stop(label, ": ", if (length(out$metadata)) "more than one" else "no", " cell metadata table found (",
         "name it with metadata or cells; files: ", paste(basename(files), collapse = ", "), ").")
  for (k in c("transform", "boundaries", "molecules"))
    if (length(out[[k]]) > 1L) stop(label, " holds more than one ", k, " file: ",
                                     paste(basename(out[[k]]), collapse = ", "), ".")
  lapply(out, function(p) if (length(p)) stats::setNames(p, basename(p)) else NULL)
}

xs_read_sample_zips <- function(zip_paths, out_dir) {
  zip_names <- names(zip_paths) %||% basename(zip_paths)
  lapply(seq_along(zip_paths), function(i) {
    zp <- unname(zip_paths[[i]]); label <- zip_names[i]
    listing <- tryCatch(utils::unzip(zp, list = TRUE), error = function(e)
      stop(label, " is not a readable ZIP file.", call. = FALSE))
    nm <- listing$Name
    if (any(grepl("(^|[/\\\\])[.][.]([/\\\\]|$)", nm) | grepl("^([/\\\\]|[A-Za-z]:)", nm)))
      stop(label, " contains unsafe file paths.")
    keep <- nm[!grepl("/$", nm) & !grepl("(^|/)(__MACOSX|[.])", nm)]
    if (!length(keep)) stop(label, " is empty.")
    dir <- file.path(out_dir, paste0("sample_zip_", i))
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(zp, files = keep, exdir = dir)
    c(list(sample = xs_zip_sample_name(label), zip = label),
      xs_classify_sample_files(file.path(dir, keep), label))
  })
}

# ---------------------------------------------------------------------------
# User interface
# ---------------------------------------------------------------------------
xs_doublets_page <- function() {
  xs_analysis_page("doublets",
    settings = tagList(xs_settings_box("Mixed-cell / doublet screen",
      xs_help("scDblFinder was designed for sequencing doublets, not segmented Xenium cells. This opt-in screen is exploratory: targeted panels, true co-expression and segmentation errors can cause false flags. Review microscopy and markers before removal. No cells are removed automatically."),
      numericInput("doublet_rate", "Assumed mixed-cell fraction (sensitivity parameter)", .05, .001, .49, .01),
      checkboxInput("doublet_consent", "I understand this is not a validated Xenium doublet call", FALSE),
      xs_run_button("run_doublet_screen", "Run doublet screen", "magnifying-glass")
    ),
    xs_settings_box("Before / after views",
      xs_help("UMAP and tissue of the cells before the removal (when the screen ran) and after it (the reclustered cells). Colour and split them by any grouping; the Bulk Downloads ZIP has every colouring, with and without the condition split."),
      selectInput("doublet_color_by", "Color cells by", choices = c("Doublet call" = "doublet_call", "Seurat cluster" = "seurat_clusters")),
      selectInput("doublet_split_by", "Split by", choices = c("None" = "none"))
    )),
    results = tagList(
      xs_info_box("How to use this page",
        tags$p("Run Clustering and UMAP first. The screen scores every cell within its own sample. Select the cells to remove in the review table, tick the confirmation and click Remove selected cells and recluster: normalization, integration and clustering are then rerun with the saved settings.")),
      xs_box_kind(box(width = 12, title = "Mixed-cell review: select cells to remove", status = "success",
        solidHeader = TRUE, collapsible = TRUE,
        div(class = "xs-result-toolbar", div(class = "xs-result-actions",
          shinyWidgets::actionBttn("doublet_select_flagged", "Select all flagged cells", style = "unite",
            color = "primary", icon = icon("check-double"), size = "sm"),
          shinyWidgets::actionBttn("doublet_clear_selection", "Clear selection", style = "bordered",
            color = "primary", icon = icon("eraser"), size = "sm"))),
        DTOutput("doublet_review_table"),
        uiOutput("doublet_selection_summary"),
        xs_help("The table lists every screened cell, highest score first. Click rows to select cells, or click Select all flagged cells, and review them. Then tick the box below and click Remove selected cells and recluster. Old cluster labels are preserved, but new cluster numbers may differ."),
        checkboxInput("doublet_remove_confirm", "Remove my selected cells and rerun preprocessing / clustering", FALSE),
        shinyWidgets::actionBttn("remove_doublets", "Remove selected cells and recluster", style = "bordered",
          color = "warning", icon = icon("scissors"), size = "sm")), "table"),
      xs_plot_box_ui("doublet_score_plot", "Doublet scores on tissue"),
      xs_plot_box_ui("doublet_umap_before", "UMAP before doublet removal"),
      xs_plot_box_ui("doublet_umap_after", "UMAP after doublet removal"),
      xs_plot_box_ui("doublet_spatial_before", "Tissue before doublet removal"),
      xs_plot_box_ui("doublet_spatial_after", "Tissue after doublet removal"),
      xs_table_box_ui("doublet_counts", "Cells per sample and cluster before and after removal"),
      xs_table_box_ui("doublet_table", "Exploratory mixture-screen results"),
      xs_table_box_ui("doublet_cluster_map", "Cluster correspondence after removal"),
      xs_table_box_ui("doublet_removed", "Reviewed removed cells")
    )
  )
}

xs_subcluster_page <- function() {
  xs_analysis_page("subcluster",
    settings = tagList(
      xs_settings_box("Subclustering settings",
        selectInput("subcluster_group_by", "Subcluster cells of", choices = c("Seurat cluster" = "seurat_clusters")),
        selectizeInput("subcluster_groups", "Clusters / cell types to subcluster", choices = character(),
                       multiple = TRUE, options = list(placeholder = "Choose one or more groups")),
        selectInput("subcluster_method", "Normalization of the subset", c("LogNormalize", "SCTransform"), "LogNormalize"),
        numericInput("subcluster_nfeatures", "Variable features", 2000, 20, 10000, 20),
        fluidRow(
          column(6, numericInput("subcluster_npcs", "Principal components", 30, 2, 100, 1)),
          column(6, numericInput("subcluster_dims", "PC dimensions", 20, 2, 100, 1))),
        fluidRow(
          column(6, numericInput("subcluster_k", "Nearest neighbors", 20, 5, 100, 1)),
          column(6, numericInput("subcluster_resolution", "Resolution", 0.5, 0.05, 3, 0.05))),
        selectInput("subcluster_algorithm", "Clustering algorithm", XS_CLUSTER_ALGORITHMS, "1"),
        xs_run_button("run_subcluster", "Run subclustering", "sitemap")
      ),
      xs_settings_box("Annotate subclusters (cell types)",
        xs_help("After subclustering, give each subcluster a cell type: SingleR with a celldex reference, GPTCelltype (OpenAI) from the subcluster markers, your marker signatures, or your own labels (S0, S1 ... are the subclusters; write them as 0: label, 1: label)."),
        selectInput("subannot_method", "Method", c("SingleR reference annotation" = "singler",
          "GPTCelltype (OpenAI API)" = "gptcelltype",
          "Custom marker signatures (offline)" = "signature", "Manual subcluster labels" = "manual"), "singler"),
        conditionalPanel("input.subannot_method == 'singler'",
          selectInput("subannot_reference", "SingleR reference", unlist(unname(DAVIS_SINGLER_REFERENCES)), "mouse_rnaseq")),
        conditionalPanel("input.subannot_method == 'gptcelltype'",
          selectInput("subannot_gpt_species", "Species", c("Mouse" = "mouse", "Human" = "human"), "mouse"),
          textInput("subannot_gpt_tissue", "Tissue / biological context", "",
                    placeholder = "empty: the tissue entered on Cell Annotation"),
          davis_gpt_model_input("subannot_gpt_model", "OpenAI model"),
          numericInput("subannot_gpt_top_genes", "Top marker genes per subcluster", 10, 3, 30, 1),
          htmltools::tagQuery(passwordInput("subannot_gpt_api_key", "OpenAI API key", value = ""))$
            find("input")$addAttrs(autocomplete = "off", autocapitalize = "none",
                                  spellcheck = "false")$allTags(),
          checkboxInput("subannot_gpt_consent",
            "I consent to send subcluster marker gene names and tissue/species context to OpenAI.", FALSE),
          xs_help("Uses the markers of each subcluster found by Run subclustering. Only marker gene names and the context above are sent; the key is used for this request only and is never stored, logged or downloaded.")),
        conditionalPanel("input.subannot_method == 'signature'",
          tags$p("One cell type per line: Cell type: GENE1, GENE2, GENE3"),
          textAreaInput("subannot_signatures", NULL, rows = 6,
            placeholder = "T cell: Cd3d, Cd3e\nMyeloid: Lyz2, Cd68")),
        conditionalPanel("input.subannot_method == 'manual'",
          tags$p("One subcluster per line: subcluster number: label"),
          textAreaInput("subannot_manual", NULL, rows = 6, placeholder = "0: Naive T cell\n1: Effector T cell")),
        xs_run_button("run_subannot", "Annotate subclusters", "tags")
      ),
      xs_settings_box("Save subcluster labels",
        xs_help("Adds a metadata column: subclustered cells get '<group>_S<n>', all other cells keep their group label. When the subclusters were annotated, a second column '<name>_cell_type' holds their cell types (other cells keep their annotated cell type). The columns can then be chosen on Markers and DE, Gene Plots, GO / GSEA / Pathway Analysis and the spatial pages."),
        textInput("subcluster_column", "Metadata column name", "xs_subcluster"),
        xs_secondary_button("save_subcluster", "Save labels to the object", "floppy-disk")
      )
    ),
    results = tagList(
      xs_info_box("Result", uiOutput("subcluster_summary")),
      xs_plot_box_ui("subcluster_umap", "Subcluster UMAP"),
      xs_plot_box_ui("subcluster_spatial", "Subclusters on tissue"),
      xs_plot_box_ui("subcluster_dot", "Top markers of each subcluster"),
      xs_plot_box_ui("subcluster_celltype_umap", "Subcluster cell types on UMAP"),
      xs_plot_box_ui("subcluster_celltype_spatial", "Subcluster cell types on tissue"),
      xs_table_box_ui("subcluster_celltypes", "Cell type of each subcluster"),
      xs_table_box_ui("subcluster_markers", "Subcluster markers"),
      xs_table_box_ui("subcluster_abundance", "Subcluster abundance per sample")
    )
  )
}

xs_domains_page <- function() {
  xs_analysis_page("domains",
    settings = xs_settings_box("Spatial domain settings",
      selectInput("domain_method", "Method", c("BANKSY (Bioconductor Banksy)" = "banksy",
                                               "Built-in BANKSY-style (no extra package)" = "builtin"), "banksy"),
      sliderInput("domain_lambda", "Neighbourhood weight lambda (0.2 = cell types, 0.8 = domains)", 0, 1, 0.8, 0.05),
      fluidRow(
        column(6, numericInput("domain_k", "Spatial neighbours (k_geom)", 15, 4, 100, 1)),
        column(6, numericInput("domain_npcs", "Principal components", 20, 5, 50, 1))),
      fluidRow(
        column(6, numericInput("domain_resolution", "Resolution", 0.5, 0.05, 3, 0.05)),
        column(6, numericInput("domain_genes", "Genes used", 2000, 50, 10000, 50))),
      checkboxInput("domain_integrate", "Align tissue sections with Harmony", TRUE),
      xs_help("BANKSY (Singhal et al., Nat Genet 2024) augments each cell's expression with its neighbourhood mean; high lambda finds tissue domains. Domains are saved in the metadata column xs_domain."),
      xs_run_button("run_domains", "Run spatial domains", "layer-group")
    ),
    results = tagList(
      xs_info_box("Result", uiOutput("domain_summary")),
      xs_plot_box_ui("domain_map", "Spatial domains on tissue"),
      xs_plot_box_ui("domain_umap", "Spatial domains on UMAP"),
      xs_plot_box_ui("domain_composition", "Cell composition of each domain",
        controls = selectInput("domain_composition_by", "Composition by", choices = c("Seurat cluster" = "seurat_clusters"))),
      xs_table_box_ui("domain_table", "Domain size per sample"),
      xs_table_box_ui("domain_markers", "Domain marker genes")
    )
  )
}

xs_gradients_page <- function() {
  xs_analysis_page("gradients",
    settings = xs_settings_box("Spatial gradient settings",
      selectInput("gradient_group_by", "Region defined by", choices = c("Seurat cluster" = "seurat_clusters")),
      selectizeInput("gradient_anchors", "Region group(s)", choices = character(), multiple = TRUE,
                     options = list(placeholder = "e.g. a tumour cell type or an ROI label")),
      fluidRow(
        column(6, numericInput("gradient_max_dist", "Maximum distance (µm)", 200, 5, 10000, 5)),
        column(6, numericInput("gradient_bins", "Distance bins", 10, 3, 50, 1))),
      fluidRow(
        column(6, numericInput("gradient_genes", "Genes tested", 1000, 10, 10000, 10)),
        column(6, numericInput("gradient_top", "Genes in the profile plot", 6, 1, 20, 1))),
      xs_help("Every cell outside the region gets its distance to the nearest region cell in its own section. Genes are ranked by the Spearman correlation of expression with that distance (BH FDR). Region labels drawn on Interactive ROI can be used (xs_roi)."),
      xs_run_button("run_gradients", "Run spatial gradients", "arrows-left-right-to-line")
    ),
    results = tagList(
      xs_info_box("Result", uiOutput("gradient_summary")),
      xs_plot_box_ui("gradient_profile", "Expression profiles with distance to the region"),
      xs_plot_box_ui("gradient_map", "Distance to the region on tissue"),
      xs_plot_box_ui("gradient_gene_map", "Gene on tissue",
        controls = selectizeInput("gradient_gene", "Gene", choices = character())),
      xs_table_box_ui("gradient_table", "Distance-associated genes")
    )
  )
}

xs_activity_page <- function() {
  xs_analysis_page("activity",
    settings = tagList(
      xs_settings_box("Pathway and TF activity settings",
        selectInput("activity_type", "Activity", c("Pathway activity (PROGENy)" = "progeny",
          "Transcription-factor activity (CollecTRI / DoRothEA)" = "tf",
          "Hallmark gene sets (MSigDB, UCell)" = "hallmark", "My gene signature (UCell)" = "custom"), "progeny"),
        selectInput("activity_species", "Organism", c("Human" = "human", "Mouse" = "mouse"), "mouse"),
        selectInput("activity_method", "decoupleR method", c("Univariate linear model (ulm)" = "ulm",
          "Multivariate linear model (mlm)" = "mlm", "Weighted mean (wmean)" = "wmean"), "ulm"),
        conditionalPanel("input.activity_type == 'custom'",
          textAreaInput("activity_genes", "Genes of my signature", rows = 3, placeholder = "Gene1, Gene2, Gene3")),
        numericInput("activity_max", "Maximum activities kept (most variable)", 50, 5, 500, 5),
        xs_help("PROGENy (Schubert et al. 2018) and CollecTRI (Mueller-Dott et al. 2023) are scored with decoupleR (Badia-i-Mompel et al. 2022). Targeted panels of 300-500 genes cover few footprint genes, so scores are most reliable on 5K panels."),
        xs_run_button("run_activity", "Run activity analysis", "bolt")
      ),
      xs_settings_box("Display",
        selectInput("activity_group_by", "Summarize by", choices = c("Seurat cluster" = "seurat_clusters")),
        selectizeInput("activity_features", "Activities to map (up to 6)", choices = character(), multiple = TRUE,
                       options = list(maxItems = 6)))
    ),
    results = tagList(
      xs_info_box("Result", uiOutput("activity_summary")),
      xs_plot_box_ui("activity_heatmap", "Mean activity per group"),
      xs_plot_box_ui("activity_maps", "Activity on tissue", "auto"),
      xs_plot_box_ui("activity_umap", "Activity on UMAP", "auto"),
      xs_table_box_ui("activity_table", "Mean activity per group")
    )
  )
}

xs_spstats_extra_settings <- function() {
  tagList(
    xs_settings_box("Ripley's L", collapsible = TRUE,
      selectInput("ripley_group", "Cell groups", choices = c("Seurat cluster" = "seurat_clusters")),
      numericInput("ripley_sim", "Random relabellings for the envelope", 19, 5, 199, 1),
      numericInput("ripley_max_cells", "Maximum cells per section", 20000, 500, 200000, 500),
      xs_run_button("run_ripley", "Run Ripley's L", "circle-nodes"))
  )
}

xs_spstats_extra_results <- function() {
  tagList(
    xs_plot_box_ui("ripley_plot", "Ripley's L of cell groups"),
    xs_table_box_ui("ripley_table", "Ripley's L results")
  )
}

xs_lrscreen_settings <- function() {
  xs_settings_box("3. Spatial ligand-receptor screen", collapsible = TRUE,
    tags$p("A fast, panel-aware screen beside CellChat (as in MerscopeFlow): mean ligand in the sending group x mean receptor in the receiving group x how often the two groups are spatial neighbours."),
    selectInput("lrs_group", "Cell groups", choices = c("Seurat cluster" = "seurat_clusters")),
    selectInput("lrs_source", "Ligand-receptor pairs", c("CellChatDB" = "cellchatdb",
      "Built-in curated pairs" = "builtin", "My pairs (CSV: ligand, receptor, pathway)" = "custom"), "cellchatdb"),
    conditionalPanel("input.lrs_source == 'cellchatdb'",
      selectInput("lrs_category", "CellChatDB category", DAVIS_LR_CATEGORIES)),
    conditionalPanel("input.lrs_source == 'custom'",
      fileInput("lrs_pairs_file", "Pair table (.csv)", accept = c(".csv", "text/csv"))),
    selectInput("lrs_organism", "Organism", c("Human" = "human", "Mouse" = "mouse"), "mouse"),
    fluidRow(
      column(6, numericInput("lrs_k", "Spatial neighbors", 12, 2, 100, 1)),
      column(6, numericInput("lrs_min_cells", "Minimum cells per group", 10, 1, 100000, 1))),
    xs_run_button("run_lrscreen", "Run ligand-receptor screen", "magnifying-glass-chart"))
}

xs_lrscreen_results <- function() {
  tagList(
    xs_plot_box_ui("lrs_plot", "Spatial ligand-receptor screen",
      controls = tagList(selectInput("lrs_style", "Plot", DAVIS_LR_STYLES),
        selectInput("lrs_pathway", "Pathway", c("All" = "All")))),
    xs_table_box_ui("lrs_table", "Ligand-receptor screen scores"),
    xs_table_box_ui("lrs_coverage", "Ligand-receptor pairs measured in the panel")
  )
}

xs_percell_box <- function() {
  xs_settings_box("Per-cell data", width = 4,
    xs_help("For Python (scanpy, squidpy) and other tools: AnnData with counts, normalized data, metadata, UMAP / PCA and spatial coordinates; 10x matrices; a cell table with metadata and embeddings. The files are zipped and the download starts automatically."),
    checkboxGroupInput("percell_formats", NULL, c("AnnData (.h5ad)" = "h5ad", "10x matrices (.mtx.gz)" = "10x",
                                                  "Cell table (.csv)" = "table"), selected = c("h5ad", "table")),
    xs_run_button("prepare_percell", "Prepare and download per-cell data", "table-cells"),
    shinyjs::hidden(shiny::downloadButton("download_percell", "Download per-cell data", class = "btn-success btn-block")))
}

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
xs_ports_server <- function(input, output, session, rv, registry, shared, run_job, session_dir) {
  err <- function(e) showNotification(conditionMessage(e), type = "error", duration = NULL)
  pick <- function(current, choices, default = NULL) {
    if (!is.null(current) && length(current) && all(current %in% choices)) current else
      if (!is.null(default) && default %in% choices) default else unname(choices)[1]
  }
  obj_or_null <- function() if (is.null(rv$dataset)) NULL else rv$dataset$object
  levels_of <- function(col) {
    obj <- obj_or_null(); if (is.null(obj) || is.null(col) || !col %in% names(obj[[]])) return(character())
    x <- obj[[]][[col]]
    lv <- if (is.factor(x)) levels(droplevels(x)) else sort(unique(as.character(x)))
    lv[!is.na(lv) & nzchar(lv)]
  }

  # Grouping choices of the new pages follow the object.
  # Seurat clusters are selected as soon as they exist (after clustering, the
  # earlier choice - a sample or condition column - is replaced once)
  had_clusters <- new.env(parent = emptyenv())
  observe({
    obj <- obj_or_null(); req(obj)
    gc <- xs_grouping_choices(obj)
    if (!length(gc)) return()
    fresh <- "seurat_clusters" %in% gc && !isTRUE(had_clusters$yes)
    had_clusters$yes <- "seurat_clusters" %in% gc
    for (id in c("subcluster_group_by", "gradient_group_by", "activity_group_by", "ripley_group",
                 "lrs_group", "domain_composition_by"))
      updateSelectInput(session, id, choices = gc,
                        selected = if (fresh) "seurat_clusters" else pick(isolate(input[[id]]), gc, "seurat_clusters"))
  })
  # Organism defaults to the species of a newly loaded dataset.
  observeEvent(rv$dataset$loaded_at, {
    sp <- tolower(as.character(rv$dataset$object@misc$xs_species %||% ""))
    if (sp %in% c("human", "mouse")) for (id in c("activity_species", "lrs_organism"))
      updateSelectInput(session, id, selected = sp)
  }, ignoreNULL = TRUE)
  # Seurat clusters by default; the first group is preselected so that the
  # page can be run as it opens
  observeEvent(list(input$subcluster_group_by, rv$dataset), {
    lv <- levels_of(input$subcluster_group_by)
    sel <- intersect(isolate(input$subcluster_groups), lv)
    if (!length(sel) && length(lv)) sel <- lv[[1]]
    updateSelectizeInput(session, "subcluster_groups", choices = lv, selected = sel)
  })
  observeEvent(list(input$gradient_group_by, rv$dataset), {
    lv <- levels_of(input$gradient_group_by)
    sel <- intersect(isolate(input$gradient_anchors), lv)
    if (!length(sel) && length(lv)) sel <- lv[[1]]
    updateSelectizeInput(session, "gradient_anchors", choices = lv, selected = sel)
  })
  observeEvent(rv$dataset$loaded_at, {
    sp <- tolower(as.character(rv$dataset$object@misc$xs_species %||% ""))
    refs <- DAVIS_SINGLER_REFERENCES[[if (sp %in% names(DAVIS_SINGLER_REFERENCES)) sp else "mouse"]]
    updateSelectInput(session, "subannot_reference", choices = refs, selected = refs[[1]])
    updateSelectInput(session, "subannot_gpt_species", selected = if (identical(sp, "human")) "human" else "mouse")
  }, ignoreNULL = TRUE)

  # ---- Doublet Review: scores on tissue -------------------------------------
  xs_plot_box_server("doublet_score_plot", function() {
    z <- rv$doublets; obj <- obj_or_null()
    if (is.null(z) || is.null(obj) || !all(c("cell", "score") %in% names(z))) return(NULL)
    co <- davis_sp_coords(obj); co <- co[co$cell %in% z$cell, , drop = FALSE]
    davis_sp_map(co, stats::setNames(as.numeric(z$score), z$cell), title = "Mixed-cell score", legend = "Score")
  }, registry, "Doublet_scores_spatial", "Doublet_Review")

  # ---- Subclustering ---------------------------------------------------------
  observeEvent(input$run_subcluster, {
    req(rv$dataset)
    tryCatch({
      groups <- input$subcluster_groups
      if (!length(groups)) stop("Choose at least one cluster or cell type to subcluster.")
      run_job("subcluster", "Subclustering", function(tick) {
        davis_subcluster(rv$dataset$object, input$subcluster_group_by, input$subcluster_groups,
          method = input$subcluster_method, nfeatures = input$subcluster_nfeatures,
          npcs = input$subcluster_npcs, dims = input$subcluster_dims, k = input$subcluster_k,
          resolution = input$subcluster_resolution, algorithm = as.integer(input$subcluster_algorithm),
          progress = function(label) tick(label))
      }, function(z) rv$subcluster <- z,
      fields = c("subcluster_group_by", "subcluster_groups", "subcluster_method", "subcluster_nfeatures",
                 "subcluster_npcs", "subcluster_dims", "subcluster_k", "subcluster_resolution", "subcluster_algorithm"))
    }, error = err)
  })
  # Cell types of the subclusters (the subset object's seurat_clusters are the
  # subclusters, so the Cell Annotation methods apply to it unchanged)
  observeEvent(input$run_subannot, {
    method <- input$subannot_method %||% "singler"
    gpt_key <- NULL
    if (identical(method, "gptcelltype")) {
      # the key is read once and cleared from the page straight away
      gpt_key <- isolate(input$subannot_gpt_api_key) %||% ""
      session$sendCustomMessage("xs-clear-secret", list(id = "subannot_gpt_api_key"))
      updateTextInput(session, "subannot_gpt_api_key", value = "")
      on.exit({ gpt_key <- NULL }, add = TRUE)
    }
    tryCatch({
      z <- rv$subcluster
      if (is.null(z)) stop("Run subclustering first; the subclusters are then annotated here.")
      if (identical(method, "gptcelltype") && !isTRUE(input$subannot_gpt_consent))
        stop("Confirm consent before sending subcluster marker names and context to OpenAI.")
      gpt_tissue <- trimws(input$subannot_gpt_tissue %||% "")
      if (!nzchar(gpt_tissue)) gpt_tissue <- input$gpt_tissue %||% ""
      run_job("subcluster", "Subcluster cell type annotation", function(tick) {
        o <- z$object
        o <- switch(method,
          singler = xs_annotate_singler(o, input$subannot_reference %||% "mouse_rnaseq",
                                        progress = function(frac, label) tick(label, frac)),
          manual = xs_annotate_manual(o, input$subannot_manual, progress = function(frac, label) tick(label, frac)),
          gptcelltype = {
            # markers of the subclusters (S0, S1 ...) are the markers of the
            # subset's own clusters 0, 1 ...
            m <- z$markers
            if (is.null(m) || !nrow(m)) {
              tick("Markers of each subcluster", .12)
              m <- davis_group_markers(o, stats::setNames(as.character(o$seurat_clusters), colnames(o)))
            } else m$cluster <- sub("^S", "", as.character(m$cluster))
            xs_annotate_gptcelltype(o, m, gpt_key, tissue = gpt_tissue,
              species = input$subannot_gpt_species %||% "mouse",
              model = davis_gpt_model_value(input$subannot_gpt_model, input$subannot_gpt_model_other),
              top_n = input$subannot_gpt_top_genes %||% 10L,
              progress = function(frac, label) tick(label, frac))
          },
          { tick("Score the marker signatures", .4); xs_annotate_signatures(o, xs_parse_signatures(input$subannot_signatures)) })
        # SingleR, GPTCelltype and manual labels come back as list(object, table)
        if (is.list(o) && !inherits(o, "Seurat") && !is.null(o$object)) o <- o$object
        labels <- stats::setNames(as.character(o$xs_cell_type), colnames(o))
        z$object$subcluster_cell_type <- factor(labels[colnames(z$object)], levels = unique(labels[order(z$object$subcluster)]))
        tab <- as.data.frame(table(subcluster = z$object$subcluster, cell_type = z$object$subcluster_cell_type),
                             stringsAsFactors = FALSE)
        tab <- tab[tab$Freq > 0, , drop = FALSE]
        names(tab)[3] <- "cells"
        tab$method <- method
        z$cell_types <- tab
        z
      }, function(z) rv$subcluster <- z,
      extra = list(z = z, method = method, gpt_tissue = gpt_tissue),
      secrets = if (identical(method, "gptcelltype")) list(gpt_key = gpt_key) else list(),
      fields = c("subannot_method", "subannot_reference", "subannot_manual", "subannot_signatures",
                 "subannot_gpt_species", "subannot_gpt_tissue", "subannot_gpt_model", "subannot_gpt_model_other",
                 "subannot_gpt_top_genes", "subannot_gpt_consent"))
    }, error = err)
  })
  xs_plot_box_server("subcluster_celltype_umap", function() {
    z <- rv$subcluster; if (is.null(z) || !"subcluster_cell_type" %in% names(z$object[[]])) return(NULL)
    lv <- levels(droplevels(z$object$subcluster_cell_type))
    Seurat::DimPlot(z$object, group.by = "subcluster_cell_type", label = TRUE, repel = TRUE,
                    cols = stats::setNames(davis_palette(length(lv)), lv)) +
      ggplot2::labs(title = paste("Cell types of the subclusters of", paste(z$groups, collapse = ", "))) + davis_theme()
  }, registry, "Subcluster_cell_types_UMAP", "Subclustering")
  xs_plot_box_server("subcluster_celltype_spatial", function() {
    z <- rv$subcluster; if (is.null(z) || !"subcluster_cell_type" %in% names(z$object[[]])) return(NULL)
    co <- davis_sp_coords(z$object)
    davis_sp_map(co, stats::setNames(z$object$subcluster_cell_type, colnames(z$object)),
                 title = "Subcluster cell types on tissue", legend = "Cell type")
  }, registry, "Subcluster_cell_types_spatial", "Subclustering")
  xs_table_box_server("subcluster_celltypes", function() rv$subcluster$cell_types, registry,
                      "Subcluster_cell_types", "Subclustering")
  observeEvent(input$save_subcluster, {
    tryCatch({
      z <- rv$subcluster; req(rv$dataset)
      if (is.null(z)) stop("Run subclustering first.")
      col <- make.names(trimws(input$subcluster_column %||% "xs_subcluster"))
      if (col %in% c("seurat_clusters", "sample", "condition", "xs_cell_type", "orig.ident"))
        stop("Choose a new column name; '", col, "' is used by XeniumFlow.")
      obj <- rv$dataset$object
      base <- as.character(obj[[]][[z$group_col]])
      names(base) <- colnames(obj)
      hit <- intersect(names(z$labels), names(base))
      base[hit] <- z$labels[hit]
      obj[[col]] <- factor(base, levels = unique(c(sort(unique(base[!names(base) %in% hit])), sort(unique(z$labels)))))
      if ("subcluster_cell_type" %in% names(z$object[[]])) {
        md <- obj[[]]
        ct <- if ("xs_cell_type" %in% names(md)) as.character(md$xs_cell_type) else as.character(md[[z$group_col]])
        names(ct) <- colnames(obj)
        sub_ct <- stats::setNames(as.character(z$object$subcluster_cell_type), colnames(z$object))
        ct[intersect(names(sub_ct), names(ct))] <- sub_ct[intersect(names(sub_ct), names(ct))]
        obj[[paste0(col, "_cell_type")]] <- factor(ct)
      }
      rv$dataset$object <- obj
      xs_log(shared, session, sprintf("Subcluster labels saved in metadata column '%s'", col), "DONE")
      showNotification(sprintf("Saved %s subcluster labels in '%s'.", format(length(hit), big.mark = ","), col), type = "message")
    }, error = err)
  })
  output$subcluster_summary <- renderUI({
    z <- rv$subcluster
    if (is.null(z)) return(tags$p("Choose clusters or cell types on the left and run subclustering."))
    tags$p(tags$b(format(ncol(z$object), big.mark = ",")), " cells of ", tags$b(paste(z$groups, collapse = ", ")),
           " (", z$group_col, ") form ", tags$b(nlevels(z$object$subcluster)), " subclusters.")
  })
  xs_plot_box_server("subcluster_umap", function() {
    z <- rv$subcluster; if (is.null(z)) return(NULL)
    lv <- levels(z$object$subcluster)
    Seurat::DimPlot(z$object, group.by = "subcluster", label = TRUE, repel = TRUE,
                    cols = stats::setNames(davis_palette(length(lv)), lv)) +
      ggplot2::labs(title = paste("Subclusters of", paste(z$groups, collapse = ", "))) + davis_theme()
  }, registry, "Subcluster_UMAP", "Subclustering")
  xs_plot_box_server("subcluster_spatial", function() {
    z <- rv$subcluster; obj <- obj_or_null(); if (is.null(z) || is.null(obj)) return(NULL)
    co <- davis_sp_coords(obj)
    lab <- stats::setNames(rep("Other cells", nrow(co)), co$cell)
    s <- as.character(z$object$subcluster); names(s) <- colnames(z$object)
    lab[intersect(names(s), names(lab))] <- s[intersect(names(s), names(lab))]
    lv <- c(levels(z$object$subcluster), "Other cells")
    davis_sp_map(co, factor(lab, levels = lv), title = "Subclusters on tissue", legend = "Subcluster",
                 palette = c(davis_palette(length(lv) - 1L), "#d9d9d9"))
  }, registry, "Subcluster_spatial", "Subclustering")
  xs_plot_box_server("subcluster_dot", function() {
    z <- rv$subcluster; if (is.null(z) || !nrow(z$markers)) return(NULL)
    m <- z$markers[order(z$markers$cluster, -z$markers$avg_log2FC), , drop = FALSE]
    top <- unique(unlist(lapply(split(m$gene, m$cluster), utils::head, 5)))
    Seurat::DotPlot(z$object, features = top, group.by = "subcluster") +
      ggplot2::scale_colour_gradient(low = "#d9d9d9", high = "#d7301f") + davis_theme(11) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1)) +
      ggplot2::labs(x = NULL, y = NULL, title = "Top 5 markers of each subcluster")
  }, registry, "Subcluster_marker_dotplot", "Subclustering", default_width = 12, default_height = 6)
  xs_table_box_server("subcluster_markers", function() { z <- rv$subcluster; if (is.null(z)) NULL else z$markers },
                      registry, "Subcluster_markers", "Subclustering")
  xs_table_box_server("subcluster_abundance", function() {
    z <- rv$subcluster; if (is.null(z)) return(NULL)
    md <- z$object[[]]
    s <- if ("sample" %in% names(md)) md$sample else rep("sample_1", nrow(md))
    x <- as.data.frame.matrix(table(md$subcluster, s))
    data.frame(subcluster = rownames(x), x, total = rowSums(x), check.names = FALSE, row.names = NULL)
  }, registry, "Subcluster_abundance", "Subclustering")

  # ---- Spatial Domains -------------------------------------------------------
  observeEvent(input$run_domains, {
    req(rv$dataset)
    tryCatch({
      run_job("domains", "Spatial domains", function(tick) {
        obj <- rv$dataset$object
        dom <- davis_domains(obj, method = input$domain_method, lambda = input$domain_lambda, k = input$domain_k,
                             npcs = input$domain_npcs, resolution = input$domain_resolution,
                             integrate = isTRUE(input$domain_integrate), n_genes = input$domain_genes,
                             progress = function(label) tick(label))
        tick("Domain markers", .9)
        mk <- data.frame()
        if (nlevels(dom) > 1L) {
          if (length(dom) < ncol(obj)) obj <- subset(obj, cells = names(dom))
          mk <- davis_group_markers(obj, stats::setNames(as.character(dom), names(dom)), max_cells = 500L)
        }
        list(domain = dom, markers = mk)
      }, function(z) {
        obj <- rv$dataset$object
        d <- rep(NA_character_, ncol(obj)); names(d) <- colnames(obj)
        d[names(z$domain)] <- as.character(z$domain)
        obj$xs_domain <- factor(d, levels = levels(z$domain))
        rv$dataset$object <- obj
        rv$domains <- list(markers = z$markers, method = input$domain_method)
      }, fields = c("domain_method", "domain_lambda", "domain_k", "domain_npcs", "domain_resolution",
                    "domain_genes", "domain_integrate"))
    }, error = err)
  })
  output$domain_summary <- renderUI({
    obj <- obj_or_null()
    if (is.null(obj) || !"xs_domain" %in% names(obj[[]])) return(tags$p("Run spatial domains to see results."))
    tags$p(tags$b(nlevels(droplevels(obj$xs_domain))), " spatial domains were found and saved in the metadata column ",
           tags$code("xs_domain"), ".")
  })
  xs_plot_box_server("domain_map", function() {
    obj <- obj_or_null(); if (is.null(obj) || !"xs_domain" %in% names(obj[[]])) return(NULL)
    co <- davis_sp_coords(obj)
    davis_sp_map(co, stats::setNames(obj$xs_domain, colnames(obj)), title = "Spatial domains", legend = "Domain")
  }, registry, "Spatial_domains", "Spatial_Domains")
  xs_plot_box_server("domain_umap", function() {
    obj <- obj_or_null()
    if (is.null(obj) || !"xs_domain" %in% names(obj[[]]) || !"umap" %in% names(obj@reductions)) return(NULL)
    lv <- levels(droplevels(obj$xs_domain))
    Seurat::DimPlot(obj, group.by = "xs_domain", cols = stats::setNames(davis_palette(length(lv)), lv)) +
      ggplot2::labs(title = "Spatial domains on UMAP") + davis_theme()
  }, registry, "Spatial_domains_UMAP", "Spatial_Domains")
  xs_plot_box_server("domain_composition", function() {
    obj <- obj_or_null(); by <- input$domain_composition_by %||% "seurat_clusters"
    if (is.null(obj) || !"xs_domain" %in% names(obj[[]]) || !by %in% names(obj[[]])) return(NULL)
    d <- as.data.frame(table(domain = obj$xs_domain, group = obj[[]][[by]]))
    d <- d[d$Freq > 0, , drop = FALSE]
    lv <- unique(as.character(d$group))
    ggplot2::ggplot(d, ggplot2::aes(domain, Freq, fill = group)) + ggplot2::geom_col(position = "fill") +
      ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
      ggplot2::scale_fill_manual(values = stats::setNames(davis_palette(length(lv)), lv)) +
      ggplot2::labs(x = "Domain", y = "Cells", fill = NULL, title = "Cell composition of each domain") + davis_theme()
  }, registry, "Domain_composition", "Spatial_Domains")
  xs_table_box_server("domain_table", function() {
    obj <- obj_or_null(); if (is.null(obj) || !"xs_domain" %in% names(obj[[]])) return(NULL)
    md <- obj[[]]; s <- if ("sample" %in% names(md)) md$sample else "sample_1"
    x <- as.data.frame.matrix(table(md$xs_domain, s))
    data.frame(domain = rownames(x), x, total = rowSums(x), check.names = FALSE, row.names = NULL)
  }, registry, "Domain_size_per_sample", "Spatial_Domains")
  xs_table_box_server("domain_markers", function() if (is.null(rv$domains)) NULL else rv$domains$markers,
                      registry, "Domain_markers", "Spatial_Domains")

  # ---- Spatial Gradients -----------------------------------------------------
  observeEvent(input$run_gradients, {
    req(rv$dataset)
    tryCatch({
      if (!length(input$gradient_anchors)) stop("Choose the group(s) that define the region.")
      run_job("gradients", "Spatial gradients", function(tick) {
        z <- davis_gradient(rv$dataset$object, input$gradient_group_by, input$gradient_anchors,
                            max_dist = input$gradient_max_dist, n_bins = input$gradient_bins,
                            n_genes = input$gradient_genes, top_n = input$gradient_top,
                            progress = function(label) tick(label))
        z$distance <- NULL; z
      }, function(z) {
        rv$gradient <- z
        updateSelectizeInput(session, "gradient_gene", choices = utils::head(z$table$gene, 200),
                             selected = z$table$gene[1], server = TRUE)
      }, fields = c("gradient_group_by", "gradient_anchors", "gradient_max_dist", "gradient_bins",
                    "gradient_genes", "gradient_top"))
    }, error = err)
  })
  output$gradient_summary <- renderUI({
    z <- rv$gradient
    if (is.null(z)) return(tags$p("Choose the region on the left and run spatial gradients."))
    sig <- sum(z$table$fdr < 0.05, na.rm = TRUE)
    tags$p(tags$b(sig), " of ", nrow(z$table), " genes change with distance to ",
           tags$b(paste(z$anchors, collapse = ", ")), " (", z$group_col, ") at FDR < 0.05.")
  })
  xs_plot_box_server("gradient_profile", function() if (is.null(rv$gradient)) NULL else rv$gradient$profile_plot,
                     registry, "Gradient_profiles", "Spatial_Gradients")
  xs_plot_box_server("gradient_map", function() if (is.null(rv$gradient)) NULL else rv$gradient$map,
                     registry, "Gradient_distance_map", "Spatial_Gradients")
  xs_plot_box_server("gradient_gene_map", function() {
    z <- rv$gradient; obj <- obj_or_null(); g <- input$gradient_gene
    if (is.null(z) || is.null(obj) || is.null(g) || !nzchar(g) || !g %in% rownames(obj)) return(NULL)
    co <- davis_sp_coords(obj)
    e <- davis_sp_expr(obj)[g, co$cell]
    davis_sp_map(co, stats::setNames(as.numeric(e), co$cell), title = g, legend = "Expression")
  }, registry, "Gradient_gene_map", "Spatial_Gradients")
  xs_table_box_server("gradient_table", function() if (is.null(rv$gradient)) NULL else rv$gradient$table,
                      registry, "Gradient_genes", "Spatial_Gradients")

  # ---- Pathway and TF Activity -----------------------------------------------
  observeEvent(input$run_activity, {
    req(rv$dataset)
    tryCatch({
      sets <- NULL
      if (identical(input$activity_type, "hallmark")) {
        cache <- xs_enrichment_load_cache(input$activity_species %||% "human", "hallmark")
        t2g <- cache$term2gene
        sets <- split(as.character(t2g[[2]]), as.character(t2g[[1]]))
        names(sets) <- sub("^HALLMARK_", "", names(sets))
      }
      run_job("activity", "Pathway and TF activity", function(tick) {
        davis_activity(rv$dataset$object, type = input$activity_type, species = input$activity_species,
                       method = input$activity_method, genes_text = input$activity_genes %||% "",
                       gene_sets = sets, max_features = input$activity_max,
                       progress = function(label) tick(label))
      }, function(z) {
        rv$activity <- z
        v <- sort(apply(z$scores, 2, stats::var), decreasing = TRUE)
        updateSelectizeInput(session, "activity_features", choices = colnames(z$scores),
                             selected = utils::head(names(v), 4))
      }, extra = list(sets = sets),
      fields = c("activity_type", "activity_species", "activity_method", "activity_genes", "activity_max"))
    }, error = err)
  })
  activity_groups <- reactive({
    obj <- obj_or_null(); by <- input$activity_group_by %||% "seurat_clusters"
    if (is.null(obj) || !by %in% names(obj[[]])) return(NULL)
    stats::setNames(as.character(obj[[]][[by]]), colnames(obj))
  })
  activity_summary <- reactive({
    z <- rv$activity; g <- activity_groups(); if (is.null(z) || is.null(g)) return(NULL)
    g <- g[rownames(z$scores)]; g[is.na(g)] <- "NA"
    davis_activity_heatmap(z$scores, g, z$label, input$activity_group_by %||% "Group")
  })
  output$activity_summary <- renderUI({
    z <- rv$activity
    if (is.null(z)) return(tags$p("Choose an activity type and run the analysis."))
    tags$p(tags$b(ncol(z$scores)), " activities scored for ", tags$b(format(nrow(z$scores), big.mark = ",")),
           " cells (", z$label, ").")
  })
  xs_plot_box_server("activity_heatmap", function() { s <- activity_summary(); if (is.null(s)) NULL else s$plot },
                     registry, "Activity_heatmap", "Pathway_TF_Activity", default_width = 11, default_height = 7)
  activity_feats <- reactive({
    z <- rv$activity; if (is.null(z)) return(character())
    f <- intersect(input$activity_features, colnames(z$scores))
    if (!length(f)) f <- utils::head(colnames(z$scores), 4)
    f
  })
  xs_plot_box_server("activity_maps", function() {
    z <- rv$activity; obj <- obj_or_null(); f <- activity_feats()
    if (is.null(z) || is.null(obj) || !length(f)) return(NULL)
    co <- davis_sp_coords(obj); co <- co[co$cell %in% rownames(z$scores), , drop = FALSE]
    davis_feature_maps(co, z$scores[, f, drop = FALSE], ncol = min(3L, length(f)), title = z$label)
  }, registry, "Activity_spatial", "Pathway_TF_Activity", default_width = 12, default_height = 8,
  height = function() 380L * ceiling(max(1L, length(activity_feats())) / 3L))
  xs_plot_box_server("activity_umap", function() {
    z <- rv$activity; obj <- obj_or_null(); f <- activity_feats()
    if (is.null(z) || is.null(obj) || !length(f) || !"umap" %in% names(obj@reductions)) return(NULL)
    e <- Seurat::Embeddings(obj, "umap")[rownames(z$scores), 1:2, drop = FALSE]
    co <- data.frame(cell = rownames(e), x = e[, 1], y = -e[, 2], sample = "UMAP", row.names = rownames(e))
    davis_feature_maps(co, z$scores[, f, drop = FALSE], ncol = min(3L, length(f)), title = paste(z$label, "on UMAP"))
  }, registry, "Activity_UMAP", "Pathway_TF_Activity", default_width = 12, default_height = 8,
  height = function() 380L * ceiling(max(1L, length(activity_feats())) / 3L))
  xs_table_box_server("activity_table", function() { s <- activity_summary(); if (is.null(s)) NULL else s$table },
                      registry, "Activity_mean_per_group", "Pathway_TF_Activity")

  # ---- Spatial Statistics: Geary's C and Ripley's L --------------------------
  # Geary's C runs from the Spatial autocorrelation box (Method = Geary's C);
  # its figure and table are in the ZIP whenever it was run
  registry$plots[["Geary_top_genes"]] <- list(key = "Geary_top_genes", page = "Spatial_Statistics",
    fun = function() xs_autocorr_plot(rv$geary, "geary", "bar"), width = 9, height = 8)
  registry$tables[["Geary_C"]] <- list(key = "Geary_C", page = "Spatial_Statistics", fun = function() rv$geary)
  observeEvent(input$run_ripley, {
    req(rv$dataset)
    tryCatch(run_job("ripley", "Ripley's L", function(tick) {
      tick("Besag's L function per group and section", .2)
      davis_ripley(rv$dataset$object, input$ripley_group, n_sim = input$ripley_sim, max_cells = input$ripley_max_cells)
    }, function(z) rv$ripley <- z, fields = c("ripley_group", "ripley_sim", "ripley_max_cells")), error = err)
  })
  xs_plot_box_server("ripley_plot", function() if (is.null(rv$ripley)) NULL else davis_ripley_plot(rv$ripley),
                     registry, "Ripley_L", "Spatial_Statistics", default_width = 11, default_height = 7)
  xs_table_box_server("ripley_table", function() rv$ripley, registry, "Ripley_L", "Spatial_Statistics")

  # ---- Cell-Cell Communication: spatial ligand-receptor screen ---------------
  observeEvent(input$run_lrscreen, {
    req(rv$dataset)
    tryCatch({
      pairs <- NULL
      if (identical(input$lrs_source, "custom")) {
        f <- input$lrs_pairs_file
        if (is.null(f)) stop("Upload a CSV with ligand and receptor columns first.")
        pairs <- utils::read.csv(f$datapath, stringsAsFactors = FALSE, check.names = FALSE)
      }
      run_job("lrscreen", "Spatial ligand-receptor screen", function(tick)
        davis_lr_screen(rv$dataset$object, input$lrs_group, source = input$lrs_source, species = input$lrs_organism,
                        category = input$lrs_category %||% "All protein interactions", pairs = pairs,
                        k = input$lrs_k, min_cells = input$lrs_min_cells,
                        progress = function(frac, label) tick(label, frac)),
        function(z) {
          rv$lrscreen <- z
          updateSelectInput(session, "lrs_pathway", choices = c("All" = "All", sort(unique(as.character(z$pathway)))), selected = "All")
        }, extra = list(pairs = pairs),
        fields = c("lrs_group", "lrs_source", "lrs_category", "lrs_organism", "lrs_k", "lrs_min_cells"))
    }, error = err)
  })
  xs_plot_box_server("lrs_plot", function() if (is.null(rv$lrscreen)) NULL else
    davis_lr_plot(rv$lrscreen, input$lrs_style %||% "bubble", pathway = input$lrs_pathway), registry, "LR_screen", "Cell_Cell_Communication",
    default_width = 11, default_height = 8)
  xs_table_box_server("lrs_table", function() {
    z <- rv$lrscreen; if (is.null(z)) return(NULL)
    z[] <- lapply(z, function(v) if (is.numeric(v)) signif(v, 4) else v); z
  }, registry, "LR_screen_scores", "Cell_Cell_Communication")
  xs_table_box_server("lrs_coverage", function() if (is.null(rv$lrscreen)) NULL else attr(rv$lrscreen, "coverage"),
                      registry, "LR_screen_pair_coverage", "Cell_Cell_Communication")

  # ---- Bulk Downloads: per-cell data -----------------------------------------
  observeEvent(input$prepare_percell, {
    req(rv$dataset)
    tryCatch({
      fmts <- input$percell_formats
      if (!length(fmts)) stop("Choose at least one per-cell format.")
      if ("h5ad" %in% fmts && !requireNamespace("hdf5r", quietly = TRUE))
        stop("AnnData export needs the 'hdf5r' package; restart XeniumFlow to install it, or choose 10x / cell table.")
      if (!is.null(rv$percell_file)) unlink(rv$percell_file)
      rv$percell_file <- NULL; shinyjs::hide("download_percell")
      out <- tempfile("XeniumFlow_percell_", tmpdir = session_dir, fileext = ".zip")
      run_job("percell", "Per-cell data export", function(tick) {
        dir <- tempfile("percell_"); on.exit(unlink(dir, recursive = TRUE), add = TRUE)
        files <- davis_export_percell(rv$dataset$object, dir, fmts, app = "XeniumFlow",
                                      progress = function(frac, label) tick(label, frac))
        tick("Compress", .97)
        zip::zipr(out, files = list.files(dir, recursive = TRUE), root = dir, mode = "mirror")
        out
      }, function(path) {
        rv$percell_file <- path; shinyjs::show("download_percell"); shinyjs::click("download_percell")
      }, extra = list(fmts = fmts, out = out), fields = "percell_formats", background = FALSE)
    }, error = err)
  })
  output$download_percell <- xs_download_handler(
    filename = function() paste0("XeniumFlow_per-cell_", format(Sys.Date(), "%Y%m%d"), ".zip"),
    content = function(file) {
      req(rv$percell_file, file.exists(rv$percell_file))
      if (!file.copy(rv$percell_file, file, overwrite = TRUE)) stop("Could not copy the per-cell export.")
    })
  outputOptions(output, "download_percell", suspendWhenHidden = FALSE)
  invisible(TRUE)
}

XS_EXAMPLE_ZIP_SETS <- list(
  condition_example = list(folder = ".", samples = NULL,
    label = "Built-in example: mock vs SspA/HDM-treated mouse skin (GEO GSE310658)",
    note = paste("62,074 cells: every deposited segmented cell of both samples (Mock 15,932; SspA_HDM 46,142), including zero-count cells until QC.",
                 "One sample per condition: condition comparisons are exploratory. DAPI morphology previews, cell polygons and capped molecule previews.")),
  image_example = list(folder = ".", samples = "Mock",
    label = "Built-in example: mock-treated mouse skin with DAPI (GEO GSM9305563)",
    note = "Mock sample of GEO GSE310658 (15,932 cells) with its DAPI morphology preview, cell polygons and a capped molecule preview."))

# ---------------------------------------------------------------------------
# Built-in examples = the upload example
# ---------------------------------------------------------------------------
# The built-in examples read the sample ZIPs and sample_manifest.csv in the
# app's dist folder (the same files as SpatioProfiler_upload_examples/XeniumFlow), exactly
# as an upload in "One ZIP per sample" mode, so the built-in example and the
# upload example give the same dataset. XS_DAVIS_EXAMPLE_ZIP_DIR sets another folder.
xs_example_zip_dir <- function() {
  d <- Sys.getenv("XS_DAVIS_EXAMPLE_ZIP_DIR", "")
  if (nzchar(d)) d else file.path(XS_APP_DIR, "dist")
}

# list(zips = named ZIP paths, mapping = manifest rows, label, note)
xs_example_zip_set <- function(source = "condition_example", dir = xs_example_zip_dir()) {
  set <- XS_EXAMPLE_ZIP_SETS[[source %||% "condition_example"]]
  if (is.null(set)) stop("Unknown built-in example: ", source)
  d <- if (identical(set$folder, ".")) dir else file.path(dir, set$folder)
  man_file <- file.path(d, "sample_manifest.csv")
  if (!file.exists(man_file))
    stop("The built-in example reads the sample ZIPs and sample_manifest.csv of the upload example from ",
         d, ", but sample_manifest.csv is not there. Copy the files of SpatioProfiler_upload_examples/XeniumFlow into it.")
  man <- utils::read.csv(man_file, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
  man[is.na(man)] <- ""
  if (!"sample" %in% names(man)) stop("sample_manifest.csv in ", d, " needs a sample column.")
  if (length(set$samples)) man <- man[match(set$samples, man$sample), , drop = FALSE]
  if (!nrow(man) || anyNA(man$sample)) stop("sample_manifest.csv in ", d, " does not list the example samples.")
  rownames(man) <- NULL
  zips <- file.path(d, paste0(man$sample, ".zip"))
  missing <- !file.exists(zips)
  if (any(missing))
    stop("Built-in example file(s) missing in ", d, ": ", paste(basename(zips[missing]), collapse = ", "))
  list(zips = stats::setNames(zips, basename(zips)), mapping = man, dir = d,
       label = set$label, note = set$note %||% "")
}

# Data Upload: which files the selected built-in example reads
xs_example_zip_status <- function(source = "condition_example") {
  set <- XS_EXAMPLE_ZIP_SETS[[source %||% "condition_example"]]
  if (is.null(set)) return("")
  x <- tryCatch(xs_example_zip_set(source), error = function(e) e)
  if (inherits(x, "error")) return(conditionMessage(x))
  where <- if (identical(set$folder, ".")) "dist" else paste0("dist/", set$folder)
  paste0("Reads ", paste(names(x$zips), collapse = " and "), " with sample_manifest.csv from the app's ", where,
    " folder: the same files as the upload example, loaded exactly as an upload with 'One ZIP per sample'.")
}
