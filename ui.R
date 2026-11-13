# XeniumFlow user interface -------------------------------------------------------
# Dashboard layout in the style of VisiumFlow and GeomxFlow: a left sidebar
# menu built from XS_TAB_MAP (R/dashboard.R), one page per analysis step with
# the settings (blue) on the left and the figures (orange) and tables (green)
# on the right. Every figure and table box has a show / hide button, "Download
# plot" or "Download as csv". Styles: www/xsdavis.css; browser code:
# www/xsdavis.js.

dashboardPage(
  skin = "black",
  title = "XeniumFlow",
  dashboardHeader(
    title = "XeniumFlow", titleWidth = 290,
    tags$li(class = "dropdown",
            tags$a(href = "https://www.gudalab-rtools.net", target = "_blank",
                   rel = "noopener noreferrer", icon("globe"), " Gudalab-Rtools"))
  ),
  dashboardSidebar(width = 290, davis_lock_menu(xs_sidebar_menu("tabs"), names(XS_TAB_NEEDS)), davis_lock_ui()),
  dashboardBody(
    useShinyjs(),
    tags$head(
      # versioned links: a browser always loads the current script and styles
      tags$link(rel = "stylesheet", type = "text/css", href = davis_asset("xsdavis.css")),
      tags$script(src = davis_asset("xsdavis.js")),
      # closes the session after 24 hours without activity, with a message
      davis_idle_timeout_ui(24)
    ),
    tabItems(
      xs_home_ui(),

      # ---- Xenium Analysis ---------------------------------------------------
      xs_analysis_page("data", stages = "load", settings_width = 4L,
        settings = xs_settings_box("Choose data source",
          radioButtons("data_source", NULL,
                       choices = c("Built-in control vs treatment (GEO)" = "condition_example",
                                   "Built-in mock sample with real DAPI" = "image_example",
                                   "Upload Xenium files" = "upload",
                                   "Resume saved XeniumFlow RDS" = "rds"),
                       selected = "condition_example"),
          conditionalPanel("input.data_source == 'condition_example' || input.data_source == 'image_example'",
            uiOutput("example_data_status")),
          conditionalPanel("input.data_source == 'upload'",
            radioButtons("upload_mode", "How are the files packed?",
              c("One ZIP per sample" = "zip", "Separate files (upload boxes)" = "files"), "zip"),
            conditionalPanel("input.upload_mode == 'zip'",
              fileInput("sample_zip_files", "Sample ZIP files (one per sample; select them all)",
                        multiple = TRUE, accept = ".zip"),
              xs_help("Each ZIP holds one sample and is named after it (for example Normal.zip and HCC.zip): the count table and the cell metadata, and when available the image, the micron-to-pixel transform, the cell boundaries and the transcripts. Files are recognized by their names: counts / exprMat / cell_by_gene / cell_feature_matrix (or the only other table), metadata / cells, .jpg / .png / .tif, transform / micron_to, boundaries / polygons, transcripts.")),
            conditionalPanel("input.upload_mode != 'zip'",
            fileInput("counts_file", "cell_feature_matrix.h5 or cell-by-gene CSV",
                      multiple = TRUE, accept = c(".h5", ".csv", ".gz")),
            fileInput("metadata_file", "cells.csv.gz / cells.parquet (matching order)",
                      multiple = TRUE, accept = c(".csv", ".gz", ".parquet"))),
            fileInput("sample_manifest_file", "Sample manifest CSV (optional for multiple pairs)",
                      accept = ".csv"),
            selectInput("upload_species", "Default organism",
                        choices = c("Mouse" = "mouse", "Human" = "human"),
                        selected = "mouse"),
            xs_help("After choosing the sample ZIPs (or the count and metadata files), assign each sample's condition in the Uploaded samples box on the right (or upload a manifest CSV here)."),
            conditionalPanel("input.upload_mode != 'zip'",
            fileInput("image_files", "Spatial mosaics (TIFF/PNG/JPG; optional)",
                      multiple = TRUE, accept = c(".tif", ".tiff", ".png", ".jpg", ".jpeg")),
            fileInput("transform_file", "micron_to_mosaic_pixel_transform.csv (optional)",
                      multiple = TRUE, accept = c(".csv", ".txt")),
            fileInput("boundary_file", "Cell boundaries (Parquet or vertex CSV; optional)",
                      multiple = TRUE, accept = c(".parquet", ".csv", ".gz")),
            fileInput("molecule_file", "transcripts.csv.gz / transcripts.parquet (optional)",
                      multiple = TRUE, accept = c(".csv", ".gz", ".parquet")),
            xs_help("Image, transform, boundary and transcript files are optional. With several samples, start each file name with its sample name (for example <sample>_morphology.jpg, <sample>_boundaries.csv); each file is read with the sample it names.")),
            numericInput("image_pixel_size", "Microns per pixel (native Xenium: 0.2125)", 0.2125, 0.0001, 1000),
            numericInput("max_molecules", "Maximum molecules to read", 250000,
                         10000, 2000000, 10000)
          ),
          conditionalPanel("input.data_source == 'rds'",
            fileInput("rds_upload", "Saved XeniumFlow Seurat object (.rds)", accept = ".rds"),
            xs_help("Only load trusted RDS files. All saved cells, reductions and labels are retained. Matching built-in microscopy layers are attached only after cell IDs and coordinates agree.")),
          xs_run_button("load_data", "Load dataset", "folder-open"),
          xs_help("The built-in examples load the upload example files in the dist folder (Mock.zip, SspA_HDM.zip, sample_manifest.csv) exactly like an upload, so both give the same data. GSE310658: all 62,074 deposited segmented cells (15,932 mock/PBS and 46,142 SspA/HDM-treated mouse skin), including zero-count cells until you apply QC. Includes full-section DAPI previews and all cell polygons. Raw counts use all assigned Q20 gene transcripts; only the molecule overlay is a display preview. One sample per condition: exploratory comparisons only.")
        ),
        results = tagList(
          conditionalPanel("input.data_source == 'upload'",
            xs_settings_box("Uploaded samples: assign conditions",
              xs_help("One row per uploaded count / metadata file pair, in upload order. Click a cell, type the value and press Enter (Enter moves down, Tab to the right, Esc cancels): condition (e.g. Control, Treatment) is required; batch and donor are optional (donor pairs samples from the same individual). Sample names can be changed too; file names (grey) cannot. A column copied from a spreadsheet can be pasted into a cell. Then click Load dataset. Use independent biological replicate IDs."),
              div(class = "davis-sheet", DTOutput("sample_map_editor")),
              tags$br(),
              downloadButton("download_manifest_template", "Download this mapping as a manifest CSV",
                             class = "btn-default btn-sm"))),
          xs_info_box("Dataset status",
            uiOutput("dataset_status"),
            tableOutput("dataset_summary")),
          xs_settings_box("Samples and experimental groups", collapsible = TRUE,
            xs_help("Click a condition, batch or donor cell, type the new value and press Enter (Enter moves down, Tab to the right, Esc cancels), then click Apply sample groups. Sample IDs (grey) stay unchanged. Changing groups clears group-dependent results; it does not remove cells."),
            div(class = "davis-sheet", DTOutput("loaded_map_editor")),
            tags$br(),
            xs_secondary_button("apply_sample_groups", "Apply sample groups", "check")),
          xs_table_box_ui("data_provenance", "Input provenance"),
          xs_table_box_ui("sample_mapping_table", "Applied sample groups (read-only copy for download)")
        )
      ),

      xs_analysis_page("qc", stages = "qc", settings_width = 4L,
        settings = xs_settings_box("QC thresholds",
          numericInput("qc_min_counts", "Minimum transcripts/cell", 10, 0, 1e7),
          numericInput("qc_min_features", "Minimum genes/cell", 3, 0, 10000),
          numericInput("qc_max_counts", "Maximum transcripts/cell", 1000000, 1, 1e9),
          numericInput("qc_max_features", "Maximum genes/cell", 10000, 1, 100000),
          numericInput("qc_max_mito", "Maximum mitochondrial %", 100, 0, 100),
          fluidRow(
            column(6, numericInput("qc_min_volume", "Min cell area (µm²)", 0, 0, 1e9)),
            column(6, numericInput("qc_max_volume", "Max cell area (µm²)", 1e9, 1, 1e12))
          ),
          sliderInput("qc_max_negative", "Maximum negative-control %", 0, 100, 100, 1),
          xs_help("Review distributions before applying thresholds. Mitochondrial % is unavailable when the targeted panel has no mitochondrial genes. Droplet doublet and ambient-RNA methods are not applied automatically to segmented Xenium cells."),
          xs_run_button("run_qc", "Apply QC", "filter")
        ),
        results = tagList(
          xs_info_box("Quality control",
            tags$p("Load a dataset on the Data Upload page first. Review the QC distributions and the spatial QC map, set the thresholds and click Apply QC. The inclusion audit lists every cell that is kept or excluded; raw data are never deleted, so QC can be changed and applied again."),
            uiOutput("qc_dataset_note")),
          xs_plot_box_ui("qc_violin", "Seurat-style QC violins",
            controls = checkboxInput("qc_violin_points", "Show cell dots on QC violins", FALSE)),
          xs_plot_box_ui("qc_hist", "Transcript-count distribution"),
          xs_plot_box_ui("qc_scatter", "QC relationships"),
          xs_plot_box_ui("qc_spatial", "Spatial QC and image-intensity map", 620,
            controls = tagList(
              selectInput("qc_spatial_metric", "Spatial QC / image metric", choices = character()),
              xs_help("Each sample is a separate, labeled tissue panel. The built-in Mock control and SspA/HDM treatment have different DAPI images; they are not regions of one shared image."))),
          xs_table_box_ui("qc_table", "Per-cell QC metrics"),
          xs_table_box_ui("qc_audit", "QC inclusion and exclusion audit")
        )
      ),

      xs_analysis_page("preprocess",
        settings = xs_settings_box("Normalization settings",
          selectInput("norm_method", "Normalization",
                      c("LogNormalize", "SCTransform"), "LogNormalize"),
          numericInput("n_variable", "Variable features", 2000, 20, 10000, 20),
          numericInput("n_pcs", "Principal components", 30, 2, 100, 1),
          checkboxInput("scale_all", "Scale all targeted genes", TRUE),
          selectInput("norm_integration", "Integrate samples (batch correction)",
                      c("None" = "none", "Harmony" = "harmony", "Seurat CCA" = "cca", "Seurat RPCA" = "rpca"), "none"),
          conditionalPanel("input.norm_integration != 'none'",
            selectInput("norm_batch", "Batch column", c("Sample" = "sample")),
            xs_help("Harmony works with LogNormalize and SCTransform; CCA and RPCA (Seurat IntegrateLayers) with LogNormalize. Clustering, UMAP and the downstream pages then use the integrated reduction.")),
          xs_run_button("run_preprocess", "Run normalization + PCA", "gears")
        ),
        results = tagList(
          xs_info_box("Method note",
            tags$p("Xenium panels are targeted. Scaling can include all panel genes; PCA uses nonconstant selected variable genes. LogNormalize uses normalized-expression variance when fewer than 20 genes are expressed or VST fitting fails. SCTransform uses the Seurat-vignette clip range (-10, 10) and requires at least 20 expressed genes."),
            verbatimTextOutput("preprocess_summary")),
          xs_plot_box_ui("pca_scatter", "PCA scatter plot",
            controls = selectInput("pca_group", "PCA color by",
              c("Sample" = "sample", "Condition" = "condition", "Seurat cluster" = "seurat_clusters"))),
          xs_plot_box_ui("pca_elbow", "PCA elbow plot"),
          xs_plot_box_ui("pca_loadings", "Top PCA loadings")
        )
      ),

      xs_analysis_page("cluster",
        settings = tagList(
          xs_settings_box("Clustering settings",
            numericInput("cluster_dims", "PC dimensions", 20, 2, 100),
            numericInput("cluster_k", "Nearest neighbors", 20, 5, 100),
            numericInput("cluster_resolution", "Resolution", 0.3, 0.05, 3, 0.05),
            selectInput("cluster_algorithm", "Clustering algorithm", XS_CLUSTER_ALGORITHMS, "1"),
            sliderInput("umap_min_dist", "UMAP minimum distance", 0.01, 0.99, 0.3),
            checkboxInput("cluster_sketch", "Sketch clustering for very large data", FALSE),
            conditionalPanel("input.cluster_sketch",
              numericInput("cluster_sketch_cells", "Cells in the sketch", 50000, 1000, 1000000, 1000),
              xs_help("Seurat v5 sketch workflow: clusters and UMAP are learned on a leverage-score sample of cells and projected to every cell. Use for several hundred thousand cells (Xenium 5K).")),
            xs_run_button("run_cluster", "Run neighbors + clusters + UMAP", "play")
          ),
          xs_settings_box("Display", collapsible = TRUE,
            selectInput("cluster_group_by", "Color / group by",
                        choices = c("Seurat cluster" = "seurat_clusters")),
            selectInput("cluster_split_by", "Split panels by", choices = c("None" = "")),
            checkboxInput("cluster_labels", "Show cluster numbers", TRUE)
          )
        ),
        results = tagList(
          xs_info_box("Result", uiOutput("cluster_summary")),
          xs_plot_box_ui("umap_clusters", "Grouped and split UMAP"),
          xs_plot_box_ui("spatial_clusters", "Grouped spatial cells"),
          xs_table_box_ui("cluster_table", "Group abundance")
        )
      ),

      xs_doublets_page(),

      xs_analysis_page("markers",
        settings = xs_settings_box("Marker settings",
          selectInput("markers_group_by", "Find markers for",
                      choices = c("Seurat clusters" = "seurat_clusters")),
          xs_help("Annotated cell types can be chosen after Cell Annotation."),
          selectInput("markers_test", "Test", XS_MARKER_TESTS, "wilcox"),
          checkboxInput("markers_positive", "Positive markers only", TRUE),
          sliderInput("markers_min_pct", "Minimum fraction expressing", 0, 1, 0.1, 0.05),
          numericInput("markers_logfc", "Minimum log2 fold-change", 0.25, 0, 5, 0.05),
          numericInput("markers_max_cells", "Max cells/cluster (0 = all cells)", 0, 0, 1000000, 100),
          xs_run_button("run_markers", "Find markers", "magnifying-glass-chart")
        ),
        results = tagList(
          xs_info_box("Interpretation", uiOutput("marker_summary")),
          xs_plot_box_ui("marker_volcano", "Marker volcano",
            controls = selectInput("marker_cluster", "Cluster / cell type for volcano", choices = character())),
          xs_plot_box_ui("marker_heatmap", "Top marker heatmap"),
          xs_table_box_ui("marker_table", "All marker results")
        )
      ),

      xs_analysis_page("geneplots", stages = "geneplot", settings_width = 4L,
        settings = xs_settings_box("Cluster based plots",
          selectInput("gene_group_by", "Group cells by (group.by)", choices = character()),
          selectizeInput("gene_clusters", "Select one or multiple cluster(s) for plotting",
                         choices = character(), multiple = TRUE,
                         options = list(placeholder = "All clusters", plugins = list("remove_button"))),
          selectInput("gene_n_features", "No. of features to display",
            choices = c(stats::setNames(as.character(1:10),
                          c("Top 1 marker gene per cluster", paste("Top", 2:10, "marker genes per cluster"))),
                        "List of gene names" = "gene_name_list"),
            selected = "3"),
          conditionalPanel("input.gene_n_features == 'gene_name_list' || input.gene_plot_type == 'volcano'",
            textAreaInput("gene_list_text", "Enter your genes for plotting (separated by commas, spaces or new lines)",
                          rows = 6, placeholder = "Krt14, Krt10, Cd3e, Ptprc")),
          selectInput("gene_plot_type", "Plot type",
            choices = c("Dot plot" = "dot", "Violin plot" = "violin", "Ridge plot" = "ridge",
                        "Feature plot (UMAP)" = "feature", "Spatial plot (tissue)" = "spatial",
                        "Volcano plot (two groups)" = "volcano"), selected = "dot"),
          conditionalPanel("input.gene_plot_type != 'ridge' && input.gene_plot_type != 'volcano' && input.gene_plot_type != 'spatial'",
            selectInput("gene_split_by", "Split by (split.by)",
                        choices = c("None" = "", "Condition" = "condition", "Sample" = "sample"))),
          conditionalPanel("input.gene_plot_type == 'violin'",
            checkboxInput("gene_violin_points", "Show cell dots", FALSE)),
          conditionalPanel("input.gene_plot_type == 'volcano'",
            selectInput("gene_ident_1", "Numerator level", choices = character()),
            selectInput("gene_ident_2", "Reference level", choices = character()),
            xs_help("A fresh one-versus-one Wilcoxon comparison is calculated between the two selected levels. Genes entered above are highlighted.")),
          xs_help("Top marker genes are taken from Markers and DE when markers were found for the same grouping (or from Cell Annotation > Markers by annotated cell type); otherwise they are calculated when you click Generate plots. Annotated cell types appear after Cell Annotation. Plots show at most 200 genes (dot), 24 (violin, ridge, feature) or 12 (spatial)."),
          xs_run_button("run_gene_plot", "Generate plots", "chart-area")
        ),
        results = tagList(
          xs_info_box("Interpretation",
            tags$p("Dot, violin, ridge, feature and spatial plots use normalized expression of the cells in the selected clusters. Grouping can use Seurat clusters, annotated cell types, condition or sample."),
            tags$p("Feature and spatial plots keep one expression scale per gene. Volcano results are exploratory cell-level tests; biological replication should be assessed in Condition Comparison."),
            uiOutput("gene_plot_summary")),
          xs_plot_box_ui("gene_expression_plot", "Cluster based gene plot", height = "auto"),
          xs_table_box_ui("gene_expression_table", "Percentage of cells expressing the selected genes"),
          xs_table_box_ui("gene_selected_genes", "Genes used for the plot"),
          xs_table_box_ui("gene_de_table", "Two-level differential-expression results")
        )
      ),

      xs_analysis_page("condition",
        settings = xs_settings_box("Comparison design",
          selectInput("condition_column", "Condition column", choices = character()),
          selectInput("condition_1", "Numerator / treatment", choices = character()),
          selectInput("condition_2", "Reference / control", choices = character()),
          selectInput("condition_identity", "Restrict to cells of",
                      choices = c("Seurat clusters" = "seurat_clusters")),
          selectInput("condition_cluster", "Within cluster / cell type", choices = "All cells"),
          selectInput("condition_method", "Inference method",
                      c("Exploratory cell-level Wilcoxon" = "cell",
                        "Replicated pseudobulk (edgeR)" = "pseudobulk")),
          selectInput("condition_sample_col", "Biological replicate ID", choices = character()),
          conditionalPanel("input.condition_method == 'pseudobulk'",
            selectInput("condition_block_col", "Optional batch or paired-donor adjustment",
                        choices = c("None" = "")),
            numericInput("condition_min_cells", "Minimum cells per replicate", 20, 1, 10000),
            xs_help("Use at least two independent replicates per group; three or more are recommended. Paired studies need distinct sample IDs and donor as the adjustment column. TMM assumes most measured genes are not changing systematically.")),
          conditionalPanel("input.condition_method == 'cell'",
            sliderInput("condition_min_pct", "Minimum fraction expressing", 0, 1, 0.1, 0.05),
            numericInput("condition_logfc", "Minimum log2 fold-change", 0.1, 0, 5, 0.05)),
          xs_run_button("run_condition", "Run condition DE", "scale-balanced")
        ),
        results = tagList(
          xs_info_box("Design diagnostics", uiOutput("condition_design"),
            tags$div(class = "callout callout-warning",
              tags$b("Inference note: "),
              "Cell-level tests do not replace sample-level biological replication. The built-in GEO demonstration has one public sample per condition and is intentionally labeled exploratory.")),
          xs_plot_box_ui("condition_volcano", "Condition DE volcano"),
          xs_plot_box_ui("condition_spatial", "Conditions in spatial coordinates"),
          xs_table_box_ui("condition_table", "Condition differential expression"),
          xs_table_box_ui("condition_counts", "Cells by sample and condition"),
          # Shown only when each compared condition has >= 2 biological replicates
          conditionalPanel("output.condition_replicated",
            xs_plot_box_ui("pseudobulk_pca", "Biological replicate expression profiles"),
            xs_table_box_ui("pseudobulk_samples", "Pseudobulk replicate diagnostics"),
            xs_table_box_ui("pseudobulk_counts", "Raw counts summed by replicate"),
            xs_table_box_ui("pseudobulk_design", "Fitted sample design"),
            xs_table_box_ui("pseudobulk_settings", "Pseudobulk analysis settings"))
        )
      ),

      xs_subcluster_page(),

      xs_analysis_page("annotation",
        settings = tagList(
          xs_settings_box("Annotation method",
            selectInput("annotation_method", "Method",
              choices = c("SingleR reference annotation" = "singler",
                          "GPTCelltype (OpenAI API)" = "gptcelltype",
                          "Custom marker signatures (offline)" = "signature",
                          "Manual cluster labels" = "manual"),
              selected = "singler"),
            conditionalPanel("input.annotation_method == 'singler'",
              selectInput("annotation_species", "Species",
                          choices = c("Mouse" = "mouse", "Human" = "human"),
                          selected = "mouse"),
              selectInput("singler_reference", "SingleR reference",
                          choices = c("Mouse RNA-seq" = "mouse_rnaseq"),
                          selected = "mouse_rnaseq"),
              xs_help("SingleR transfers curated celldex labels to Seurat clusters. Reference files are downloaded once by celldex and then remain available from its local cache.")),
            conditionalPanel("input.annotation_method == 'gptcelltype'",
              selectInput("gpt_species", "Species",
                          choices = c("Mouse" = "mouse", "Human" = "human"),
                          selected = "mouse"),
              textInput("gpt_tissue", "Tissue / biological context", "skin"),
              davis_gpt_model_input("gpt_model", "OpenAI model"),
              numericInput("gpt_top_genes", "Top marker genes per cluster", 10, 3, 30, 1),
              htmltools::tagQuery(passwordInput("gpt_api_key", "OpenAI API key", value = ""))$
                find("input")$addAttrs(autocomplete = "off", autocapitalize = "none",
                                      spellcheck = "false")$allTags(),
              checkboxInput("gpt_consent",
                "I consent to send cluster marker gene names and tissue/species context to OpenAI.",
                FALSE),
              tags$div(class = "callout callout-info",
                tags$b("API-key privacy: "),
                "The key is kept only in this active R session, is never written to disk, logs, the Seurat object, or downloads, and is cleared immediately after the request. It is transmitted over HTTPS only to OpenAI for authentication. Count matrices, metadata, coordinates, and images are not sent; only marker names and the entered biological context are sent.")),
            conditionalPanel("input.annotation_method == 'signature'",
              tags$p("One cell type per line: Cell type: GENE1, GENE2, GENE3"),
              textAreaInput("signature_text", NULL, rows = 10,
                value = paste(
                  "Epithelial candidate: Krt13, Krt16, Krt19, Col17a1",
                  "T cell candidate: Cd3d",
                  "Endothelial candidate: Vwf",
                  "Granulocyte candidate: Csf3r", sep = "\n"))),
            conditionalPanel("input.annotation_method == 'manual'",
              tags$p("One Seurat cluster per line: cluster: label"),
              textAreaInput("manual_label_text", NULL, rows = 10,
                            placeholder = "0: Keratinocyte\n1: Fibroblast\n2: Myeloid")),
            xs_run_button("run_annotation", "Annotate cell types", "tags")
          ),
          xs_settings_box("Markers by annotated cell type", collapsible = TRUE,
            numericInput("annotation_marker_pct", "Minimum expressing fraction", .1, 0, 1, .05),
            numericInput("annotation_marker_logfc", "Minimum log2 fold-change", .25, 0, 5, .05),
            numericInput("annotation_marker_top", "Top genes per cell type for heatmap", 5, 1, 20),
            xs_secondary_button("run_annotation_markers", "Find cell-type markers (all cells)", "magnifying-glass-chart")
          ),
          xs_settings_box("Annotated plot display", collapsible = TRUE,
            checkboxInput("annotation_labels", "Show cell-type labels", TRUE),
            selectInput("annotation_split", "Split annotated plots by",
              c("None" = "", "Condition" = "condition", "Sample" = "sample")),
            xs_help("Spatial sections remain separate even when no split is selected; unrelated tissue coordinates are never overlaid.")
          )
        ),
        results = tagList(
          xs_info_box("Annotation notes",
            tags$p("SingleR is the default and assigns reference labels at the Seurat-cluster level. GPTCelltype uses positive cluster markers and requires internet access. Custom signatures and manual labels remain fully local and offline."),
            tags$p("Automatic labels are predictions, especially for targeted panels. Review marker support and low-confidence or Unassigned clusters before downstream niche or communication analysis."),
            uiOutput("annotation_summary")),
          xs_plot_box_ui("annotation_umap", "Annotated UMAP"),
          xs_plot_box_ui("annotation_spatial", "Annotated spatial map"),
          xs_plot_box_ui("annotation_heatmap", "Annotated cell-type marker heatmap", 650),
          xs_table_box_ui("annotation_markers", "Markers by annotated cell type"),
          xs_table_box_ui("annotation_details", "Cluster annotation diagnostics"),
          xs_table_box_ui("annotation_table", "Cell-type abundance")
        )
      ),

      # ---- Spatial Analysis --------------------------------------------------
      xs_analysis_page("spatial",
        settings = tagList(
          xs_settings_box("Layers",
            selectInput("spatial_channel", "Image channel", choices = character()),
            selectInput("spatial_group", "Color cells by", choices = character()),
            selectizeInput("spatial_feature", "Or color by gene", choices = character(),
                           options = list(placeholder = "Select a gene")),
            selectizeInput("molecule_genes", "Molecule overlay genes", choices = character(),
                           multiple = TRUE, options = list(maxItems = 5)),
            checkboxInput("show_image", "Show spatial image", TRUE),
            checkboxInput("show_boundaries", "Show cell segmentation polygons", TRUE),
            sliderInput("image_opacity", "Image opacity", 0, 1, 0.7, 0.05),
            sliderInput("spatial_point_size", "Centroid size", 0.1, 4, 0.8, 0.1),
            checkboxInput("spatial_dark", "Dark spatial canvas (optional)", FALSE),
            checkboxInput("spatial_labels", "Show group / cluster labels", TRUE),
            xs_run_button("render_spatial", "Render spatial view", "image")
          ),
          xs_settings_box("Crop / ROI (microns)", collapsible = TRUE,
            numericInput("crop_xmin", "X minimum", NA),
            numericInput("crop_xmax", "X maximum", NA),
            numericInput("crop_ymin", "Y minimum", NA),
            numericInput("crop_ymax", "Y maximum", NA),
            xs_secondary_button("reset_crop", "Reset to full field", "maximize")
          )
        ),
        results = tagList(
          xs_info_box("Image registration", uiOutput("image_status"), tableOutput("image_info")),
          xs_plot_box_ui("spatial_explorer", "Image, cell, and molecule overlay", 650),
          xs_table_box_ui("spatial_cell_table", "Cells in current dataset")
        )
      ),

      xs_roi_ui(),

      xs_analysis_page("spstats", stages = c("spstats", "ripley"),
        settings = tagList(xs_settings_box("Spatial autocorrelation",
          selectInput("autocorr_method", "Method", c("Moran's I" = "moran", "Geary's C" = "geary"), "moran"),
          numericInput("moran_k", "Spatial neighbors", 12, 2, 100),
          numericInput("moran_perm", "Permutations", 99, 0, 999, 10),
          numericInput("moran_genes", "Maximum genes", 500, 10, 5000, 10),
          xs_help("Moran's I (I > 0: neighbouring cells have similar expression) measures global spatial autocorrelation; Geary's C (C < 1: neighbours similar) is more sensitive to local differences. Both use the same neighbour graph and permutation P values with BH FDR. The figure and table show the method chosen here; both results go into the Bulk Downloads ZIP when both were run."),
          xs_run_button("run_moran", "Run spatial autocorrelation", "map-location-dot")
        ), xs_spstats_extra_settings()),
        results = tagList(
          xs_info_box("Method",
            tags$p("For each gene, XeniumFlow builds a centroid k-nearest-neighbor graph, calculates global Moran's I, and estimates a two-sided empirical permutation P value with BH FDR correction."),
            tags$p("Geary's C (C < 1: neighbouring cells are similar) is more sensitive to local differences; Ripley's L tests whether the cells of each group cluster (L(r) - r above the envelope) or disperse (below), within each section.")),
          xs_plot_box_ui("moran_plot", "Top spatially autocorrelated genes",
            controls = selectInput("moran_style", "Spatially variable gene plot",
              c("Bar" = "bar", "Dot" = "dot", "Lollipop" = "lollipop", "Moran's I versus significance" = "significance",
                "Expression versus Moran's I" = "expression", "Top-gene spatial feature" = "spatial"))),
          xs_table_box_ui("moran_table", "Spatial autocorrelation results"),
          xs_spstats_extra_results()
        )
      ),

      xs_analysis_page("niches", stages = c("niches", "neighborhood"),
        settings = tagList(
          xs_settings_box("Niche settings",
            selectInput("niche_group", "Neighborhood labels", choices = character()),
            numericInput("niche_k", "Neighbors per cell", 20, 3, 100),
            numericInput("niche_n", "Number of niches", 5, 2, 20),
            xs_run_button("run_niches", "Build spatial niches", "people-arrows")
          ),
          xs_settings_box("Neighborhood permutation test",
            selectInput("neighborhood_group", "Cell grouping", choices = character()),
            numericInput("neighborhood_k", "Neighbors per cell", 12, 2, 100),
            numericInput("neighborhood_permutations", "Permutations", 199, 19, 9999, 100),
            numericInput("neighborhood_seed", "Random seed", 1234, 1, 10000000),
            xs_run_button("run_neighborhood", "Test spatial interactions", "people-arrows")
          )
        ),
        results = tagList(
          xs_info_box("Method",
            tags$p("Following the Seurat v5 image-based spatial workflow, each cell is represented by the label composition of its nearest spatial neighbors, then similar neighborhoods are grouped by k-means.")),
          xs_plot_box_ui("niche_spatial", "Spatial niches"),
          xs_plot_box_ui("niche_heatmap", "Niche composition"),
          xs_table_box_ui("niche_table", "Per-cell niche assignments"),
          xs_info_box("Neighborhood enrichment and depletion",
            tags$p("Tests whether group pairs are neighbors more or less often than expected after shuffling cell labels within each sample. Reports observed and expected directed kNN edges, Z scores, two-sided permutation P values, and BH FDR across sample/group pairs."),
            xs_help("Each tissue section is tested separately. This is a spatial organization test, not a test of condition differences. Use 999 or more permutations for final results; low permutation counts have limited P-value resolution.")),
          xs_plot_box_ui("neighborhood_heatmap", "Spatial interaction enrichment", 550),
          xs_table_box_ui("neighborhood_table", "Within-sample spatial interaction tests")
        )
      ),

      # ---- Advanced Analysis -------------------------------------------------
      xs_domains_page(),

      xs_gradients_page(),

      xs_analysis_page("trajectory", settings_width = 4L,
        settings = tagList(
          xs_settings_box("1. Learn trajectory",
            selectInput("trajectory_group", "Select the cell type method", choices = character()),
            tags$p(class = "small text-muted", "Uses the UMAP from Clustering and UMAP."),
            fluidRow(
              column(6, selectInput("trajectory_partition", "use_partition", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE")),
              column(6, selectInput("trajectory_close_loop", "close_loop", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"))),
            conditionalPanel("input.trajectory_partition == 'TRUE'",
              numericInput("trajectory_k", "Neighbours for Monocle partitions", 20, 2, 100)),
            numericInput("trajectory_max_nodes", "Maximum principal graph nodes (0 = automatic)", 0, 0, 5000, 50),
            xs_help("Automatic: the Monocle default, limited to what fits in the available memory. Set a smaller number (for example 150) if the analysis stops because the computer runs out of memory."),
            fluidRow(
              column(6, selectInput("trajectory_label_groups", "label_groups_by_cluster", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE")),
              column(6, selectInput("trajectory_label_branch", "label_branch_points", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"))),
            fluidRow(
              column(6, selectInput("trajectory_label_roots", "label_roots", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE")),
              column(6, selectInput("trajectory_label_leaves", "label_leaves", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE"))),
            xs_run_button("learn_trajectory", "Learn Trajectory", "diagram-project")
          ),
          xs_settings_box("2. Order cells in pseudotime",
            selectInput("trajectory_root", "Root cluster (start of the trajectory)", choices = character()),
            fluidRow(
              column(6, selectInput("trajectory_pt_label_groups", "label_groups_by_cluster", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE")),
              column(6, selectInput("trajectory_pt_label_branch", "label_branch_points", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"))),
            fluidRow(
              column(6, selectInput("trajectory_pt_label_roots", "label_roots", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE")),
              column(6, selectInput("trajectory_pt_label_leaves", "label_leaves", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE"))),
            xs_help("Pseudotime starts at the principal-graph node to which most cells of the root cluster are mapped."),
            xs_run_button("order_trajectory", "Pseudotime analysis", "route")
          ),
          xs_settings_box("3. Find genes that change along the pseudotime",
            fluidRow(
              column(6, selectInput("trajectory_neighbor_graph", "neighbor_graph",
                c("Principal graph" = "principal_graph", "KNN" = "knn"), "principal_graph")),
              column(6, selectInput("trajectory_feature_label", "label_groups_by_cluster", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"))),
            xs_help("graph_test (Moran's I) tests every gene. With the principal graph, neighbours are cells at the same or adjacent graph nodes; KNN uses the UMAP neighbours and needs less memory for large datasets."),
            xs_run_button("trajectory_find_genes", "Find genes", "magnifying-glass")
          ),
          xs_settings_box("4. Plot genes along the pseudotime",
            selectInput("trajectory_n_genes", "No. of genes to display",
              c(stats::setNames(as.character(1:10), as.character(1:10)), "List of gene names" = "gene_name_list"),
              selected = "5"),
            conditionalPanel("input.trajectory_n_genes == 'gene_name_list'",
              textAreaInput("trajectory_gene_text", "Enter your genes for plotting (separated by commas)",
                            rows = 5, placeholder = "Krt14, Krt10, Cd3e")),
            xs_run_button("trajectory_plot_genes", "Plot genes", "chart-area")
          )
        ),
        results = tagList(
          xs_info_box("Trajectory and pseudotime analysis (Monocle 3)",
            tags$p("Monocle 3 learns a principal graph on the UMAP, with the selected Seurat clusters or annotated cell types as its cell groups. Cells are then ordered in pseudotime from a root cluster, and graph_test (Moran's I) finds genes whose expression changes along the trajectory."),
            tags$p("Trajectories are exploratory: choose a biologically justified root, and confirm direction and lineage with independent evidence."),
            uiOutput("trajectory_summary")),
          xs_plot_box_ui("trajectory_graph", "Trajectory plot", 620),
          xs_plot_box_ui("trajectory_umap", "Cells plotted in pseudotime", 620),
          xs_plot_box_ui("trajectory_box", "Cells ordered by cluster and Monocle 3 pseudotime", 560),
          xs_plot_box_ui("trajectory_feature", "Pseudotime plot", 600),
          xs_plot_box_ui("trajectory_spatial", "Pseudotime plot with spatial images", 600),
          xs_table_box_ui("trajectory_genes_table", "List of genes that change along the pseudotime"),
          xs_plot_box_ui("trajectory_gene_umap", "Pseudotime plot for the top selected genes", "auto"),
          xs_plot_box_ui("trajectory_gene_spatial", "Pseudotime plot for the top selected genes with spatial images", "auto"),
          xs_plot_box_ui("trajectory_gene_trend", "Selected genes along the pseudotime", "auto"),
          xs_table_box_ui("trajectory_table", "Per-cell pseudotime")
        )
      ),

      xs_analysis_page("communication", settings_width = 4L, stages = c("communication", "lrscreen"),
        settings = tagList(
          xs_settings_box("1. Cell-cell communication (CellChat)",
            selectInput("lr_group", "Select the cell type method", choices = character()),
            checkboxInput("lr_exclude_unassigned", "Leave out 'Unassigned' cells", TRUE),
            selectInput("lr_organism", "Organism (CellChatDB and PPI network)",
                        c("Human" = "human", "Mouse" = "mouse"), selected = "mouse"),
            fluidRow(
              column(6, numericInput("lr_thresh_pc", "Threshold of the percent of cells expressed", 0, 0, 1, 0.05)),
              column(6, numericInput("lr_thresh_fc", "Threshold of log fold change", 0, 0, 10, 0.1))),
            fluidRow(
              column(6, numericInput("lr_thresh_p", "Threshold of p-values", 0.05, 0, 1, 0.01)),
              column(6, numericInput("lr_min_cells", "Minimum cells in each cell group", 10, 1, 100000, 1))),
            selectInput("lr_mean_method", "Method for the average gene expression per cell group",
                        c("triMean" = "triMean", "truncatedMean" = "truncatedMean",
                          "thresholdedMean" = "thresholdedMean", "median" = "median"),
                        selected = "truncatedMean"),
            numericInput("lr_trim", "Trim fraction for truncatedMean (lower it, e.g. 0.05, for sparse panels)", 0.1, 0, 0.45, 0.01),
            fluidRow(
              column(6, selectInput("lr_distance_use", "distance.use", c("Yes" = "TRUE", "No" = "FALSE"), "FALSE")),
              column(6, selectInput("lr_scale_distance", "scale.distance",
                c("1" = "1", "0.1" = "0.1", "0.01" = "0.01", "0.001" = "0.001", "0.11" = "0.11", "0.011" = "0.011"), "0.1"))),
            numericInput("lr_interaction_range", "Maximum interaction/diffusion length of ligands (µm)", 250, 1, 1000),
            fluidRow(
              column(6, selectInput("lr_contact_dependent", "contact.dependent", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE")),
              column(6, numericInput("lr_contact_range", "Contact range: center-to-center distance (µm)", 10, 1, 1000))),
            fluidRow(
              column(6, numericInput("lr_pattern_k", "Communication pattern k-value", 2, 1, 20, 1)),
              column(6, selectInput("lr_show_label", "Show label", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"))),
            xs_help("Coordinates are Xenium cell centroids in microns. For single-cell resolution data CellChat recommends a contact range of about 10 µm (one cell diameter) and an interaction range of 250 µm. Targeted panels measure few ligands and receptors; thresholds of 0 keep more pairs."),
            xs_run_button("run_lr", "Cell-Cell communication analysis", "comments")
          ),
          xs_settings_box("2. Signaling pathway",
            tags$p("Show all significant interactions of one signaling pathway."),
            selectInput("lr_pathway", "Significant signaling pathway", choices = character()),
            selectInput("lr_pathway_label", "Show label", c("Yes" = "TRUE", "No" = "FALSE"), "TRUE"),
            xs_run_button("run_lr_pathway", "Visualize selected pathway", "diagram-project")
          ),
          xs_lrscreen_settings()
        ),
        results = tagList(
          xs_info_box("Cell-cell communication (CellChat)",
            tags$p("CellChat infers communication between cell groups from ligand, receptor and cofactor expression (CellChatDB) and limits it with the spatial distance between the groups: secreted signaling within the interaction range and cell-cell contact signaling within the contact range, in each tissue section."),
            tags$p("Communication probabilities and P values (permutation test) are relative measures for comparing interactions; they do not prove that signaling occurs. Run Cell Annotation first to use annotated cell types."),
            uiOutput("lr_summary")),
          xs_plot_box_ui("lr_circle_count", "Interactions plot with counts", 640),
          xs_plot_box_ui("lr_circle_weight", "Interactions plot with weights/strength", 640),
          xs_plot_box_ui("lr_heatmap", "Interaction heatmap", 620),
          xs_plot_box_ui("lr_roles", "Incoming and outgoing signaling patterns", "auto"),
          xs_plot_box_ui("lr_river", "Incoming and outgoing communication patterns of target and secreting cells", 900),
          xs_table_box_ui("lr_table", "Interaction table"),
          xs_table_box_ui("lr_pathway_table", "Significant signaling pathways"),
          xs_info_box("Selected signaling pathway",
            uiOutput("lr_pathway_summary")),
          xs_plot_box_ui("lr_path_spatial", "Interactions plot (Spatial)", "auto"),
          xs_plot_box_ui("lr_path_circle", "Interactions plot (Circle)", 640),
          xs_plot_box_ui("lr_path_chord", "Interactions plot (Chord)", 680),
          xs_plot_box_ui("lr_path_heatmap", "Interaction heatmap of the pathway", 560),
          xs_plot_box_ui("lr_path_hierarchy", "Hierarchy plot", 620),
          xs_plot_box_ui("lr_path_bubble", "Bubble plot", 560),
          xs_plot_box_ui("lr_path_contribution", "Network analysis contribution bar plot", 450),
          xs_plot_box_ui("lr_path_expression", "Gene expression plot", 650),
          xs_table_box_ui("lr_path_table", "Interaction table of the pathway"),
          xs_lrscreen_results()
        )
      ),

      xs_analysis_page("network",
        settings = xs_settings_box("Network settings",
          numericInput("network_genes", "Most variable genes", 30, 5, 200),
          sliderInput("network_threshold", "Absolute Spearman correlation", 0, 1, 0.35, 0.05),
          xs_run_button("run_network", "Build network", "diagram-project")
        ),
        results = tagList(
          xs_info_box("Method",
            tags$p("Edges connect highly variable targeted genes whose cell-level normalized expression passes the selected absolute Spearman correlation threshold.")),
          xs_plot_box_ui("network_plot", "Co-expression graph"),
          xs_table_box_ui("network_table", "Co-expression edges")
        )
      ),

      xs_analysis_page("enrichment",
        settings = xs_settings_box("GO enrichment settings",
          selectInput("enrich_identity_source", "Identity source",
                      choices = c("Seurat clusters" = "seurat_clusters")),
          selectizeInput("enrich_identities", "Clusters / identities", choices = character(),
                         multiple = TRUE),
          selectInput("enrich_species", "Organism",
                      c("Human" = "human", "Mouse" = "mouse")),
          selectInput("enrich_ontology", "GO ontology", c("Biological process" = "BP",
                                                            "Molecular function" = "MF",
                                                            "Cellular component" = "CC",
                                                            "All (BP + MF + CC)" = "ALL")),
          numericInput("enrich_top_genes", "Marker genes used (0 = all significant markers)", 0, 0, 100000, 10),
          xs_enrichment_controls("enrich", diagnostics = FALSE),
          selectInput("enrich_plot_style", "Visualization", choices = davis_enrich_styles("go")),
          selectInput("enrich_result_identity", "Result identity for detailed plots",
                      choices = character()),
          selectInput("enrich_term", "Enriched term", choices = character()),
          xs_run_button("run_enrichment", "Run GO enrichment", "flask")
        ),
        results = tagList(
          xs_info_box("Requirement",
            tags$p("Each selected identity is tested separately against all remaining cells. GO over-representation uses significant positive markers and the measured Xenium panel as its background."),
            tags$p("Choose Human or Mouse explicitly. Built-in examples set the correct organism automatically; automatic annotation labels must exist before selecting annotated cell types.")),
          xs_info_box("Per-identity diagnostics", verbatimTextOutput("enrich_diagnostics")),
          xs_plot_box_ui("enrich_plot", "Top enriched GO terms", 560),
          xs_table_box_ui("enrich_table", "GO enrichment results")
        )
      ),

      xs_analysis_page("gsea",
        settings = xs_settings_box("GSEA settings",
          selectInput("gsea_identity_source", "Identity source",
                      choices = c("Seurat clusters" = "seurat_clusters")),
          selectizeInput("gsea_identities", "Clusters / identities", choices = character(),
                         multiple = TRUE),
          selectInput("gsea_species", "Organism",
                      c("Human" = "human", "Mouse" = "mouse")),
          selectInput("gsea_collection", "Gene-set collection",
                      c("Hallmark" = "hallmark", "Gene Ontology" = "go", "KEGG" = "kegg",
                        "Reactome" = "reactome", "WikiPathways" = "wikipathways"), selected = "hallmark"),
          conditionalPanel("input.gsea_collection == 'go'",
            selectInput("gsea_ontology", "GO ontology",
              c("Biological process" = "BP", "Molecular function" = "MF",
                "Cellular component" = "CC", "All (BP + MF + CC)" = "ALL"))),
          selectInput("gsea_plot_style", "Visualization",
            # Gene-set overlap and marker parameters are independent of visualization.
            choices = davis_enrich_styles("gsea")),
          selectInput("gsea_result_identity", "Result identity for detailed plots",
                      choices = character()),
          xs_enrichment_controls("gsea", diagnostics = FALSE),
          selectInput("gsea_term", "Gene set", choices = character()),
          xs_run_button("run_gsea", "Run GSEA", "ranking-star")
        ),
        results = tagList(
          xs_info_box("Method",
            tags$p("All tested genes are ranked by one-versus-rest average log2 fold-change for each selected identity. Hallmark, GO, KEGG, Reactome and WikiPathways collections run from offline caches (a missing MSigDB cache is built once from the installed msigdbr package)."),
            tags$p("Targeted Xenium panels may have limited gene-set overlap; XeniumFlow reports overlap and retains collection/cache provenance.")),
          xs_info_box("Per-identity diagnostics", verbatimTextOutput("gsea_diagnostics")),
          xs_plot_box_ui("gsea_plot", "GSEA results", 620),
          xs_table_box_ui("gsea_table", "GSEA result table")
        )
      ),

      xs_analysis_page("pathway",
        settings = xs_settings_box("Pathway analysis settings",
          selectInput("pathway_identity_source", "Identity source",
                      choices = c("Seurat clusters" = "seurat_clusters")),
          selectizeInput("pathway_identities", "Clusters / identities", choices = character(),
                         multiple = TRUE),
          selectInput("pathway_species", "Organism",
                      c("Human" = "human", "Mouse" = "mouse")),
          selectInput("pathway_database", "Pathway database", XS_PATHWAY_DATABASES, "kegg"),
          numericInput("pathway_top_genes", "Marker genes used (0 = all significant markers)", 0, 0, 100000, 10),
          xs_enrichment_controls("pathway", diagnostics = FALSE),
          selectInput("pathway_plot_style", "Visualization", choices = davis_enrich_styles("pathway")),
          selectInput("pathway_result_identity", "Result identity for detailed plots",
                      choices = character()),
          selectInput("pathway_term", "Pathway", choices = character()),
          xs_run_button("run_pathway", "Run pathway analysis", "sitemap")
        ),
        results = tagList(
          xs_info_box("Offline pathway source",
            tags$p("KEGG, Reactome, WikiPathways and Hallmark gene sets come from versioned MSigDB caches for the selected organism (a missing cache is built once from the installed msigdbr package). Browser sessions do not contact KEGG or MSigDB."),
            tags$p("Each selected identity is tested independently against the measured Xenium panel background.")),
          xs_info_box("Per-identity diagnostics", verbatimTextOutput("pathway_diagnostics")),
          xs_plot_box_ui("pathway_plot", "Pathway analysis results", 620),
          xs_table_box_ui("pathway_table", "Pathway analysis result table")
        )
      ),

      xs_activity_page(),

      # ---- Run Log, Bulk Downloads, Manual, Session Info, About ---------------
      xs_runlog_page(),
      xs_bulk_page(),
      xs_manual_ui(),
      xs_session_page(),
      xs_about_page()
    )
  )
)
