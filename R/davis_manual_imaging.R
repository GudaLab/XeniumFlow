# =============================================================================
# davis_manual_imaging.R  (shared by XeniumFlow, MerscopeFlow and CosmxFlow)
#
# The Manual page of the three imaging-based apps, in the layout of the
# ScMDAVis manual (helpers davis_man_* in davis_common.R). The three apps have
# the same pages; what differs (platform, input files, the reference run's
# settings and times, the screenshots and the example figures) comes from
# the app's configuration list (R/manual_config.R):
#   app, platform, vendor, group, assay   names
#   pre           prefix of the metadata columns the app adds (xs / vm)
#   reference     one paragraph: the reference run (data set, cells, machine)
#   results_dir   folder under www/ with the example figures (manual/results)
#   shots         section key -> menu screenshot file(s) in www/manual
#   results       section key -> example figure file(s) in results_dir
#   values        input id -> value used in the reference run
#   times         step key -> seconds in the reference run's Run Log
#   files         list of c(upload field, file of the example data, note)
# Every section: what the page does, its Input, its controls (with the value
# of the reference run), its Output files (as named in the Bulk Downloads
# ZIP, with their format and contents), example figures and the time taken.
# Keep the copies identical: edit one, then copy it to the other apps.
# =============================================================================

davis_man_secs <- function(s) {
  s <- suppressWarnings(as.numeric(s))
  if (!length(s) || is.na(s)) return("not timed")
  if (s < 5) return("a few seconds")
  if (s < 60) return(sprintf("about %d s", as.integer(round(s / 5) * 5)))
  if (s < 3600) {
    m <- s / 60
    return(if (m < 10) sprintf("about %.1f min", m) else sprintf("about %d min", as.integer(round(m))))
  }
  sprintf("about %.1f h", s / 3600)
}

davis_imaging_manual <- function(cfg, app_dir = ".") {
  P <- cfg$platform; A <- cfg$app; G <- cfg$group
  pre <- if (is.null(cfg$pre)) "xs" else cfg$pre
  is_vm <- identical(pre, "vm"); is_cs <- identical(A, "CosmxFlow"); is_xs <- identical(A, "XeniumFlow")
  v <- function(id) { x <- cfg$values[[id]]; if (is.null(x)) "" else htmltools::htmlEscape(as.character(x)) }
  t <- function(key) if (key %in% names(cfg$times)) davis_man_secs(cfg$times[[key]]) else "not run in the reference run"
  row <- function(id, label, what) c(label, what, v(id))
  col <- function(x) paste0("<code>", pre, "_", x, "</code>")
  shot <- function(key, caption) {
    f <- cfg$shots[[key]]
    if (is.null(f)) return(NULL)
    lapply(f, function(x) davis_man_img(x, caption, dir = "manual", app_dir = app_dir))
  }
  res <- function(key, note = NULL, cols = 2) davis_man_results(cfg$results[[key]], note = note, dir = cfg$results_dir,
                                                                 cols = cols, run = "reference", app_dir = app_dir)
  sec <- davis_man_sec; h <- davis_man_h; pp <- davis_man_p; io <- davis_man_input
  files <- function(...) davis_man_files(Filter(Negate(is.null), list(...)))
  fig <- function(name, what) c(paste0(name, ".jpg"), "Figure", what)
  tab <- function(name, what) c(paste0(name, ".csv"), "Table (CSV)", what)
  markers_cols <- "one row per gene and group: <code>p_val, avg_log2FC, pct.1, pct.2, p_val_adj</code> (Bonferroni), the group and the gene"
  ex_condition <- switch(A, "XeniumFlow" = "Built-in control vs treatment (GEO)", "CosmxFlow" = "Built-in normal liver vs liver cancer",
                         "MerscopeFlow" = "Built-in control vs treatment (GEO)", "Built-in control vs treatment")
  ex_image <- switch(A, "XeniumFlow" = "Built-in mock sample with real DAPI (Mock.zip)",
                     "CosmxFlow" = "Built-in normal liver field with microscopy (Normal.zip)",
                     "MerscopeFlow" = "Built-in image-complete spatial ROI (Zenodo; single_sample/ROI.zip)", "Built-in image example")

  shiny::tagList(
    # ---------------- orientation --------------------------------------------
    shinydashboard::box(width = 12, status = "info", solidHeader = TRUE, title = "How this app is organised",
      pp(A, " analyses ", cfg$vendor, " ", P, " data: segmented cells with their gene counts, cell centroids and, when ",
         "available, the morphology image, cell polygons and transcript positions. The pages follow the order of the ",
         "analysis; a page opens (its lock disappears in the sidebar) once the step it needs has run."),
      h("Sidebar order"),
      shiny::tags$ol(style = "font-size:13.5px",
        shiny::tags$li(shiny::tags$b(G), ": Data Upload, Quality Control, Normalization and PCA, Clustering and UMAP, ",
                       "Doublet Review, Cell Annotation, Markers and DE, Gene Plots, Condition Comparison"),
        shiny::tags$li(shiny::tags$b("Spatial Analysis"), ": Spatial Images, Interactive ROI, Spatial Statistics, ",
                       "Neighborhoods and Niches, Spatial Domains, Spatial Gradients"),
        shiny::tags$li(shiny::tags$b("Advanced Analysis"), ": Subclustering, Trajectory and Pseudotime Analysis, ",
                       "Cell-Cell Communication, Gene Network, GO Enrichment, GSEA, Pathway Analysis, Pathway and TF Activity"),
        shiny::tags$li(shiny::tags$b("Run Log"), ", ", shiny::tags$b("Bulk Downloads"), ", ", shiny::tags$b("Manual"), ", ",
                       shiny::tags$b("Session Info"), ", ", shiny::tags$b("About"))),
      h("How to read each section"),
      shiny::tags$ul(style = "font-size:13.5px",
        shiny::tags$li(shiny::tags$b("Input"), ": what the page works on and which step must have run first."),
        shiny::tags$li(shiny::tags$b("Controls"), ": every setting with its label as shown in the app, what it does and how ",
                       "to choose it, and the value used in the reference run."),
        shiny::tags$li(shiny::tags$b("Output files"), ": every figure and table of the page as named in the Bulk Downloads ZIP, ",
                       "with its format and contents (see section 0c for the formats)."),
        shiny::tags$li(shiny::tags$b("Example figures and Approximate time"), ": from the reference run.")),
      h("About the reference run and the times quoted below"),
      pp(shiny::HTML(cfg$reference)),
      pp("Times grow roughly linearly with the number of cells; the first run on a new computer also installs packages."),
      pp(shiny::tags$b("Click any heading below to open that section."))),

    # ---------------- 0. files ------------------------------------------------
    sec("0. Before you start - files you need", collapsed = FALSE, icon_name = "folder-open",
      pp("Data Upload > ", shiny::tags$b(paste("Upload", P, "files")), " takes one sample per ZIP file (the default, ",
         shiny::tags$i("One ZIP per sample"), ") or the same files in separate upload boxes (", shiny::tags$i("Separate files"),
         "). The files below are needed per sample; the third column names the matching file of the example data in the ",
         shiny::tags$code("dist"), " folder of the app (the built-in examples read exactly these files)."),
      davis_man_params(lapply(cfg$files, function(r) c(r[[1]], r[[3]], r[[2]])), value_label = "Example file"),
      h("How the files inside a sample ZIP are recognised"),
      shiny::tags$ul(style = "font-size:13px",
        shiny::tags$li("The ZIP name is the sample name (", shiny::tags$code("Mock.zip"), " = sample Mock); folders inside the ZIP are allowed."),
        shiny::tags$li("Images: any ", shiny::tags$code(".tif/.tiff/.png/.jpg"), " file."),
        shiny::tags$li("Tables (", shiny::tags$code(".csv, .csv.gz, .tsv, .txt, .parquet"), ") by name: ",
                       shiny::tags$i("transform / micron_to"), " = transform; ", shiny::tags$i("boundar / polygon / segmentation"),
                       " = cell boundaries; ", shiny::tags$i("transcript / molecule"), " = transcripts; ",
                       shiny::tags$i("exprMat / cell_by_gene / cell_feature_matrix / count"), " (or an .h5 file, or a 10x matrix folder) = counts; ",
                       shiny::tags$i("metadata / cells"), " = cell metadata. One table left without a keyword is taken as the counts."),
        shiny::tags$li("Each ZIP needs exactly one count table and one cell metadata table; the other files are optional and belong to that sample only.")),
      davis_man_tip(paste("Give each sample a short ID without spaces and its condition (for example Control, Treatment)",
                          "in the manifest or in the Uploaded samples table; the condition drives every split-by-condition view and the",
                          "Condition Comparison page. Coordinates must be in microns (or give the pixel size / transform)."))),

    # ---------------- 0b. runtimes --------------------------------------------
    sec("0b. Measured runtimes (reference run)", icon_name = "stopwatch",
      pp("Read from the Run Log of the reference run (", shiny::HTML(cfg$reference_short), "). The long steps are the ",
         "permutation tests of Spatial Statistics, the doublet screen, trajectory learning and CellChat; everything else takes seconds to minutes."),
      davis_man_runtime(list(
        c("Data Upload (read the example ZIPs)", t("load"), ""),
        c("Quality Control", t("qc"), ""),
        c("Normalization and PCA", t("preprocess"), v("norm_method")),
        c("Clustering and UMAP", t("cluster"), paste("resolution", v("cluster_resolution"))),
        c("Doublet Review: screen / remove and recluster", paste(t("doublet_screen"), "/", t("doublet_remove")), "scDblFinder, per sample"),
        c("Cell Annotation / markers by cell type", paste(t("annotation"), "/", t("annotation_markers")), v("annotation_method")),
        c("Markers and DE", t("markers"), v("markers_test")),
        c("Gene Plots", t("geneplot"), ""),
        c("Condition Comparison", t("condition"), v("condition_method")),
        c("Spatial Images (render)", t("spatial"), ""),
        c("Spatial Statistics: Moran's I / Geary's C / Ripley's L", paste(t("moran"), "/", t("geary"), "/", t("ripley")),
          paste(v("moran_perm"), "permutations,", v("moran_genes"), "genes")),
        c("Neighborhoods and Niches: niches / permutation test", paste(t("niches"), "/", t("neighborhood")), ""),
        c("Spatial Domains", t("domains"), v("domain_method")),
        c("Spatial Gradients", t("gradients"), ""),
        c("Subclustering / cell types of the subclusters", paste(t("subcluster"), "/", t("subannot")), v("subannot_method")),
        c("Trajectory: learn / order / find genes", paste(t("traj_learn"), "/", t("traj_order"), "/", t("traj_genes")), "Monocle 3"),
        c("Cell-Cell Communication: CellChat / ligand-receptor screen", paste(t("cellchat"), "/", t("lrscreen")), ""),
        c("Gene Network", t("network"), ""),
        c("GO Enrichment / GSEA / Pathway Analysis", paste(t("go"), "/", t("gsea"), "/", t("pathway")), "per run"),
        c("Pathway and TF Activity", t("activity"), v("activity_type")))),
      davis_man_tip(paste("Spatial Statistics runs a permutation test for every gene: its time grows with the number of",
                          "cells x genes x permutations. Lower <i>Permutations</i> or <i>Maximum genes</i> for a first look."))),

    # ---------------- 0c. formats ---------------------------------------------
    sec("0c. Input and output formats", icon_name = "file-lines",
      h("Input formats"),
      davis_man_params(list(
        c("Counts", paste("Raw integer counts (normalized values are refused): an <b>.h5</b> matrix (10x / Xenium Ranger), a <b>10x matrix folder</b>",
          "(matrix.mtx[.gz], features.tsv[.gz], barcodes.tsv[.gz]) or a <b>CSV / CSV.gz / TSV</b> with one row per cell, the cell ID in the",
          "first column and one column per gene. Negative-control and blank probes are recognised and kept apart for QC."), ""),
        c("Cell metadata", paste("<b>CSV / CSV.gz / Parquet</b>, one row per cell: a cell ID matching the counts and the centroid",
          "(<code>x_centroid / y_centroid</code>, <code>center_x / center_y</code> or <code>x / y</code>); area or volume, fov and stain intensities are used when present."), ""),
        c("Sample manifest", "<b>CSV</b> with the columns <code>sample, condition</code> and optionally <code>batch, donor, species, accession</code>; one row per sample.", ""),
        c("Images", "<b>OME-TIFF / TIFF / PNG / JPG</b>; with a 3 x 3 micron-to-pixel matrix (<b>CSV</b>, no header) or the microns-per-pixel value.", ""),
        c("Cell boundaries / transcripts", "<b>Parquet or CSV</b> of polygon vertices (cell, x, y) and of molecule positions (gene, x, y [, z, cell]).", ""),
        c(paste("Saved", A, "object"), "<b>.rds</b> written by Bulk Downloads (or any Seurat object with raw counts and cell positions).", ""))),
      h("Output formats"),
      davis_man_params(list(
        c("Figures", paste("Every orange figure box has <b>Download plot</b>: <b>JPG</b> (default), PNG, TIFF, PDF, SVG, BMP, EPS or PS,",
          "width and height 1-40 inches (the box suggests a size that fits the figure) and 72-600 dpi for the raster formats",
          "(PNG, JPG, TIFF, BMP). PDF, SVG, EPS and PS are vector formats for publication."), ""),
        c("Tables", paste("Every green table box has <b>Download as csv</b>: comma-separated, UTF-8, one header row, missing values left",
          "empty; opens in Excel, R (<code>read.csv</code>) or Python (<code>pandas.read_csv</code>)."), ""),
        c("Bulk Downloads ZIP", paste("Every completed figure and table in one ZIP: one folder per menu page (named as in the sidebar),",
          "figures as <code>&lt;Figure&gt;.jpg</code> (or the chosen format and dpi), tables as <code>&lt;Table&gt;.csv</code>, plus",
          "<code>RUN_REPORT.txt</code> (settings of every step), <code>EXPORT_LOG.txt</code>, <code>CONSOLE_LOG.txt</code>,",
          "<code>Run Log/run-log.csv</code> and <code>Session Info/</code>. The file names in the tables below are those of the ZIP."), ""),
        c("Processed object", paste0("<b>.rds</b> Seurat object with the counts, normalized data, PCA / UMAP, all metadata columns, ",
          "images and polygons; read it in R with <code>readRDS()</code> or load it again with Data Upload > Resume saved ", A, " RDS."), ""),
        c("Per-cell data", paste("For Python and other tools: <b>AnnData .h5ad</b> (counts, normalized data, metadata, PCA / UMAP and",
          "spatial coordinates; scanpy / squidpy), <b>10x matrices</b> (.mtx.gz with features and barcodes) and a <b>cell table</b> (.csv)."), ""))),
      h("Metadata columns added by the analysis"),
      pp(shiny::HTML(paste0("<code>sample</code>, <code>condition</code>, <code>batch</code>, <code>donor</code> (Data Upload), ",
         "<code>seurat_clusters</code> (Clustering), <code>doublet_call</code> / <code>doublet_score</code> (Doublet Review), ",
         col("cell_type"), " (Cell Annotation), ", col("roi"), " (Interactive ROI), ", col("niche"), " (Niches), ",
         col("domain"), " (Spatial Domains), ", col("subcluster"), " (Subclustering, name editable), ", col("pseudotime"),
         " (Trajectory). They can be used as groupings on every later page and are kept in the saved object.")))),

    # ---------------- 1. Data Upload -------------------------------------------
    sec("1. Data Upload", collapsed = FALSE, icon_name = "upload",
      pp("Choose the data source, load it, and set the sample groups. All other pages stay locked until a data set is loaded."),
      io(paste0("nothing: this is the first step. A built-in example, your own ", P, " files (section 0) or a saved ", A, " object (.rds).")),
      shot("data", "Data Upload - data source, sample groups and data set status."),
      h("Controls"),
      davis_man_params(c(list(
        row("data_source", "Choose data source", paste0("<b>", ex_condition, "</b> and <b>", ex_image, "</b>: the example ZIPs and ",
            "sample_manifest.csv in the app's <code>dist</code> folder, read exactly like an upload; <b>Upload ", P, " files</b> ",
            "(your own data, section 0); <b>Resume saved ", A, " RDS</b>.")),
        row("upload_mode", "How are the files packed?", "<b>One ZIP per sample</b> (default) or <b>Separate files</b> (one upload box per file type; several files per box are matched to samples by their name)."),
        row("sample_zip_files", "Sample ZIP files", "Select all the sample ZIPs at once; each ZIP becomes one row of the Uploaded samples table."),
        row("counts_file", "Counts / metadata files", "Separate-files mode: the count tables and the matching metadata tables, one pair per sample in the same order."),
        row("sample_manifest_file", "Sample manifest CSV", "Optional: fills condition, batch, donor, species and accession; rows are matched by sample name."),
        row("upload_species", "Default organism", "Mouse or human: sets the gene annotation used by Cell Annotation, enrichment and CellChat."),
        row("image_files", "Images, transform, boundaries, transcripts", "Separate-files mode: optional files for the image overlay, cell polygons and molecule positions.")),
        if (is_vm) list(row("upload_z", "Boundary / image z-plane", "z-plane of the MERSCOPE polygons and mosaic (0-6; 2 is the middle plane)."))
        else list(row("image_pixel_size", "Microns per pixel", paste0("Pixel size of the image (", if (is_cs) "0.12 for CosMx SMI; needed when coordinates are in pixels" else "0.2125 for native Xenium", "); not used when a transform file is given."))),
        list(row("max_molecules", "Maximum molecules to read", "Transcripts kept for the molecule overlay (the counts are not affected)."),
        row("load_data", "Load dataset", "Reads the data and computes the per-cell QC metrics."),
        c("Samples and experimental groups", paste("Click a <b>condition</b>, <b>batch</b> or <b>donor</b> cell, type and press Enter",
          "(Enter moves down, Tab right, Esc cancels), then click <b>Apply sample groups</b>. Changing groups clears",
          "group-dependent results; it does not remove cells."), "")))),
      h("Output files"),
      files(tab("Input_provenance", "One row per sample: sample, condition, batch, donor, species, accession and the count / metadata file it came from."),
            tab("Sample_condition_mapping", "The same columns plus the number of cells of each sample.")),
      pp("The page also shows the data set status: cells, genes, samples, images, polygons and molecules loaded."),
      davis_man_time(paste(t("load"), "to read the reference data set from its example ZIPs."))),

    # ---------------- 2. QC ----------------------------------------------------
    sec("2. Quality Control", icon_name = "filter",
      pp("Per-cell QC distributions, the QC map on the tissue and the filters. Apply QC keeps the cells within all thresholds."),
      io("the loaded data set: raw counts and the per-cell metrics computed at load (transcripts, genes, cell area, negative-control share, nuclear fractions)."),
      shot("qc", "Quality Control - thresholds, QC violins and the spatial QC map."),
      h("Controls"),
      davis_man_params(list(
        row("qc_min_counts", "Minimum transcripts/cell", "Cells with fewer assigned transcripts are removed (empty or badly segmented cells). 10-20 is usual for 300-500-gene panels; raise it for 5K panels."),
        row("qc_min_features", "Minimum genes/cell", "Distinct genes detected per cell."),
        row("qc_max_counts", "Maximum transcripts/cell", "Upper cut against merged cells and segmentation errors; leave high unless a tail is obvious on the violins."),
        row("qc_max_features", "Maximum genes/cell", "Same logic for detected genes."),
        row("qc_max_mito", "Maximum mitochondrial %", "Only meaningful when the panel holds mitochondrial genes; 100 switches it off."),
        row("qc_min_volume", "Min / max cell area (um2)", paste0("Segmented cell area window; removes debris and merged cells (reference run: ", v("qc_min_volume"), " - ", v("qc_max_volume"), ").")),
        row("qc_max_negative", "Maximum negative-control %", "Share of counts from negative-control probes and codewords; high values flag noisy cells."),
        row("qc_spatial_metric", "Spatial QC / image metric", "Metric drawn on the tissue map (display only)."),
        row("qc_violin_points", "Show cell dots on QC violins", "Display only."),
        row("run_qc", "Apply QC", "Filters the cells and redraws the page."))),
      h("Output files"),
      files(fig("QC_Seurat_violins", "Violins of transcripts, genes, area and control share per sample."),
            fig("QC_transcript_distribution", "Distribution of transcripts per cell with the thresholds."),
            fig("QC_relationships", "Transcripts against genes (and area) per cell."),
            fig("QC_spatial_metric", "The chosen QC metric at each cell's position."),
            tab("Per_cell_QC", "One row per cell: transcripts, genes, centroid, % mitochondrial, cell / nucleus area, negative-control %, nuclear fractions, sample and condition."),
            tab("QC_inclusion_audit", "One row per cell: retained (TRUE/FALSE) and which threshold removed it."),
            if (is_cs) tab("CosMx_FOV_QC", "One row per field of view: cells, transcripts, zero-count cells and the median transcripts, genes, area and negative-probe %.")),
      res("qc"),
      davis_man_time(t("qc"))),

    # ---------------- 3. Normalization -----------------------------------------
    sec("3. Normalization and PCA", icon_name = "sliders",
      io("the QC-filtered cells (raw counts)."),
      shot("preprocess", "Normalization and PCA - settings, PCA scatter, elbow and loadings."),
      davis_man_params(list(
        row("norm_method", "Normalization", "<b>LogNormalize</b> (fast, the default for targeted panels) or <b>SCTransform</b> (variance-stabilised; slower, worth it for 5K panels)."),
        row("n_variable", "Variable features", "Genes used for PCA. With a 300-500-gene panel all genes are informative; keep the default."),
        row("n_pcs", "Principal components", "Components computed; the elbow plot shows how many carry signal."),
        row("scale_all", "Scale all targeted genes", "Scale every panel gene (needed for heatmaps of any gene)."),
        row("norm_integration", "Integrate samples (batch correction)", "None, Harmony, CCA or RPCA. Use Harmony when samples separate by batch on the UMAP; leave None for one sample per condition."),
        row("norm_batch", "Batch column", "Metadata column whose levels are integrated (usually sample)."),
        row("pca_group", "PCA color by", "Display only."),
        row("run_preprocess", "Run normalization + PCA", "Runs the step."))),
      h("Output files"),
      files(fig("PCA_scatter", "Cells on PC1 / PC2 coloured by the chosen grouping."),
            fig("PCA_elbow", "Standard deviation of each principal component (choose the PC dimensions of the next step)."),
            fig("PCA_loadings", "Genes with the largest loadings on the first components.")),
      pp("The normalized data and the PCA are stored in the object (.rds) for the later steps."),
      res("preprocess", cols = 3),
      davis_man_time(t("preprocess"))),

    # ---------------- 4. Clustering --------------------------------------------
    sec("4. Clustering and UMAP", icon_name = "braille",
      io("the PCA of Normalization and PCA (or the integrated reduction when samples were integrated)."),
      shot("cluster", "Clustering and UMAP - settings, grouped and split UMAP and the clusters on the tissue."),
      davis_man_params(list(
        row("cluster_dims", "PC dimensions", "PCs used for the neighbour graph and UMAP (read the elbow plot)."),
        row("cluster_k", "Nearest neighbors", "k of the shared-nearest-neighbour graph; larger gives smoother, fewer clusters."),
        row("cluster_resolution", "Resolution", "0.1-2: higher gives more, smaller clusters."),
        row("cluster_algorithm", "Clustering algorithm", "Louvain (1), refined Louvain (2), SLM (3) or Leiden (4)."),
        row("umap_min_dist", "UMAP minimum distance", "Smaller packs cells more tightly."),
        row("cluster_sketch", "Sketch clustering for very large data", "Clusters a representative sketch and projects the rest: for hundreds of thousands of cells."),
        row("cluster_sketch_cells", "Cells in the sketch", "Size of the sketch when sketch clustering is on."),
        c("Color / group by, Split panels by, Show cluster numbers", "Display only: redraw without recomputing.", ""))),
      h("Output files"),
      files(fig("UMAP_grouped_split", "UMAP by the chosen grouping, split as chosen."),
            fig("Spatial_grouped_cells", "The clusters at each cell's position, one panel per section."),
            tab("Cluster_abundance", "Cells and percent of each cluster within each panel (sample / condition)."),
            c("Embedding Variants/, Spatial Variants/", "Figures", "UMAP and tissue by cluster and cell type, with and without labels and split by condition and sample.")),
      res("cluster"),
      davis_man_time(t("cluster"))),

    # ---------------- 5. Doublets ----------------------------------------------
    sec("5. Doublet Review", icon_name = "clone",
      pp("An optional, exploratory mixed-cell screen with scDblFinder, run after clustering. Nothing is removed until you ",
         "select cells in the review table, tick the confirmation and click <b>Remove selected cells and recluster</b>; ",
         "normalization, integration and clustering are then rerun with the saved settings."),
      io("the clustered data (Clustering and UMAP); the screen scores the cells of each sample separately."),
      shot("doublets", "Doublet Review - screen settings, review table and before / after views."),
      davis_man_params(list(
        row("doublet_rate", "Assumed mixed-cell fraction", "Expected share of mixed cells per sample (sensitivity). 0.05 flags about 5%."),
        row("doublet_consent", "Not a validated doublet call", "Must be ticked: scDblFinder was designed for sequencing doublets, so flags are reviewed, not trusted blindly."),
        c("Select all flagged cells / Clear selection", "Select the review-table rows to remove.", ""),
        row("doublet_remove_confirm", "Remove my selected cells and rerun", "Confirmation for the removal; the earlier cluster labels are kept in a column for comparison."),
        c("Color cells by / Split by", paste("Before / after views: colour the cells by doublet call, removed / kept, the clusters before removal,",
          "the new clusters, cell type, sample or condition, and split them by condition or sample."), ""))),
      h("Output files"),
      files(fig("UMAP_before_doublet_removal, UMAP_after_doublet_removal", "UMAP before the removal (screened cells) and after it (reclustered)."),
            fig("Tissue_before_doublet_removal, Tissue_after_doublet_removal", "The same cells on the tissue."),
            tab("Reviewed_removed_cells", "The removed cells: cell, sample, previous cluster, score, flag, expected fraction and method."),
            tab("Cells_before_and_after_removal", "Per sample and cluster: cells before, after, removed and percent removed."),
            tab("Cluster_correspondence", "Previous cluster against new cluster (cells)."),
            tab("Cells_before_doublet_removal, Cells_after_doublet_removal", "One row per cell: clusters, sample, condition, UMAP and spatial coordinates, doublet call and score."),
            c("UMAP_/Tissue_ ..._all, ..._split_condition", "Figures", "Every colouring before and after, with and without the condition split.")),
      res("doublets"),
      davis_man_time(paste(t("doublet_screen"), "for the screen and", t("doublet_remove"), "to remove the cells and recluster."))),

    # ---------------- 6. Annotation ---------------------------------------------
    sec("6. Cell Annotation", icon_name = "tags",
      io("the clustered data. SingleR and marker signatures score every cell; GPTCelltype names each cluster from its top markers (computed when needed); manual labels name clusters."),
      shot("annotation", "Cell Annotation - method, markers by cell type and the annotated UMAP and tissue."),
      davis_man_params(list(
        row("annotation_method", "Method", "<b>SingleR</b> with a celldex reference (offline after the first download), <b>GPTCelltype</b> (sends only marker names and the tissue to OpenAI, with your consent and key), <b>Custom marker signatures</b> or <b>Manual cluster labels</b>."),
        row("singler_reference", "SingleR reference", "Mouse RNA-seq, ImmGen, Human Primary Cell Atlas, Blueprint/ENCODE, DICE, Monaco ..."),
        row("signature_text", "Custom marker signatures", "One cell type per line: <code>Cell type: GENE1, GENE2</code>; each cell takes the best-scoring signature."),
        c("Manual cluster labels", "One line per cluster: <code>0: T cells</code>.", ""),
        row("gpt_tissue", "GPTCelltype: species, tissue, model, top marker genes", paste("Context sent with the top marker genes of each cluster; the OpenAI API key is used for this run only and is",
            "not stored. Tick the consent box first.")),
        row("annotation_marker_pct", "Markers by annotated cell type", "Minimum expressing fraction, log2 fold-change and top genes per cell type for the marker table and heatmap."),
        c("Split annotated plots by / Show cell-type labels", "Display only.", ""))),
      h("Output files"),
      files(fig("Annotated_UMAP", "UMAP coloured by cell type."),
            fig("Annotated_spatial_map", "Cell types at each cell's position."),
            fig("Cell_type_marker_heatmap", "Top marker genes of each cell type (scaled expression)."),
            tab("Cluster_annotation_diagnostics", "One row per cluster: predicted, pruned and assigned label, score margin to the next label, cells, shared genes, reference and method."),
            tab("Annotated_cell_type_markers", paste0(markers_cols, ", and the cell type.")),
            tab("Cell_type_abundance", "Cells and percent of each cell type.")),
      pp(shiny::HTML(paste0("The labels are stored in the metadata column ", col("cell_type"), " and offered as a grouping on every later page."))),
      res("annotation", cols = 3),
      davis_man_time(paste(t("annotation"), "(", v("annotation_method"), "); markers by cell type", t("annotation_markers"), "."))),

    # ---------------- 7. Markers ---------------------------------------------------
    sec("7. Markers and DE", icon_name = "chart-line",
      io("the clustered (and, when run, annotated) data; normalized expression."),
      shot("markers", "Markers and DE - marker settings, volcano and heatmap."),
      davis_man_params(list(
        row("markers_group_by", "Find markers for", "Seurat clusters, annotated cell types or any other grouping."),
        row("markers_test", "Test", "Wilcoxon (default), limma, bimod, ROC, t, LR or MAST."),
        row("markers_positive", "Positive markers only", "Only genes higher in the group (what enrichment uses)."),
        row("markers_min_pct", "Minimum fraction expressing", "Gene must be detected in this share of cells of either group."),
        row("markers_logfc", "Minimum log2 fold-change", "Effect-size filter before testing."),
        row("markers_max_cells", "Max cells/cluster (0 = all cells)", "Subsample large clusters to speed up the test."),
        row("marker_cluster", "Cluster / cell type for volcano", "Display only: the group drawn in the volcano."))),
      h("Output files"),
      files(fig("Marker_volcano", "log2 fold-change against -log10 adjusted P for the selected group against all other cells."),
            fig("Marker_heatmap", "Top markers of every group (scaled expression)."),
            tab("All_cluster_markers", paste0(markers_cols, ", and the grouping used."))),
      res("markers"),
      davis_man_time(t("markers"))),

    # ---------------- 8. Gene plots -------------------------------------------------
    sec("8. Gene Plots", icon_name = "chart-area",
      io("the clustered data; the top markers of the chosen grouping (computed when missing) or your own gene list."),
      shot("geneplots", "Gene Plots - cluster based plots of the top markers or your genes."),
      davis_man_params(list(
        row("gene_group_by", "Group cells by", "Clusters, cell types or another grouping."),
        row("gene_clusters", "Select cluster(s)", "Clusters whose top markers are drawn."),
        row("gene_n_features", "No. of features to display", "Top markers per cluster, or <b>List of gene names</b> for your own genes."),
        c("Enter your genes for plotting", "Gene list (commas, spaces or new lines) when List of gene names is chosen.", ""),
        row("gene_plot_type", "Plot type", "Dot, violin, ridge, feature (UMAP), spatial or volcano (two-level comparison: numerator and reference level)."),
        row("gene_split_by", "Split by", "Split violins / feature plots by condition or sample."),
        row("gene_violin_points", "Show cell dots", "Display only."))),
      h("Output files"),
      files(fig("Gene_expression_plot", "The chosen plot type for the selected genes."),
            tab("Gene_percent_expressing", "One row per group and gene: cells, percent expressing and mean expression."),
            tab("Gene_plot_genes", "The genes drawn: source (marker or list), cluster, log2 fold-change and adjusted P."),
            c("Gene Plot Variants/", "Figures, CSV", "The same genes as dot, ridge, feature and violin plots by cluster, condition and cell type, and the two-level volcano with its table.")),
      res("geneplots", cols = 1),
      davis_man_time(t("geneplot"))),

    # ---------------- 9. Condition ---------------------------------------------------
    sec("9. Condition Comparison", icon_name = "scale-balanced",
      io("the data with the condition (and sample) columns of Data Upload; clusters or cell types when the comparison is restricted to one of them."),
      shot("condition", "Condition Comparison - design, volcano and conditions on the tissue."),
      davis_man_params(list(
        row("condition_column", "Condition column", "Metadata column holding the groups (set on Data Upload)."),
        row("condition_1", "Numerator / treatment", "Group whose change is reported (positive log2FC = higher here)."),
        row("condition_2", "Reference / control", "Baseline group."),
        row("condition_identity", "Restrict to cells of", "Compare within one cluster or cell type (Within cluster / cell type), or all cells."),
        row("condition_method", "Inference method", "<b>Exploratory cell-level</b> Wilcoxon test (any design) or replicate-aware <b>edgeR pseudobulk</b> (needs at least two biological replicates per condition)."),
        row("condition_min_pct", "Minimum fraction expressing / log2 fold-change", paste0("Cell-level test filters (reference run: ", v("condition_min_pct"), " / ", v("condition_logfc"), ").")),
        row("condition_sample_col", "Biological replicate ID", "Replicate column for pseudobulk."),
        row("condition_block_col", "Optional batch or paired-donor adjustment", "Pseudobulk: adds batch or donor to the design."),
        row("condition_min_cells", "Minimum cells per replicate", "Replicates with fewer cells are left out of pseudobulk."))),
      h("Output files"),
      files(fig("Condition_DE_volcano", "log2 fold-change (numerator vs reference) against -log10 adjusted P."),
            fig("Condition_spatial_map", "The conditions at each cell's position."),
            tab("Condition_DE_results", paste0(markers_cols, " and the contrast.")),
            tab("Condition_cell_counts", "Cells per sample and condition."),
            c("Pseudobulk_*", "Figure, CSV", "Pseudobulk only: replicate expression profiles (PCA), replicate diagnostics, raw counts summed by replicate, fitted design and settings. These boxes appear only when each compared condition has two or more replicates.")),
      res("condition"),
      davis_man_tip("With one sample per condition (the reference data set) the cell-level test is exploratory: cells of one tissue section are not independent replicates."),
      davis_man_time(t("condition"))),

    # ---------------- 10. Spatial images ----------------------------------------------
    sec("10. Spatial Images", icon_name = "image",
      io("the loaded cells with their centroids; the image, transform, polygons and molecules when they were loaded; any grouping made by the other pages."),
      shot("spatial", "Spatial Images - layers, crop and the image / cell / molecule overlay."),
      davis_man_params(list(
        row("spatial_channel", "Image channel", "Morphology channel or sample image drawn under the cells (DAPI, membrane ...)."),
        row("spatial_group", "Color cells by", "Clusters, cell types, niches, domains, pseudotime ..."),
        row("spatial_feature", "Or color by gene", "Expression of one gene instead of a grouping."),
        row("molecule_genes", "Molecule overlay genes", "Transcript positions of up to a few genes."),
        row("show_image", "Show spatial image / polygons", "Image under the cells and segmentation outlines."),
        row("image_opacity", "Image opacity / centroid size", "Display only."),
        row("spatial_labels", "Show group / cluster labels; Dark spatial canvas", "Display only."),
        c("Crop / ROI (microns)", "X / Y minimum and maximum: zoom to a window of the section; the full section is the default.", ""))),
      h("Output files"),
      files(fig("Spatial_explorer", "The overlay as drawn (image, cells or polygons, molecules)."),
            tab("Spatial_cell_metadata", "One row per cell: every metadata column, including the centroid coordinates.")),
      res("spatial", cols = 1),
      davis_man_time(paste(t("spatial"), "per render (the image and polygons are what takes the time)."))),

    # ---------------- 11. ROI -------------------------------------------------------
    sec("11. Interactive ROI", icon_name = "draw-polygon",
      pp("Draw a lasso or a box on one tissue section, inspect the selected cells (their positions, their place on the UMAP) ",
         "and save them under a region label; saved regions become a metadata column usable by every page (for example as ",
         "the region of Spatial Gradients)."),
      io("the cells with their centroids (and the UMAP once Clustering has run)."),
      shot("roi", "Interactive ROI - lasso or box selection on a section."),
      davis_man_params(list(
        c("Tissue section / Color by / Or color by gene", "Section drawn and the grouping or gene used to colour it.", ""),
        c("Show registered morphology; Maximum interactive cells", "Image under the cells; cells drawn in the interactive plot (a sample above this, for speed).", ""),
        c("Region label; Save region", "Name of the selected cells; saving adds them to the region column.", ""),
        c("Region composition by; Saved region (remove)", "Grouping summarised per region; remove a saved region.", ""))),
      h("Output files"),
      files(fig("ROI_spatial", "The selected cells in their spatial context."),
            fig("ROI_UMAP", "The selected cells on the UMAP."),
            fig("ROI_saved_regions_map, ROI_saved_region_composition", "All saved regions on the tissue, and their composition by the chosen grouping."),
            tab("ROI_selected_cells", "The current selection with every metadata column."),
            tab("ROI_saved_region_cells", "Cells of the saved regions: region, sample, condition, cluster, cell type, centroid, area and counts."),
            tab("ROI_saved_region_composition", "Per region and group: cells, cells in the region, percent of the region and sections.")),
      pp(shiny::HTML(paste0("Saved regions are stored in ", col("roi"), "."))),
      res("roi"),
      davis_man_time("Instant to a few seconds per selection.")),

    # ---------------- 12. Spatial statistics -----------------------------------------
    sec("12. Spatial Statistics", icon_name = "map",
      io("the normalized data with the cell centroids; Ripley's L also needs a grouping (clusters, cell types or condition)."),
      shot("spstats", "Spatial Statistics - spatial autocorrelation (Moran's I or Geary's C) and Ripley's L."),
      davis_man_params(list(
        row("autocorr_method", "Method", "<b>Moran's I</b> (global autocorrelation; I &gt; 0: neighbours alike) or <b>Geary's C</b> (more sensitive to local differences; C &lt; 1: neighbours alike). One box, one figure and one table for the chosen method; both go into the ZIP when both were run."),
        row("moran_k", "Spatial neighbors", "k of the centroid nearest-neighbour graph."),
        row("moran_perm", "Permutations", "Permutations for the empirical P value (99 gives P &gt;= 0.01; 999 for publication)."),
        row("moran_genes", "Maximum genes", "Most variable genes tested."),
        row("moran_style", "Spatially variable gene plot", "Bar, dot, lollipop, significance, expression or top-gene map (display only)."),
        row("ripley_group", "Ripley's L: cell groups", "Groups tested for clustering (L(r) - r above the envelope) or dispersion (below)."),
        row("ripley_sim", "Random relabellings for the envelope", "Simulations for the envelope."),
        row("ripley_max_cells", "Maximum cells per section", "Cells sampled per section for Ripley's L (speed)."))),
      h("Output files"),
      files(fig("Spatially_variable_genes", "Top spatially autocorrelated genes in the chosen style (Moran_bar, Moran_dot, Moran_lollipop: the other styles)."),
            fig("Moran_spatial", "Expression of the top genes on the tissue."),
            fig("Geary_top_genes", "Geary's C of the top genes (when Geary's C was run)."),
            fig("Ripley_L", "L(r) - r against the radius per group, with the random-labelling envelope."),
            tab("Spatial_autocorrelation_results, Moran_I_results", "One row per gene: Moran's I, P value, FDR (BH) and mean expression."),
            tab("Geary_C", "One row per gene: Geary's C, P value and FDR (when run)."),
            tab("Ripley_L", "Per sample, group and radius: cells, L(r) - r and the envelope (low / high).")),
      res("spstats", cols = 3),
      davis_man_time(paste("Moran's I", t("moran"), ", Geary's C", t("geary"), ", Ripley's L", t("ripley"), "in the reference run (", v("moran_perm"), "permutations of", v("moran_genes"), "genes)."))),

    # ---------------- 13. Niches -----------------------------------------------------
    sec("13. Neighborhoods and Niches", icon_name = "people-group",
      io("the clustered or annotated data with the cell centroids."),
      shot("niches", "Neighborhoods and Niches - niche settings and the permutation test."),
      davis_man_params(list(
        row("niche_group", "Neighborhood labels", "Grouping counted around each cell (clusters or cell types)."),
        row("niche_k", "Neighbors per cell", "Spatial neighbours forming a cell's neighbourhood."),
        row("niche_n", "Number of niches", "k-means clusters of the neighbourhood compositions."),
        row("neighborhood_group", "Cell grouping (permutation test)", "Groups whose co-location is tested."),
        row("neighborhood_k", "Neighbors per cell (permutation test)", "k of the neighbour graph of the test."),
        row("neighborhood_permutations", "Permutations", "Label permutations within each sample for the interaction test."),
        row("neighborhood_seed", "Random seed", "Makes the permutations reproducible."))),
      h("Output files"),
      files(fig("Spatial_niches", "Niches at each cell's position."),
            fig("Niche_composition", "Share of each cell group in each niche."),
            fig("Neighborhood_enrichment_heatmap", "z score (or log2 enrichment) of each pair of groups: positive = neighbours more often than by chance."),
            tab("Niche_assignments", "One row per cell: niche and its label."),
            tab("Neighborhood_enrichment_results", "Per sample and pair of groups: observed and expected neighbour edges, z score, log2 enrichment, P value, FDR, cells, k, permutations and seed.")),
      pp(shiny::HTML(paste0("Niches are stored in ", col("niche"), "."))),
      res("niches", cols = 3),
      davis_man_time(paste("Niches", t("niches"), ", permutation test", t("neighborhood"), "."))),

    # ---------------- 14. Domains ----------------------------------------------------
    sec("14. Spatial Domains", icon_name = "layer-group",
      io("the normalized data with the cell centroids (several sections are aligned when chosen)."),
      shot("domains", "Spatial Domains - BANKSY settings, domain maps and composition."),
      davis_man_params(list(
        row("domain_method", "Method", "BANKSY (Bioconductor) or the built-in BANKSY-style method (no extra package)."),
        row("domain_lambda", "Neighbourhood weight lambda", "0.2 finds cell types, 0.8 finds tissue domains."),
        row("domain_k", "Spatial neighbours (k_geom)", "Neighbourhood size."),
        row("domain_npcs", "Principal components", "PCs of the neighbourhood-augmented matrix."),
        row("domain_resolution", "Resolution", "Higher gives more domains."),
        row("domain_genes", "Genes used", "Most variable genes entering the method."),
        row("domain_integrate", "Align tissue sections with Harmony", "For several sections."),
        row("domain_composition_by", "Composition by", "Grouping summarised per domain (display only)."))),
      h("Output files"),
      files(fig("Spatial_domains", "Domains at each cell's position."),
            fig("Spatial_domains_UMAP", "Domains on the UMAP."),
            fig("Domain_composition", "Share of each cluster / cell type in each domain."),
            tab("Domain_markers", paste0(markers_cols, " (the domain).")),
            tab("Domain_size_per_sample", "Cells of each domain per sample and in total.")),
      pp(shiny::HTML(paste0("Domains are stored in ", col("domain"), "."))),
      res("domains", cols = 3),
      davis_man_time(t("domains"))),

    # ---------------- 15. Gradients --------------------------------------------------
    sec("15. Spatial Gradients", icon_name = "arrows-left-right-to-line",
      io("the cell centroids and a region: a cluster, cell type, domain, niche or saved ROI."),
      shot("gradients", "Spatial Gradients - region, distance range and the expression profiles."),
      davis_man_params(list(
        row("gradient_group_by", "Region defined by", "<b>Seurat cluster</b> by default; also cell types, domains, niches or ROI labels."),
        row("gradient_anchors", "Region group(s)", "The group(s) forming the region; the first group is preselected."),
        row("gradient_max_dist", "Maximum distance (um)", "Cells farther from the region are not used. 200 um is a good start."),
        row("gradient_bins", "Distance bins", "Bins of the profile plot."),
        row("gradient_genes", "Genes tested", "Most variable genes tested (Spearman correlation with distance, BH FDR)."),
        row("gradient_top", "Genes in the profile plot", "Top genes drawn."),
        c("Gene", "Gene drawn on the gradient map (display only).", ""))),
      h("Output files"),
      files(fig("Gradient_profiles", "Mean expression of the top genes in each distance bin from the region."),
            fig("Gradient_distance_map", "Distance of each cell to the region."),
            fig("Gradient_gene_map", "The chosen gene on the tissue."),
            tab("Gradient_genes", "One row per gene: Spearman r with distance, P value, FDR and direction (up / down away from the region).")),
      res("gradients", cols = 3),
      davis_man_time(t("gradients"))),

    # ---------------- 16. Subclustering --------------------------------------------
    sec("16. Subclustering", icon_name = "sitemap",
      pp("Re-cluster selected clusters or cell types on their own variable genes, then give the subclusters cell types. ",
         "The labels can be saved to the object and used by every other page."),
      io("the clustered (and, when run, annotated) data; the cells of the selected clusters or cell types."),
      shot("subcluster", "Subclustering - groups, settings, annotation of the subclusters and the subcluster UMAP and tissue."),
      h("Subclustering settings"),
      davis_man_params(list(
        row("subcluster_group_by", "Subcluster cells of", "<b>Seurat cluster</b> by default, or annotated cell types."),
        row("subcluster_groups", "Clusters / cell types to subcluster", "The first cluster is preselected; choose one or more."),
        row("subcluster_method", "Normalization of the subset", "LogNormalize or SCTransform of the subset."),
        row("subcluster_nfeatures", "Variable features / Principal components", paste0("Of the subset (reference run: ", v("subcluster_nfeatures"), " / ", v("subcluster_npcs"), ").")),
        row("subcluster_dims", "PC dimensions / Nearest neighbors", paste0("Neighbour graph of the subset (reference run: ", v("subcluster_dims"), " / ", v("subcluster_k"), ").")),
        row("subcluster_resolution", "Resolution / Clustering algorithm", "Of the subset clustering."),
        row("subcluster_column", "Metadata column name", "Column created by Save subcluster labels."))),
      h("Annotate subclusters (cell types)"),
      davis_man_params(list(
        row("subannot_method", "Method", "SingleR, GPTCelltype, marker signatures or manual labels (<code>S0: label</code>)."),
        row("subannot_reference", "SingleR reference", "As on Cell Annotation."),
        c("GPTCelltype: species, tissue, top marker genes, API key, consent", "As on Cell Annotation; an empty tissue uses the tissue of Cell Annotation.", ""),
        c("Save subcluster labels", "Adds the metadata column (and <i>name</i>_cell_type when annotated).", ""))),
      h("Output files"),
      files(fig("Subcluster_UMAP, Subcluster_spatial", "Subclusters on their own UMAP and on the tissue."),
            fig("Subcluster_marker_dotplot", "Top markers of each subcluster."),
            fig("Subcluster_cell_types_UMAP, Subcluster_cell_types_spatial", "Cell types of the subclusters on the UMAP and on the tissue."),
            tab("Subcluster_markers", paste0(markers_cols, " (the subcluster).")),
            tab("Subcluster_abundance", "Cells of each subcluster per sample and in total."),
            tab("Subcluster_cell_types", "One row per subcluster: cell type, cells and method.")),
      res("subcluster", cols = 3),
      davis_man_time(paste(t("subcluster"), "for subclustering;", t("subannot"), "for the cell types of the subclusters."))),

    # ---------------- 17. Trajectory -------------------------------------------------
    sec("17. Trajectory and Pseudotime Analysis", icon_name = "route",
      io("the UMAP of Clustering and UMAP, with clusters or cell types as groups (Monocle 3)."),
      shot("trajectory", "Trajectory and Pseudotime Analysis - the four steps."),
      davis_man_params(list(
        row("trajectory_group", "1. Select the cell type method", "Clusters or cell types as Monocle's groups."),
        row("trajectory_k", "Neighbours for Monocle partitions", "k used to split the cells into partitions."),
        row("trajectory_partition", "use_partition / close_loop", paste0("Learn one graph per partition; allow loops (reference run: ", v("trajectory_partition"), " / ", v("trajectory_close_loop"), ").")),
        row("trajectory_max_nodes", "Maximum principal graph nodes", "0 = automatic; lower it (for example 150) if memory runs out."),
        c("label_groups_by_cluster, label_branch_points, label_roots, label_leaves", "Labels of the trajectory and pseudotime plots (display only).", ""),
        row("trajectory_root", "2. Root cluster", "Start of the pseudotime."),
        row("trajectory_neighbor_graph", "3. neighbor_graph", "Principal graph or KNN for graph_test (Moran's I of each gene along the trajectory)."),
        row("trajectory_n_genes", "4. No. of genes to display", "Top changing genes, or a list entered in <i>Enter your genes for plotting</i>."))),
      h("Output files"),
      files(fig("Trajectory_plot", "The principal graph on the UMAP with branch points, roots and leaves."),
            fig("Trajectory_cells_in_pseudotime, Trajectory_pseudotime_UMAP", "Cells coloured by pseudotime."),
            fig("Trajectory_pseudotime_by_cluster", "Pseudotime of each cluster / cell type."),
            fig("Trajectory_pseudotime_spatial", "Pseudotime on the tissue."),
            fig("Trajectory_top_genes_UMAP, Trajectory_top_genes_spatial, Trajectory_top_genes_trend", "The top changing genes on the UMAP, on the tissue and along pseudotime."),
            tab("Pseudotime_values", paste0("One row per cell: pseudotime (", pre, "_pseudotime and the raw Monocle value), reachable, partition, root, cluster, cell type, sample and condition.")),
            tab("Trajectory_genes", "One row per gene: Moran's I, test statistic, P value, q value, status and the neighbour graph used.")),
      res("trajectory"),
      davis_man_time(paste("Learn", t("traj_learn"), ", order", t("traj_order"), ", find genes", t("traj_genes"), "."))),

    # ---------------- 18. Communication -----------------------------------------------
    sec("18. Cell-Cell Communication", icon_name = "comments",
      io("the clustered or annotated data with the cell centroids; CellChatDB (CellChat v2, spatial mode) for the chosen organism."),
      shot("communication", "Cell-Cell Communication - CellChat, the signaling pathway views and the ligand-receptor screen."),
      h("CellChat"),
      davis_man_params(list(
        row("lr_group", "Select the cell type method", "Groups that send and receive signals."),
        row("lr_exclude_unassigned", "Leave out 'Unassigned' cells", "Cells without a cell type are not used."),
        row("lr_organism", "Organism", "CellChatDB human or mouse."),
        row("lr_thresh_pc", "Threshold of the percent of cells expressed / of log fold change", "Filters of the over-expressed genes (0 keeps all)."),
        row("lr_thresh_p", "Threshold of p-values", "Interactions kept."),
        row("lr_mean_method", "Average expression per group", "truncatedMean (trim 0.1; lower it for sparse panels) or triMean."),
        row("lr_distance_use", "distance.use / scale.distance", "Weigh the communication probability by the distance between groups."),
        row("lr_interaction_range", "Maximum interaction length (um)", "Spatial constraint of CellChat v2."),
        row("lr_contact_dependent", "contact.dependent / Contact range (um)", "Centre-to-centre distance for contact-dependent signalling."),
        row("lr_min_cells", "Minimum cells in each cell group", "Smaller groups are left out."),
        row("lr_pattern_k", "Communication pattern k-value", "Number of outgoing / incoming patterns."),
        c("Significant signaling pathway / Show label", "Pathway drawn in the pathway views (display only).", ""))),
      h("Ligand-receptor screen"),
      davis_man_params(list(
        row("lrs_source", "Ligand-receptor pairs", "CellChatDB, built-in curated pairs or your CSV; a fast panel-aware score of ligand x receptor x neighbourhood."),
        row("lrs_group", "Cell groups", "Groups scored as senders and receivers."),
        row("lrs_category", "CellChatDB category", "Secreted, ECM-receptor, cell-cell contact or all protein interactions."),
        row("lrs_k", "Spatial neighbors / Minimum cells per group", paste0("Neighbourhood of the screen (reference run: ", v("lrs_k"), " / ", v("lrs_min_cells"), ").")))),
      h("Output files"),
      files(fig("CellChat_interactions_count, CellChat_interactions_weight", "Number and strength of interactions between groups (circle plots)."),
            fig("CellChat_interaction_heatmap, CellChat_signaling_roles, CellChat_communication_patterns", "Interaction heatmap, sender / receiver roles and outgoing / incoming patterns."),
            fig("CellChat_pathway_spatial, _circle, _chord, _heatmap, _hierarchy, _bubble, _contribution, _gene_expression", "Views of the selected pathway."),
            fig("LR_screen", "Ligand-receptor screen scores in the chosen style."),
            tab("CellChat_interactions", "One row per significant interaction: source, target, ligand, receptor, probability, P value, interaction, pathway, annotation and evidence."),
            tab("CellChat_pathway_interactions", "The same for the selected pathway."),
            tab("CellChat_significant_pathways", "One row per pathway: annotation, ligand-receptor pairs, significant links, total probability, top sender and receiver."),
            tab("LR_screen_scores", "Per source, target and pair: ligand and receptor means, spatial adjacency and score."),
            tab("LR_screen_pair_coverage", "Each pair and whether the panel measures its ligand and receptor."),
            c("Cell Cell Communication Pathways/", "Figures, CSV", "Every significant pathway: its views and CellChat_&lt;PATHWAY&gt;_interactions.csv.")),
      res("communication", cols = 3),
      davis_man_time(paste("CellChat", t("cellchat"), ", ligand-receptor screen", t("lrscreen"), "."))),

    # ---------------- 19. Network ----------------------------------------------------
    sec("19. Gene Network", icon_name = "diagram-project",
      io("the normalized expression of the most variable genes."),
      shot("network", "Gene Network - co-expression graph."),
      davis_man_params(list(
        row("network_genes", "Most variable genes", "Genes in the network."),
        row("network_threshold", "Absolute Spearman correlation", "Edges kept above this correlation."))),
      h("Output files"),
      files(fig("Gene_network", "Co-expression graph: genes as nodes, edges coloured by the sign of the correlation."),
            tab("Gene_network_edges", "One row per edge: source gene, target gene and Spearman correlation.")),
      res("network", cols = 1),
      davis_man_time(t("network"))),

    # ---------------- 20. Enrichment --------------------------------------------------
    sec("20. GO Enrichment, GSEA and Pathway Analysis", icon_name = "flask",
      pp("All three pages test the measured panel (the background is the panel's genes, not the genome). GO Enrichment and ",
         "Pathway Analysis use <b>all significant positive markers</b> of each selected cluster (Marker genes used = 0); GSEA ranks ",
         "every gene by its fold change. A gene set needs at least <b>3</b> panel genes."),
      io("the clustered or annotated data: the markers of each selected identity against the rest are computed on the page; offline gene-set caches (MSigDB) or org.Hs/Mm.eg.db for GO."),
      shot("enrichment", "GO Enrichment, GSEA and Pathway Analysis - settings and the Visualization list."),
      davis_man_params(list(
        row("enrich_identity_source", "Identity source", "Seurat clusters, cell types or another grouping."),
        row("enrich_identities", "Clusters / identities", "One or several clusters; each is tested against the rest."),
        row("enrich_species", "Organism", "Human or mouse."),
        row("enrich_ontology", "GO ontology", "BP, MF, CC or ALL."),
        row("enrich_top_genes", "Marker genes used (0 = all significant markers)", "0 uses every marker with adjusted P below the cut; a number keeps the strongest only."),
        row("enrich_marker_fdr", "Marker adjusted-P cutoff (ORA)", "Markers entering the over-representation test."),
        row("enrich_p_cutoff", "Enrichment nominal P / adjusted-P (FDR) cutoff", paste0("Terms reported (reference run: ", v("enrich_p_cutoff"), " / ", v("enrich_fdr_cutoff"), ").")),
        row("enrich_min_size", "Minimum / maximum panel genes per gene set", paste0("3: smaller sets cannot be tested meaningfully (reference run: ", v("enrich_min_size"), " / ", v("enrich_max_size"), ").")),
        row("enrich_min_pct", "DE minimum expressing fraction; Cells per identity (0 = all)", "Marker test filter; subsample large identities for speed."),
        row("enrich_seed", "Random seed", "Reproducible subsampling and GSEA permutations."),
        row("gsea_collection", "GSEA gene-set collection", "Hallmark, GO, KEGG, Reactome or WikiPathways (cached MSigDB)."),
        row("pathway_database", "Pathway database", "KEGG, Reactome, WikiPathways or Hallmark."),
        c("Visualization; Result identity; Enriched term", "Dot, bar, lollipop, enrichment map, gene-concept networks, heatmap, UpSet, tree, GO hierarchy, ridge, running score, GSEA table, expression boxplot; the identity and term of the detailed plots (display only).", ""))),
      h("Output files"),
      files(fig("GO_enrichment, GSEA, Pathway_analysis", "The chosen visualization of the enriched terms / gene sets."),
            tab("GO_enrichment_results, Pathway_analysis_results", "One row per identity and term: library, ID, Description, GeneRatio, BgRatio, RichFactor, FoldEnrichment, z score, P value, adjusted P, q value, genes (geneID) and Count."),
            tab("GSEA_results", "One row per identity and gene set: setSize, enrichmentScore, NES, P value, adjusted P, q value, rank, leading edge and core enrichment genes."),
            tab("enrich_diagnostics, gsea_diagnostics, pathway_diagnostics", "One row per identity: enriched terms, status (complete / no significant terms / failed), detail and panel genes."),
            c("GO ORA Variants/, GSEA Variants/, PATHWAY ORA Variants/", "Figures", "Every visualization style for every tested identity.")),
      res("enrichment", cols = 3),
      davis_man_time(paste("GO", t("go"), ", GSEA", t("gsea"), ", pathway analysis", t("pathway"), "per run."))),

    # ---------------- 21. Activity --------------------------------------------------
    sec("21. Pathway and TF Activity", icon_name = "bolt",
      io("the normalized expression; decoupleR networks (PROGENy, CollecTRI / DoRothEA, Hallmark) for the organism, or your own gene signature."),
      shot("activity", "Pathway and TF Activity - decoupleR settings, heatmap and activity maps."),
      davis_man_params(list(
        row("activity_type", "Activity", "PROGENy pathways, CollecTRI/DoRothEA TFs, Hallmark sets or your signature (Genes of my signature)."),
        row("activity_species", "Organism", "Human or mouse."),
        row("activity_method", "decoupleR method", "ulm (default), mlm or wmean."),
        row("activity_max", "Maximum activities kept", "Most variable activities kept."),
        c("Summarize by; Activities to map", "Grouping of the heatmap and the activities drawn on the tissue and UMAP (display only).", ""))),
      h("Output files"),
      files(fig("Activity_heatmap", "Mean activity of each pathway / TF per group."),
            fig("Activity_spatial, Activity_UMAP", "Activity scores on the tissue and on the UMAP."),
            tab("Activity_mean_per_group", "One row per group: cells and the mean score of each activity.")),
      res("activity", cols = 3),
      davis_man_tip("Targeted panels of 300-500 genes cover few footprint genes, so activities are most reliable on 5K panels."),
      davis_man_time(t("activity"))),

    # ---------------- 22. Run Log / Bulk / Session ------------------------------------
    sec("22. Run Log", icon_name = "terminal",
      shot("runlog", "Run Log - progress bar, live console and run history."),
      pp("The live progress bar and console of the running step, <b>Cancel running analysis</b>, the run history with each ",
         "step's settings and duration (the times on this page come from it) and the downloadable log."),
      h("Output files"),
      files(c("Run Log/run-log.csv", "Table (CSV)", "One row per step: run ID, start and finish time, section, action, status, duration, parameters and message."),
            c("CONSOLE_LOG.txt", "Text", "The console output of every step.")),
      davis_man_time("Instant.")),
    sec("23. Bulk Downloads", icon_name = "file-zipper",
      shot("downloads", "Bulk Downloads - image format, resolution and the ZIP."),
      io("every completed step of the session."),
      davis_man_params(list(
        row("bulk_image_format", "Image format", "Format of every figure in the ZIP: JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS."),
        row("bulk_image_dpi", "Image resolution (dpi)", "72-600 for the raster formats; each figure keeps its fitted size."),
        row("bulk_all_variants", "Also include every plot style and labeled / unlabeled variant", "Adds the Variants folders (UMAP and tissue split by sample and condition, every gene-plot and enrichment style); large term lists give many files."),
        c("Processed Seurat object", paste0("Prepare and download the <b>.rds</b> object; load it again with Resume saved ", A, " RDS."), ""),
        c("Per-cell data", "AnnData (.h5ad), 10x matrices (.mtx.gz) and / or a cell table (.csv), zipped.", ""))),
      h("Output files"),
      files(c(paste0(A, "_all_results_&lt;date&gt;.zip"), "ZIP", "One folder per menu page with its figures and tables (named as in the sections above)."),
            c("RUN_REPORT.txt, EXPORT_LOG.txt", "Text", "Settings and duration of every step; what was exported and any figure that could not be drawn."),
            c("Session Info/Analysis_parameters.csv, Package_versions.csv, session-info.txt", "CSV, text", "Every input value, the R package versions and sessionInfo()."),
            c(paste0(A, "_object_&lt;date&gt;.rds"), "RDS", "The processed Seurat object."),
            c("per-cell ZIP: .h5ad, matrix.mtx.gz + features.tsv.gz + barcodes.tsv.gz, cells.csv", "AnnData, 10x, CSV", "Counts, normalized data, metadata, embeddings and spatial coordinates for Python and other tools.")),
      davis_man_time("1-10 min for the ZIP, depending on how many pages were run and the image format.")),
    sec("24. Session Info and Troubleshooting", icon_name = "screwdriver-wrench",
      davis_man_params(list(
        c("A page is locked", "Run the step it needs first (the sidebar shows the lock until then).", ""),
        c("The app closed", "A session idle for 24 hours is closed and the page says so; reload it to start again.", ""),
        c("A sample ZIP is refused", "Each ZIP needs one count table and one cell metadata table named as in section 0; the message names the files it found.", ""),
        c("Saved object not accepted", paste("Any Seurat object with counts and cell positions loads: its counts assay becomes the", P,
                                             "assay and missing sample / condition columns are filled in."), ""),
        c("Out of memory", "Lower Spatial Statistics genes/permutations, use sketch clustering, or set fewer cells per identity on the enrichment pages.", ""),
        c("Reporting a problem", "Send the Run Log download, Session Info and EXPORT_LOG.txt from a bulk export.", ""))))
  )
}
