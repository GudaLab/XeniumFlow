# Cell-cell communication with CellChat (spatial) -----------------------------
#
# Same workflow and figures as VisiumFlow "Cell-cell communication":
#   createCellChat(datatype = "spatial") -> subsetData -> identifyOverExpressedGenes
#   -> identifyOverExpressedInteractions -> smoothData (PPI) -> computeCommunProb
#   (distance / contact constraints) -> filterCommunication -> computeCommunProbPathway
#   -> aggregateNet -> netAnalysis_computeCentrality -> communication patterns.
# Coordinates are Xenium cell centroids in microns (ratio = 1). The CellChat
# object is kept as the result; figures are drawn from it on demand.

XS_CELLCHAT_GROUPS <- c("Seurat clusters" = "seurat_clusters",
                        "Annotated cell types" = "xs_cell_type",
                        "Spatial niches" = "xs_niche",
                        "Saved ROI labels" = "xs_roi")

xs_cellchat_available <- function() {
  requireNamespace("CellChat", quietly = TRUE) &&
    "spatial.factors" %in% names(formals(CellChat::createCellChat))
}

xs_cellchat_require <- function() {
  if (!requireNamespace("CellChat", quietly = TRUE))
    stop("Cell-cell communication needs the CellChat package (version 2 or later). Install it with ",
         "remotes::install_github('jinworks/CellChat') and restart XeniumFlow.", call. = FALSE)
  if (!"spatial.factors" %in% names(formals(CellChat::createCellChat)))
    stop("The installed CellChat is too old for spatial data. Update it with ",
         "remotes::install_github('jinworks/CellChat') and restart XeniumFlow.", call. = FALSE)
  for (p in c("NMF", "ggalluvial", "circlize", "ComplexHeatmap"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("CellChat needs the '", p, "' package. Install it and restart XeniumFlow.", call. = FALSE)
  invisible(TRUE)
}

# Cell group labels for CellChat. Seurat clusters are named "Cluster0", ... as in
# VisiumFlow (CellChat expects non-numeric group names).
xs_cellchat_labels <- function(md, group_by, exclude_unassigned = TRUE) {
  if (!group_by %in% names(md)) stop("The grouping '", group_by, "' is not available. Run that step first.")
  x <- as.character(md[[group_by]])
  lev <- xs_natural_levels(md[[group_by]])
  if (identical(group_by, "seurat_clusters")) {
    x <- paste0("Cluster", x); lev <- paste0("Cluster", lev)
  }
  drop <- is.na(x) | !nzchar(trimws(x))
  if (isTRUE(exclude_unassigned)) drop <- drop | x %in% c("Unassigned", "Unknown", "Cluster")
  x[drop] <- NA_character_
  factor(x, levels = intersect(lev, unique(x[!drop])))
}

# Half the median nearest-neighbour distance of each section (CellChat 'tol').
xs_cellchat_tolerance <- function(xy, samples) {
  vapply(levels(samples), function(s) {
    rows <- which(samples == s)
    if (length(rows) < 3L) return(5)
    take <- if (length(rows) > 20000L) rows[unique(round(seq(1, length(rows), length.out = 20000L)))] else rows
    nn <- tryCatch(RANN::nn2(xy[rows, , drop = FALSE], xy[take, , drop = FALSE], k = 2)$nn.dists[, 2],
                   error = function(e) NULL)
    if (!length(nn) || !is.finite(stats::median(nn))) return(5)
    min(max(stats::median(nn) / 2, 2.5), 15)
  }, numeric(1))
}

xs_cellchat_scalar <- function(x, default, lower = -Inf, upper = Inf) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) != 1L || !is.finite(x)) x <- default
  min(upper, max(lower, x))
}

xs_cellchat_run <- function(obj, group_by = "seurat_clusters", species = "mouse",
                            thresh_pc = 0, thresh_fc = 0, thresh_p = 0.05,
                            mean_method = "truncatedMean", trim = 0.1,
                            distance_use = FALSE, scale_distance = 0.1,
                            interaction_range = 250, contact_dependent = TRUE,
                            contact_range = 10, min_cells = 10, pattern_k = 2,
                            exclude_unassigned = TRUE, progress = NULL) {
  xs_cellchat_require()
  report <- function(label, fraction) if (is.function(progress)) progress(label, fraction)
  if (requireNamespace("pbapply", quietly = TRUE)) {
    old_pb <- pbapply::pboptions(type = "none"); on.exit(pbapply::pboptions(old_pb), add = TRUE)
  }
  md <- obj[[]]
  if (!all(c("center_x", "center_y") %in% names(md)))
    stop("Cell-cell communication needs cell centroids (center_x, center_y).")
  species <- tolower(species %||% "mouse")
  species <- if (grepl("^h", species)) "human" else "mouse"
  mean_method <- match.arg(mean_method, c("triMean", "truncatedMean", "thresholdedMean", "median"))
  trim <- xs_cellchat_scalar(trim, 0.1, 0, 0.45)
  thresh_pc <- xs_cellchat_scalar(thresh_pc, 0, 0, 1)
  thresh_fc <- xs_cellchat_scalar(thresh_fc, 0, 0)
  thresh_p <- xs_cellchat_scalar(thresh_p, 0.05, 0, 1)
  interaction_range <- xs_cellchat_scalar(interaction_range, 250, 1, 5000)
  contact_range <- xs_cellchat_scalar(contact_range, 10, 1, 1000)
  scale_distance <- xs_cellchat_scalar(scale_distance, 0.1, 1e-6, 10)
  min_cells <- as.integer(xs_cellchat_scalar(min_cells, 10, 1))
  pattern_k <- as.integer(xs_cellchat_scalar(pattern_k, 2, 1, 20))
  distance_use <- isTRUE(as.logical(distance_use))
  contact_dependent <- isTRUE(as.logical(contact_dependent))

  report("Prepare cell groups and coordinates", .03)
  labels <- xs_cellchat_labels(md, group_by, exclude_unassigned)
  keep <- !is.na(labels)
  if (nlevels(droplevels(labels[keep])) < 2L)
    stop("CellChat needs at least two cell groups with cells; choose another grouping.")
  cells <- colnames(obj)[keep]
  labels <- droplevels(labels[keep])
  samples <- if ("sample" %in% names(md)) as.character(md[cells, "sample"]) else rep("Sample", length(cells))
  samples[is.na(samples) | !nzchar(samples)] <- "Sample"
  samples <- factor(samples, levels = xs_natural_levels(samples))
  xy <- as.matrix(md[cells, c("center_x", "center_y")])
  if (any(!is.finite(xy))) stop("Some cells have missing centroids; reload the data.")
  # CellChat draws column 2 horizontally and column 1 top-to-bottom, so (y, x)
  # gives the Xenium Explorer orientation. Distances do not depend on the order.
  coordinates <- cbind(y = xy[, 2], x = xy[, 1]); rownames(coordinates) <- cells
  tol <- xs_cellchat_tolerance(xy, samples)
  spatial_factors <- data.frame(ratio = rep(1, nlevels(samples)), tol = unname(tol),
                                row.names = levels(samples))
  data <- xs_get_data(obj)[, cells, drop = FALSE]
  meta <- data.frame(labels = labels, samples = samples, row.names = cells)

  report("Create the CellChat object", .08)
  cc <- suppressWarnings(CellChat::createCellChat(object = data, meta = meta, group.by = "labels",
    datatype = "spatial", coordinates = coordinates, spatial.factors = spatial_factors))
  rm(data); gc(verbose = FALSE)
  db_env <- new.env()
  utils::data(list = paste0(c("CellChatDB.", "PPI."), species), package = "CellChat", envir = db_env)
  cc@DB <- get(paste0("CellChatDB.", species), envir = db_env)

  report("Subset signaling genes and find over-expressed genes", .14)
  cc <- CellChat::subsetData(cc)
  if (!nrow(cc@data.signaling))
    stop("None of the CellChatDB ", species, " ligand or receptor genes are in this gene panel.")
  cc <- CellChat::identifyOverExpressedGenes(cc, thresh.pc = thresh_pc, thresh.fc = thresh_fc,
    thresh.p = thresh_p, do.fast = requireNamespace("presto", quietly = TRUE))
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  n_lr <- if (is.null(cc@LR$LRsig)) 0L else nrow(cc@LR$LRsig)
  if (!n_lr)
    stop("No over-expressed ligand-receptor pairs were found (", nrow(cc@data.signaling),
         " signaling genes in the panel). Set the percent-expressed and logFC thresholds to 0 or use fewer, larger groups.")
  message("CellChat: ", nrow(cc@data.signaling), " signaling genes in the panel; ", n_lr,
          " over-expressed ligand-receptor pairs.")
  report("Smooth expression on the protein-protein interaction network", .22)
  cc <- CellChat::smoothData(cc, adj = get(paste0("PPI.", species), envir = db_env))

  report("Compute communication probabilities (spatially constrained)", .30)
  cc <- CellChat::computeCommunProb(cc, type = mean_method, trim = trim,
    distance.use = distance_use, scale.distance = if (distance_use) scale_distance else NULL,
    interaction.range = interaction_range, contact.dependent = contact_dependent,
    contact.range = contact_range)
  report("Filter communication and infer pathways", .78)
  cc <- CellChat::filterCommunication(cc, min.cells = min_cells)
  cc <- CellChat::computeCommunProbPathway(cc)
  if (!length(cc@netP$pathways)) {
    n_sig <- tryCatch(sum(cc@net$prob > 0 & cc@net$pval <= 0.05, na.rm = TRUE), error = function(e) NA)
    stop("CellChat found no significant signaling pathways (", n_sig, " significant ligand-receptor links). ",
         "Targeted Xenium panels contain few ligands and receptors: set the percent-expressed and logFC thresholds to 0, ",
         "use 'truncatedMean' with a lower trim (for example 0.05), lower the minimum cells, or use fewer, larger groups ",
         "(for example annotated cell types).", call. = FALSE)
  }
  # one significant pathway: keep netP$prob a group x group x pathway array
  if (length(cc@netP$pathways) == 1L && length(dim(cc@netP$prob)) == 2L)
    cc@netP$prob <- array(cc@netP$prob, dim = c(dim(cc@netP$prob), 1L),
                          dimnames = c(dimnames(cc@netP$prob), list(cc@netP$pathways)))
  cc <- CellChat::aggregateNet(cc)
  report("Signaling roles (network centrality)", .86)
  cc <- CellChat::netAnalysis_computeCentrality(cc, slot.name = "netP")
  report("Communication patterns", .92)
  notes <- character()
  for (pattern in c("outgoing", "incoming")) {
    cc <- tryCatch(xs_cellchat_patterns(cc, pattern, pattern_k), error = function(e) {
      notes <<- c(notes, paste0(tools::toTitleCase(pattern), " pattern analysis skipped: ", conditionMessage(e)))
      cc
    })
  }
  report("Interaction tables", .97)
  interactions <- CellChat::subsetCommunication(cc)
  list(
    cellchat = cc,
    interactions = interactions,
    pathways = xs_cellchat_pathway_table(cc, interactions),
    group_by = group_by, species = species, n_cells = length(cells), n_lr = n_lr,
    notes = notes,
    parameters = list(group_by = group_by, species = species, thresh_pc = thresh_pc,
      thresh_fc = thresh_fc, thresh_p = thresh_p, mean_method = mean_method, trim = trim,
      distance_use = distance_use, scale_distance = if (distance_use) scale_distance else NA,
      interaction_range = interaction_range, contact_dependent = contact_dependent,
      contact_range = contact_range, min_cells = min_cells, pattern_k = pattern_k,
      exclude_unassigned = isTRUE(exclude_unassigned), tol = round(tol, 2)),
    version = as.character(utils::packageVersion("CellChat"))
  )
}

# Communication patterns (NMF as in identifyCommunicationPatterns, with the
# VisiumFlow fallbacks: rank reduced to what the matrix supports, other NMF
# seeds/methods, then k-means). No heatmap is drawn here.
xs_cellchat_patterns <- function(object, pattern = c("outgoing", "incoming"), k = 2L) {
  pattern <- match.arg(pattern)
  scale_rows <- function(m) { d <- rowSums(m, na.rm = TRUE); d[!is.finite(d) | d == 0] <- 1; m / d }
  scale_cols <- function(m) { d <- colSums(m, na.rm = TRUE); d[!is.finite(d) | d == 0] <- 1; sweep(m, 2, d, "/") }
  prob <- object@netP$prob
  data0 <- apply(prob, if (pattern == "outgoing") c(1, 3) else c(2, 3), sum)
  if (is.null(dim(data0))) data0 <- matrix(data0, ncol = 1, dimnames = list(dimnames(prob)[[1]], dimnames(prob)[[3]]))
  mx <- apply(data0, 2, function(x) max(x, na.rm = TRUE)); mx[!is.finite(mx) | mx == 0] <- 1
  data0 <- sweep(data0, 2, mx, "/")
  data <- data0[rowSums(data0, na.rm = TRUE) != 0, , drop = FALSE]
  if (!nrow(data) || !ncol(data)) stop("no non-zero signaling for this direction")
  k_use <- min(as.integer(k), nrow(data), ncol(data), nrow(unique(as.data.frame(data))))
  if (k_use < 1L) stop("the requested number of patterns is invalid")
  if (k_use != k) message("CellChat ", pattern, " patterns: k reduced from ", k, " to ", k_use, ".")
  fit <- NULL
  if (k_use >= 2L && requireNamespace("NMF", quietly = TRUE)) {
    for (args in list(list(method = "lee", seed = "nndsvd"), list(method = "lee", seed = 123456L),
                      list(method = "brunet", seed = 123456L))) {
      fit <- tryCatch(suppressMessages(NMF::nmf(data, rank = k_use, method = args$method, seed = args$seed)),
                      error = function(e) NULL)
      if (inherits(fit, "NMFfit")) break
    }
  }
  if (inherits(fit, "NMFfit")) {
    W <- scale_rows(fit@fit@W); H <- scale_cols(fit@fit@H)
  } else {
    km <- if (k_use >= 2L) stats::kmeans(data, centers = k_use, nstart = 25, iter.max = 200) else
      list(cluster = rep(1L, nrow(data)), centers = matrix(colMeans(data), nrow = 1, dimnames = list(NULL, colnames(data))))
    W <- matrix(0, nrow(data), k_use); W[cbind(seq_len(nrow(data)), km$cluster)] <- 1
    H <- scale_cols(km$centers)
    if (k_use >= 2L) message("CellChat ", pattern, " patterns: k-means was used because NMF did not converge.")
  }
  rownames(W) <- rownames(data); colnames(W) <- paste0("Pattern ", seq_len(ncol(W)))
  colnames(H) <- colnames(data); rownames(H) <- paste0("Pattern ", seq_len(nrow(H)))
  data_W <- as.data.frame(as.table(W)); colnames(data_W) <- c("CellGroup", "Pattern", "Contribution")
  data_H <- as.data.frame(as.table(H)); colnames(data_H) <- c("Pattern", "Signaling", "Contribution")
  object@netP$pattern[[pattern]] <- list(data = data0, pattern = list(cell = data_W, signaling = data_H))
  object
}

xs_cellchat_pathway_table <- function(cc, interactions = CellChat::subsetCommunication(cc)) {
  pw <- cc@netP$pathways
  if (!length(pw)) return(NULL)
  prob <- cc@netP$prob
  rows <- lapply(pw, function(p) {
    m <- prob[, , p]
    z <- interactions[interactions$pathway_name == p, , drop = FALSE]
    data.frame(pathway = p,
      annotation = paste(unique(as.character(z$annotation)), collapse = "; "),
      ligand_receptor_pairs = length(unique(z$interaction_name)),
      significant_links = nrow(z),
      total_probability = signif(sum(m), 4),
      top_sender = rownames(m)[which.max(rowSums(m))],
      top_receiver = colnames(m)[which.max(colSums(m))],
      pairs = paste(unique(as.character(z$interaction_name_2)), collapse = "; "),
      stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out[order(-out$total_probability), , drop = FALSE]
}

xs_cellchat_check <- function(result, pathway = NULL) {
  if (is.null(result) || is.null(result$cellchat)) return(FALSE)
  if (!is.null(pathway) && !pathway %in% result$cellchat@netP$pathways)
    stop("Pathway '", pathway, "' is not among the significant pathways of this run.")
  xs_cellchat_require()
  TRUE
}

xs_cellchat_group_count <- function(cc) length(levels(cc@idents))

# Some CellChat plots assign igraph attributes (E(g)$x <- ...), which needs igraph
# on the search path (CellChat attaches it with library(CellChat)). Attach it
# only while a CellChat figure is drawn.
xs_cellchat_call <- function(expr) {
  attached <- FALSE
  if (!"package:igraph" %in% search()) {
    suppressPackageStartupMessages(attachNamespace("igraph", pos = length(search())))
    attached <- TRUE
  }
  on.exit(if (attached && "package:igraph" %in% search()) detach("package:igraph"), add = TRUE)
  force(expr)
}

# Overview figures ---------------------------------------------------------------
xs_cellchat_circle_plot <- function(result, measure = c("count", "weight"), label_edge = TRUE) {
  measure <- match.arg(measure)
  if (!xs_cellchat_check(result)) return(NULL)
  cc <- result$cellchat
  xs_draw_plot(function() xs_cellchat_call(
    CellChat::netVisual_circle(cc@net[[measure]], vertex.weight = as.numeric(table(cc@idents)),
      weight.scale = TRUE, label.edge = isTRUE(label_edge),
      title.name = if (measure == "count") "Number of interactions" else "Interaction weights/strength")
  ), 8, 8)
}

xs_cellchat_heatmap_plot <- function(result, pathway = NULL) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat; n <- xs_cellchat_group_count(cc)
  xs_draw_plot(function() xs_cellchat_call({
    ht <- suppressMessages(if (is.null(pathway)) CellChat::netVisual_heatmap(cc, measure = "weight") else
      CellChat::netVisual_heatmap(cc, signaling = pathway, color.heatmap = "Reds"))
    ComplexHeatmap::draw(ht)
  }), max(7, 3 + .38 * n), max(6, 2.5 + .38 * n))
}

xs_cellchat_roles_size <- function(cc) {
  n <- xs_cellchat_group_count(cc); np <- length(cc@netP$pathways)
  w <- max(6, min(14, .5 * n + 2)); h <- max(3, min(20, .55 * np + 1.5))   # heatmap body, cm
  list(w = w, h = h, inches = c(w / 2.54 + 4.5, 2 * (h / 2.54 + 2.8)))
}

# Outgoing (top) and incoming (bottom) signaling-role heatmaps.
xs_cellchat_roles_plot <- function(result) {
  if (!xs_cellchat_check(result)) return(NULL)
  cc <- result$cellchat
  sz <- xs_cellchat_roles_size(cc)
  xs_draw_plot(function() xs_cellchat_call({
    hts <- lapply(c("outgoing", "incoming"), function(pattern) suppressMessages(
      CellChat::netAnalysis_signalingRole_heatmap(cc, pattern = pattern, width = sz$w, height = sz$h)))
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
    for (i in 1:2) {
      grid::pushViewport(grid::viewport(layout.pos.row = i, layout.pos.col = 1))
      ComplexHeatmap::draw(hts[[i]], newpage = FALSE)
      grid::upViewport()
    }
    grid::upViewport()
  }), sz$inches[1], sz$inches[2])
}

xs_cellchat_attach_alluvial <- function() {
  if (!"package:ggalluvial" %in% search())
    suppressPackageStartupMessages(attachNamespace("ggalluvial"))
}

xs_cellchat_river_plot <- function(result) {
  if (!xs_cellchat_check(result)) return(NULL)
  cc <- result$cellchat
  xs_cellchat_attach_alluvial()
  plots <- lapply(c("outgoing", "incoming"), function(pattern) {
    has <- !is.null(cc@netP$pattern[[pattern]]$pattern)
    if (!has) {
      note <- result$notes[grepl(paste0("^", tools::toTitleCase(pattern)), result$notes)]
      return(xs_notice_plot(paste(tools::toTitleCase(pattern), "communication patterns"),
        if (length(note)) note[1] else "Not available for this run."))
    }
    tryCatch(CellChat::netAnalysis_river(cc, pattern = pattern) +
               ggplot2::labs(title = paste(tools::toTitleCase(pattern), "communication patterns of",
                 if (pattern == "outgoing") "secreting cells" else "target cells")),
      error = function(e) xs_notice_plot(paste(tools::toTitleCase(pattern), "communication patterns"),
                                         conditionMessage(e)))
  })
  p <- patchwork::wrap_plots(plots, ncol = 1)
  n <- max(xs_cellchat_group_count(cc), length(cc@netP$pathways))
  attr(p, "xs_export_dims") <- c(11, max(10, 2 * (2 + .3 * n)))
  p
}

# Selected pathway --------------------------------------------------------------
xs_cellchat_pathway_circle <- function(result, pathway, label_edge = TRUE) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat
  xs_draw_plot(function() xs_cellchat_call(CellChat::netVisual_aggregate(cc, signaling = pathway,
    layout = "circle", label.edge = isTRUE(label_edge))), 8, 8)
}

xs_cellchat_chord_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat
  xs_draw_plot(function() xs_cellchat_call(suppressMessages(
    CellChat::netVisual_chord_gene(cc, signaling = pathway, lab.cex = 1))), 9, 9)
}

xs_cellchat_hierarchy_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat
  n <- xs_cellchat_group_count(cc)
  if (n < 4L) return(xs_notice_plot("Hierarchy plot",
    "The hierarchy plot needs at least four cell groups (the first half are drawn as targets)."))
  xs_draw_plot(function() xs_cellchat_call(CellChat::netVisual_aggregate(cc, signaling = pathway,
    layout = "hierarchy", vertex.receiver = seq_len(max(2L, floor(n / 2))))), 12, 7)
}

xs_cellchat_bubble_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat
  p <- xs_cellchat_call(suppressMessages(CellChat::netVisual_bubble(cc, signaling = pathway,
                                         remove.isolate = FALSE, title.name = pathway)))
  n <- xs_cellchat_group_count(cc)
  attr(p, "xs_export_dims") <- c(max(8, 2 + .35 * n * n / 2), max(5, 3 + .3 * length(unique(
    result$interactions$interaction_name[result$interactions$pathway_name == pathway]))))
  p
}

xs_cellchat_contribution_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  xs_cellchat_call(CellChat::netAnalysis_contribution(result$cellchat, signaling = pathway)) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

xs_cellchat_expression_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  p <- xs_cellchat_call(suppressWarnings(suppressMessages(CellChat::plotGeneExpression(result$cellchat,
    signaling = pathway, enriched.only = TRUE))))
  genes <- unique(unlist(strsplit(as.character(result$interactions$interaction_name[
    result$interactions$pathway_name == pathway]), "_")))
  attr(p, "xs_export_dims") <- c(max(8, .4 * xs_cellchat_group_count(result$cellchat) + 3),
                                 max(5, 1.2 * length(genes) + 2))
  p
}

# Height / width of each tissue section (CellChat draws x = center_x, y = center_y).
xs_cellchat_section_aspect <- function(cc) {
  xy <- as.data.frame(cc@images$coordinates)
  samples <- factor(cc@meta$samples)
  vapply(levels(samples), function(s) {
    z <- xy[samples == s, , drop = FALSE]
    a <- diff(range(z[[1]])) / max(1e-9, diff(range(z[[2]])))
    if (is.finite(a)) min(3, max(.15, a)) else 1
  }, numeric(1))
}

xs_cellchat_spatial_layout <- function(cc) {
  asp <- xs_cellchat_section_aspect(cc)
  nc <- if (length(asp) > 1L && median(asp) >= .8) 2L else 1L
  rows <- ceiling(length(asp) / nc)
  list(aspect = asp, ncol = nc, inches = c(if (nc == 1L) 11 else 13,
       min(38, rows * (if (nc == 1L) 9 else 6) * stats::median(asp) + rows * 1.2 + .5)))
}

xs_cellchat_spatial_plot <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  cc <- result$cellchat
  # netVisual_spatial() draws cells with geom_point(data = coordinates)
  if (is.matrix(cc@images$coordinates)) cc@images$coordinates <- as.data.frame(cc@images$coordinates)
  lay <- xs_cellchat_spatial_layout(cc)
  samples <- names(lay$aspect)
  plots <- lapply(samples, function(s) {
    tryCatch(xs_cellchat_call(suppressMessages(CellChat::netVisual_aggregate(cc, signaling = pathway,
        sample.use = if (length(samples) > 1L) s else NULL, layout = "spatial",
        edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0))) +
        ggplot2::labs(title = s) + ggplot2::theme(aspect.ratio = lay$aspect[[s]],
          plot.title = ggplot2::element_text(face = "bold", hjust = .5)),
      error = function(e) xs_notice_plot(s, paste("Spatial network plot not available:", conditionMessage(e))))
  })
  p <- patchwork::wrap_plots(plots, ncol = lay$ncol, guides = "collect") +
    patchwork::plot_annotation(title = paste(pathway, "signaling pathway network"),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = .5)))
  attr(p, "xs_export_dims") <- lay$inches
  p
}

xs_cellchat_pathway_interactions <- function(result, pathway) {
  if (!xs_cellchat_check(result, pathway)) return(NULL)
  z <- result$interactions
  z[z$pathway_name == pathway, , drop = FALSE]
}
