# Expression and adjacency must be combined within each independent section.
xs_default_lr_pairs <- function(species = "mouse", database = "cellchat") {
  if (identical(database, "minimal")) return(XS_LR_PAIRS)
  species <- xs_normalize_species(species)[1]
  file <- file.path(XS_APP_DIR, "data", "lr_reference", paste0(species, "_single_gene_pairs.csv"))
  if (!file.exists(file)) stop("Cached CellChatDB reference is missing. Use a custom CSV or rebuild data/lr_reference with scripts/cache_lr_reference.R.")
  utils::read.csv(file, stringsAsFactors = FALSE)
}

xs_lr_scores_single <- xs_lr_scores
xs_lr_scores <- function(obj, group_by = "seurat_clusters", pairs = XS_LR_PAIRS, k = 12L) {
  md <- obj[[]]
  samples <- if ("sample" %in% names(md)) as.character(md$sample) else rep("Sample", ncol(obj))
  if (anyNA(samples) || any(!nzchar(samples))) stop("All cells need sample IDs for spatial screening.")
  output <- lapply(xs_natural_levels(samples), function(s) {
    cells <- colnames(obj)[samples == s]
    if (length(cells) < 3L) return(data.frame(sample = s, note = "Fewer than three cells."))
    part <- subset(obj, cells = cells)
    z <- xs_lr_scores_single(part, group_by, pairs, min(k, length(cells) - 1L))
    z$sample <- s
    condition <- unique(as.character(part$condition %||% "Unspecified"))
    z$condition <- paste(condition, collapse = ";")
    z
  })
  cols <- unique(unlist(lapply(output, names)))
  output <- lapply(output, function(z) { for (nm in setdiff(cols, names(z))) z[[nm]] <- NA; z[cols] })
  z <- do.call(rbind, output)
  if ("score" %in% names(z)) {
    key <- paste(toupper(pairs$ligand), toupper(pairs$receptor), pairs$pathway, sep = "|")
    at <- match(paste(toupper(z$ligand), toupper(z$receptor), z$pathway, sep = "|"), key)
    for (field in intersect(c("database", "package_version", "database_version", "evidence", "source"), names(pairs))) {
      name <- if (field == "source") "reference_url" else field
      z[[name]] <- pairs[[field]][at]
    }
  }
  if ("score" %in% names(z)) z <- z[order(z$score, decreasing = TRUE, na.last = TRUE), ]
  rownames(z) <- NULL
  z
}

xs_lr_plot <- function(result, style = "bar", top_n = 30L) {
  if (is.null(result)) return(NULL)
  if (!"score" %in% names(result) || !any(is.finite(result$score) & result$score > 0))
    return(xs_notice_plot("Ligand–receptor screening",
      "No positive interaction scores. The supplied ligand–receptor pairs may not overlap this targeted panel; upload a suitable pair table. This is not evidence of absent signaling."))
  z <- result[is.finite(result$score) & result$score > 0, , drop = FALSE]
  if (!"sample" %in% names(z)) z$sample <- "Sample"
  z <- do.call(rbind, lapply(split(z, z$sample), function(x) head(x[order(-x$score), ], top_n)))
  caption <- "Exploratory expression × adjacency scores within samples; not CellChat probabilities or significance tests."
  if (style %in% c("heatmap", "circle", "roles")) {
    edge <- stats::aggregate(score ~ source + target + sample, z, sum)
    if (style == "heatmap") return(ggplot2::ggplot(edge, ggplot2::aes(source, target, fill = score)) +
      ggplot2::geom_tile() + ggplot2::scale_fill_viridis_c() + ggplot2::facet_wrap(~sample) +
      ggplot2::theme_minimal() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::labs(title = "Source–target interaction heatmap (top pairs)", caption = caption))
    if (style == "roles") {
      incoming <- stats::aggregate(score ~ target + sample, edge, sum); names(incoming)[1] <- "group"
      incoming$role <- "Incoming"
      outgoing <- stats::aggregate(score ~ source + sample, edge, sum); names(outgoing)[1] <- "group"
      outgoing$role <- "Outgoing"
      return(ggplot2::ggplot(rbind(incoming, outgoing), ggplot2::aes(group, score, fill = role)) +
        ggplot2::geom_col(position = "dodge") + ggplot2::facet_wrap(~sample) +
        ggplot2::coord_flip() + ggplot2::theme_classic() +
        ggplot2::labs(title = "Incoming / outgoing scores (top pairs)", caption = caption))
    }
    groups <- xs_natural_levels(c(edge$source, edge$target))
    angle <- seq(0, 2*pi, length.out = length(groups)+1L)[seq_along(groups)]
    nodes <- data.frame(group = groups, x = cos(angle), y = sin(angle))
    edge$x <- nodes$x[match(edge$source, nodes$group)]; edge$y <- nodes$y[match(edge$source, nodes$group)]
    edge$xend <- nodes$x[match(edge$target, nodes$group)]; edge$yend <- nodes$y[match(edge$target, nodes$group)]
    edge <- edge[edge$source != edge$target, ]
    return(ggplot2::ggplot() +
      ggplot2::geom_curve(data = edge, ggplot2::aes(x, y, xend = xend, yend = yend, linewidth = score),
        curvature = .15, arrow = grid::arrow(length = grid::unit(.12, "cm")), alpha = .5) +
      ggplot2::geom_point(data = nodes, ggplot2::aes(x, y), size = 4, color = "#168b91") +
      ggplot2::geom_label(data = nodes, ggplot2::aes(x*1.15, y*1.15, label = group), size = 3) +
      ggplot2::facet_wrap(~sample) + ggplot2::coord_equal(xlim = c(-1.4,1.4), ylim = c(-1.4,1.4)) +
      ggplot2::theme_void() + ggplot2::labs(title = "Directed interaction circle (self-edges omitted)", caption = caption))
  }
  if (style == "pathway") {
    p <- stats::aggregate(score ~ pathway + sample, z, sum)
    return(ggplot2::ggplot(p, ggplot2::aes(pathway, score, fill = pathway)) +
      ggplot2::geom_col(show.legend = FALSE) + ggplot2::coord_flip() +
      ggplot2::facet_wrap(~sample) + ggplot2::theme_classic() +
      ggplot2::labs(title = "Pathway contribution (top pairs)", caption = caption))
  }
  z$pair <- paste(z$ligand, z$receptor, sep = " → ")
  z$direction <- paste(z$source, z$target, sep = " → ")
  if (style == "bubble") return(ggplot2::ggplot(z,
    ggplot2::aes(pair, direction, color = score, size = spatial_adjacency)) +
    ggplot2::geom_point() + ggplot2::scale_color_viridis_c() + ggplot2::facet_wrap(~sample) +
    ggplot2::theme_classic() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1)) +
    ggplot2::labs(title = "Ligand–receptor bubble plot", caption = caption))
  z$label <- paste(z$pair, z$direction, sep = " | ")
  ggplot2::ggplot(z, ggplot2::aes(reorder(label, score), score, fill = pathway)) +
    ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::facet_wrap(~sample, scales = "free_y") +
    ggplot2::theme_classic() + ggplot2::labs(title = "Top interaction scores", x = NULL, caption = caption)
}
