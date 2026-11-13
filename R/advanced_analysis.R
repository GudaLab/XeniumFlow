# Replicated condition inference and within-sample spatial interaction tests.

xs_pseudobulk_de <- function(obj, group_col = "condition", ident_1 = "Treatment",
                             ident_2 = "Control", sample_col = "sample",
                             block_col = NULL, cluster = NULL, min_cells = 20L,
                             progress = NULL, cluster_col = "seurat_clusters") {
  report <- function(frac, label) if (is.function(progress)) progress(frac, label)
  report(0.02, "Validate biological replicate design")
  md <- obj[[]]
  if (!all(c(group_col, sample_col) %in% names(md)))
    stop("Select existing condition and biological replicate columns.")
  if (identical(ident_1, ident_2)) stop("Select two different condition levels.")
  if (length(min_cells) != 1L || !is.finite(min_cells) || min_cells < 1)
    stop("Minimum cells per replicate must be a positive number.")
  if (!is.null(block_col) && block_col %in% c("", "None")) block_col <- NULL
  if (!is.null(block_col) && !block_col %in% names(md))
    stop("The selected blocking column is not available.")
  md <- md[!is.na(md[[group_col]]) & md[[group_col]] %in% c(ident_1, ident_2), , drop = FALSE]
  ids <- as.character(md[[sample_col]])
  if (!nrow(md) || anyNA(ids) || any(!nzchar(trimws(ids))))
    stop("Every selected cell needs a biological replicate ID.")
  # Check the complete selected cohort before any cell-type/cluster restriction.
  by_sample <- split(seq_len(nrow(md)), ids)
  if (any(vapply(by_sample, function(ii) length(unique(md[[group_col]][ii])) != 1L, logical(1))))
    stop("Each replicate ID must map to one condition. For paired studies use distinct sample IDs and donor as the blocking column.")
  if (!is.null(block_col) && any(vapply(by_sample, function(ii) {
      x <- as.character(md[[block_col]][ii])
      anyNA(x) || any(!nzchar(trimws(x))) || length(unique(x)) != 1L
    }, logical(1))))
    stop("Each biological replicate must have one non-missing blocking value.")
  if (!is.null(cluster) && nzchar(cluster) && cluster != "All cells") {
    if (!cluster_col %in% names(md)) stop("Run clustering (or Cell Annotation) before selecting a cluster.")
    md <- md[!is.na(md[[cluster_col]]) & as.character(md[[cluster_col]]) == cluster, , drop = FALSE]
  }
  if (!nrow(md)) stop("No cells remain in the selected comparison.")
  ids <- as.character(md[[sample_col]])
  levels <- unique(ids)
  first <- match(levels, ids)
  samples <- data.frame(sample = levels,
                         condition = as.character(md[[group_col]][first]),
                         cells = as.integer(table(factor(ids, levels = levels))),
                         stringsAsFactors = FALSE)
  if (!is.null(block_col)) samples$block <- as.character(md[[block_col]][first])
  samples$retained <- samples$cells >= min_cells
  used <- samples[samples$retained, , drop = FALSE]
  replicates <- table(factor(used$condition, levels = c(ident_2, ident_1)))
  if (any(replicates < 2L))
    stop("Pseudobulk DE requires at least two independent biological replicates per condition after cell filtering (three or more recommended). The built-in one-sample-per-condition example supports exploratory cell-level DE only.")
  design_data <- data.frame(group = factor(used$condition, levels = c(ident_2, ident_1)))
  if (!is.null(block_col)) {
    design_data$block <- factor(used$block)
    if (nlevels(design_data$block) < 2L)
      stop("The blocking column has only one level after filtering. Select None.")
  }
  design <- stats::model.matrix(if (is.null(block_col)) ~group else ~block + group, design_data)
  rownames(design) <- used$sample
  if (qr(design)$rank < ncol(design))
    stop("Condition and blocking variable are confounded; the requested effect cannot be estimated.")
  if (nrow(design) <= ncol(design)) stop("The design has no residual degrees of freedom.")
  if (!requireNamespace("edgeR", quietly = TRUE) || !requireNamespace("statmod", quietly = TRUE))
    stop("Pseudobulk DE requires the 'edgeR' and 'statmod' packages. Run setup/install_packages.R.")
  report(0.15, "Aggregate raw Xenium counts by biological replicate")
  use <- ids %in% used$sample
  counts <- SeuratObject::LayerData(obj, assay = "Xenium", layer = "counts")
  counts <- counts[, rownames(md)[use], drop = FALSE]
  membership <- Matrix::sparseMatrix(i = seq_len(sum(use)),
    j = match(ids[use], used$sample), x = 1,
    dims = c(sum(use), nrow(used)))
  summed <- as.matrix(counts %*% membership)
  colnames(summed) <- used$sample
  if (any(!is.finite(summed)) || any(summed < 0) || any(summed != floor(summed)))
    stop("Pseudobulk inference requires finite non-negative raw integer counts.")
  if (any(colSums(summed) == 0)) stop("A retained replicate has zero total counts.")
  report(0.35, "Filter low-count genes and calculate TMM normalization")
  y <- edgeR::DGEList(counts = summed)
  keep <- edgeR::filterByExpr(y, design = design)
  if (sum(keep) < 3L) stop("Fewer than three genes pass the expression filter.")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  report(0.55, "Estimate dispersion between biological replicates")
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  report(0.75, "Fit quasi-likelihood model and test the condition effect")
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  test <- edgeR::glmQLFTest(fit, coef = ncol(design))
  tt <- edgeR::topTags(test, n = Inf)$table
  result <- data.frame(gene = rownames(tt), avg_log2FC = tt$logFC,
                        logCPM = tt$logCPM, F = tt$F, p_val = tt$PValue,
                        p_val_adj = tt$FDR, contrast = paste(ident_1, "vs", ident_2),
                        method = "edgeR pseudobulk quasi-likelihood", row.names = NULL)
  samples$raw_library_size <- NA_real_
  samples$tmm_factor <- NA_real_
  samples$raw_library_size[match(used$sample, samples$sample)] <- colSums(summed)
  samples$tmm_factor[match(used$sample, samples$sample)] <- y$samples$norm.factors
  report(0.95, "Prepare replicate diagnostics and reproducible result tables")
  list(table = result, samples = samples,
       counts = data.frame(gene = rownames(summed), summed, check.names = FALSE, row.names = NULL),
       log_cpm = edgeR::cpm(y, log = TRUE, prior.count = 2),
       design = data.frame(sample = rownames(design), design, check.names = FALSE, row.names = NULL),
       settings = data.frame(parameter = c("replicate_column", "condition_column", "blocking_column",
                                           "min_cells", "tested_genes", "contrast", "assay"),
                             value = c(sample_col, group_col, block_col %||% "None", min_cells,
                                       sum(keep), paste(ident_1, "vs", ident_2), "Xenium raw counts")))
}

xs_pseudobulk_pca_plot <- function(result) {
  if (is.null(result)) return(NULL)
  pc <- stats::prcomp(t(result$log_cpm), center = TRUE, scale. = FALSE)
  fraction <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  samples <- result$samples[match(rownames(pc$x), result$samples$sample), ]
  dat <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                    sample = samples$sample, condition = samples$condition)
  ggplot(dat, aes(PC1, PC2, color = condition)) + geom_point(size = 3) +
    geom_text(aes(label = sample), vjust = -0.7, size = 3, check_overlap = TRUE) +
    theme_classic() + labs(title = "Biological replicate PCA (pseudobulk log-CPM)",
      x = sprintf("PC1 (%.1f%%)", fraction[1]), y = sprintf("PC2 (%.1f%%)", fraction[2]))
}

xs_neighborhood_enrichment <- function(obj, group_by = "seurat_clusters", k = 12L,
                                        permutations = 199L, seed = 1234L,
                                        progress = NULL) {
  md <- obj[[]]
  if (!group_by %in% names(md)) stop("Select an available cell grouping.")
  labels <- as.character(md[[group_by]])
  sample_ids <- if ("sample" %in% names(md)) as.character(md$sample) else rep("sample_1", nrow(md))
  if (anyNA(labels) || any(!nzchar(labels)) || anyNA(sample_ids) || any(!nzchar(sample_ids)))
    stop("Spatial interaction testing needs non-missing group and sample labels.")
  if (length(unique(labels)) > 50L) stop("Select a grouping with at most 50 levels.")
  if (length(permutations) != 1L || !is.finite(permutations) || permutations < 19)
    stop("Use at least 19 permutations (999 or more recommended for final results).")
  permutations <- as.integer(permutations)
  sections <- split(seq_len(nrow(md)), sample_ids)
  set.seed(seed)
  answers <- vector("list", length(sections))
  for (s in seq_along(sections)) {
    ii <- sections[[s]]
    idx <- xs_knn_index(cbind(md$center_x[ii], md$center_y[ii]), k)
    lab <- factor(labels[ii])
    lev <- levels(lab); nlev <- length(lev); codes <- as.integer(lab)
    from <- rep(seq_along(ii), ncol(idx)); to <- as.vector(idx)
    count_edges <- function(z)
      tabulate((z[from] - 1L) * nlev + z[to], nbins = nlev^2)
    observed <- count_edges(codes)
    sum_null <- sumsq_null <- upper <- lower <- numeric(length(observed))
    for (b in seq_len(permutations)) {
      null <- count_edges(sample(codes))
      sum_null <- sum_null + null; sumsq_null <- sumsq_null + null^2
      upper <- upper + (null >= observed); lower <- lower + (null <= observed)
      if (is.function(progress) && (b %% max(1L, permutations %/% 10L) == 0L || b == permutations))
        progress(((s - 1) + b / permutations) / length(sections),
                 paste(names(sections)[s], "— permutation", b, "of", permutations))
    }
    expected <- sum_null / permutations
    null_sd <- sqrt(pmax(0, (sumsq_null - sum_null^2 / permutations) / (permutations - 1)))
    testable <- null_sd > 0
    p <- pmin(1, 2 * pmin((upper + 1) / (permutations + 1), (lower + 1) / (permutations + 1)))
    p[!testable] <- NA_real_
    zscore <- rep(NA_real_, length(observed))
    zscore[testable] <- (observed[testable] - expected[testable]) / null_sd[testable]
    answers[[s]] <- data.frame(sample = names(sections)[s],
      source = rep(lev, each = nlev), target = rep(lev, times = nlev),
      observed_edges = observed, expected_edges = expected, z_score = zscore,
      log2_enrichment = log2((observed + 0.5) / (expected + 0.5)),
      p_value = p, testable = testable, cells = length(ii), k = ncol(idx),
      permutations = permutations, seed = seed, group_by = group_by)
  }
  result <- do.call(rbind, answers)
  result$fdr <- stats::p.adjust(result$p_value, method = "BH")
  rownames(result) <- NULL
  result
}

xs_neighborhood_enrichment_plot <- function(result) {
  if (is.null(result) || !nrow(result)) return(NULL)
  ggplot(result, aes(target, source, fill = z_score)) + geom_tile(color = "white") +
    geom_text(aes(label = ifelse(!is.na(fdr) & fdr < 0.05, "*", ""))) +
    facet_wrap(~sample) + scale_fill_gradient2(low = "#4363a5", mid = "white", high = "#bb314b",
                                              midpoint = 0, na.value = "grey85") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Within-sample neighborhood enrichment", x = "Neighbor group", y = "Source group",
         fill = "Z score", caption = "* BH FDR < 0.05 across all tested sample/group pairs. Grey: no permutation variance.")
}
