#!/usr/bin/env Rscript
# Cluster based Gene Plots (VisiumFlow style) and Seurat-cluster / cell-type
# grouping for markers and condition comparisons.
source("global.R")
local({
  set.seed(7)
  counts <- matrix(rnbinom(60 * 300, mu = 3, size = 2), nrow = 60,
    dimnames = list(paste0("Gene", 1:60), paste0("cell_", 1:300)))
  counts[1:5, 1:100] <- counts[1:5, 1:100] + 15L
  counts[6:10, 101:200] <- counts[6:10, 101:200] + 15L
  md <- data.frame(sample = rep(c("S1", "S2"), 150), condition = rep(c("Control", "Treatment"), 150),
    center_x = runif(300, 0, 500), center_y = runif(300, 0, 500), cell_area = 50,
    row.names = colnames(counts))
  raw <- CreateSeuratObject(Matrix(counts, sparse = TRUE), assay = "Xenium", meta.data = md)
  obj <- xs_cluster(xs_preprocess(raw, nfeatures = 40, npcs = 10), dims = 8, k = 10)
  obj$xs_cell_type <- ifelse(seq_len(300) <= 100, "TypeA", ifelse(seq_len(300) <= 200, "TypeB", "TypeC"))
  ds <- list(object = obj, raw_object = raw, images = list(), extents = list())

  mk <- xs_find_markers(obj, TRUE, .1, .25, Inf, group_by = "xs_cell_type")
  stopifnot(nrow(mk) > 0, all(mk$group_by == "xs_cell_type"),
    setequal(unique(as.character(mk$cluster)), c("TypeA", "TypeB", "TypeC")))
  bad <- try(xs_find_markers(raw, group_by = "xs_cell_type"), silent = TRUE)
  stopifnot(inherits(bad, "try-error"), grepl("Cell Annotation", bad))

  # top N per selected cluster
  sel <- xs_select_plot_genes(obj, "2", "", mk, c("TypeA", "TypeB"))
  stopifnot(length(sel$genes) == 4L, all(sel$genes %in% paste0("Gene", 1:10)),
    setequal(unique(sel$source$cluster), c("TypeA", "TypeB")))
  # user list: case-insensitive, separators, missing genes reported
  lst <- xs_select_plot_genes(obj, "gene_name_list", "gene1, GENE2\nGene3;notagene", NULL)
  stopifnot(identical(lst$genes, c("Gene1", "Gene2", "Gene3")), identical(lst$missing, "notagene"))
  stopifnot(inherits(try(xs_select_plot_genes(obj, "gene_name_list", " ", NULL), silent = TRUE), "try-error"))

  # cells of the selected clusters only
  o <- xs_gene_plot_object(obj, "xs_cell_type", c("TypeA", "TypeC"))
  stopifnot(ncol(o) == 200L, identical(levels(o$xs_cell_type), c("TypeA", "TypeC")))
  tab <- xs_gene_expression_table(o, c("Gene1", "Gene6"), "xs_cell_type", "condition")
  stopifnot(nrow(tab) == 8L, all(c("cluster", "condition", "gene", "pct_expressing", "avg_expression") %in% names(tab)),
    tab$pct_expressing[tab$cluster == "TypeA" & tab$gene == "Gene1"][1] > 90)

  one <- xs_gene_expression_table(xs_gene_plot_object(obj, "xs_cell_type", "TypeA"), "Gene1", "xs_cell_type")
  stopifnot(nrow(one) == 1L, one$cells == 100L)
  for (type in c("dot", "violin", "ridge", "feature")) {
    p <- xs_cluster_gene_plot(ds, sel$genes, type, "xs_cell_type", c("TypeA", "TypeB"),
                              if (type == "ridge") "" else "condition")
    f <- tempfile(fileext = ".png"); xs_save_plot(p, f, "png", 6, 5, 72)
    stopifnot(file.exists(f), file.info(f)$size > 0)
  }
  stopifnot(xs_gene_plot_height(150, "dot") > xs_gene_plot_height(5, "dot"))

  # condition comparison restricted to one annotated cell type
  de <- xs_condition_de(obj, "condition", "Treatment", "Control", cluster = "TypeA",
                        min_pct = 0, logfc = 0, cluster_col = "xs_cell_type")
  stopifnot(is.data.frame(de))
  message("PASS: cluster based gene plots, top-N / gene-list selection, cell-type markers and condition restriction")
})
