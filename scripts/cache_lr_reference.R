#!/usr/bin/env Rscript
# Extract a compact, explicitly limited protein-interaction reference.
if (!requireNamespace("CellChat", quietly = TRUE)) stop("CellChat must already be installed to rebuild this cache.")
dir.create("data/lr_reference", recursive = TRUE, showWarnings = FALSE)
for (species in c("mouse", "human")) {
  e <- new.env(parent = emptyenv())
  name <- paste0("CellChatDB.", species)
  utils::data(list = name, package = "CellChat", envir = e)
  db <- e[[name]]; z <- db$interaction
  keep <- !z$ligand %in% rownames(db$complex) & !z$receptor %in% rownames(db$complex) &
    z$annotation %in% c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact")
  z <- z[keep, , drop = FALSE]
  out <- data.frame(ligand = z$ligand, receptor = z$receptor, pathway = z$pathway_name,
    interaction = z$interaction_name, annotation = z$annotation, evidence = z$evidence,
    database = "CellChatDB", package_version = as.character(utils::packageVersion("CellChat")),
    database_version = z$version, species = species,
    source = "https://github.com/jinworks/CellChat", stringsAsFactors = FALSE)
  utils::write.csv(out, file.path("data/lr_reference", paste0(species, "_single_gene_pairs.csv")), row.names = FALSE)
  message(species, ": ", nrow(out), " single-gene protein interactions cached")
}
license <- system.file("LICENSE", package = "CellChat")
if (nzchar(license)) file.copy(license, "data/lr_reference/LICENSE.CellChat", overwrite = TRUE)
