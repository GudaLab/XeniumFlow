# CellChatDB reference subset

Generated with scripts/cache_lr_reference.R from the installed CellChat package.
CSV rows retain the package/database version, interaction identifier, evidence and
source URL. Original reference: https://github.com/jinworks/CellChat (GPL-3.0;
license reproduced in LICENSE.CellChat).

Only single-gene ligands and receptors in Secreted Signaling, ECM-Receptor and
Cell-Cell Contact annotations are included. Multimeric complexes and non-protein
signaling are excluded. Cofactor effects are not modeled. XeniumFlow does not run
CellChat inference: it calculates descriptive expression × adjacency screening
scores separately within each sample. Scores are not probabilities or p-values.
