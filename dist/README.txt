XeniumFlow - example files for "Upload Xenium files"
==================================================
GEO GSE310658: mouse skin, mock / PBS (Mock) and SspA + house dust mite
(SspA_HDM) treated, 62,074 Xenium cells, with DAPI images.

On Data Upload choose "Upload Xenium files"; "One ZIP per sample" is already
selected.
  1. Sample ZIP files   select all the ZIP files below (Ctrl+click)
  2. Sample manifest    sample_manifest.csv (fills in condition, donor, species
                        and accession; rows are matched to the ZIPs by sample name)
  3. Check the "Uploaded samples" grid and click Load dataset.

The built-in examples on Data Upload ("Built-in control vs treatment" and
"Built-in mock sample with real DAPI") load these same files from the app's
dist folder, so they give the same dataset as this upload.

Each ZIP holds one sample and is named after it (the file name is the sample
name). Inside are that sample's count table and cell metadata, plus the
morphology image, the micron-to-pixel transform, the cell boundaries and the
transcripts.
The files are recognized by their names.

Files
  Mock.zip              Mock.csv.gz (counts), Mock_cells.csv (metadata),
                        Mock_morphology_preview.jpg, Mock_micron_to_pixel.csv,
                        Mock_cell_boundaries.csv.gz, Mock_transcripts.csv.gz
  SspA_HDM.zip          the same files for SspA_HDM
  sample_manifest.csv   Mock = Control, SspA_HDM = Treatment (GSM9305563 / GSM9305564)
