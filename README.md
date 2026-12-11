# XeniumFlow

XeniumFlow is a browser-based R Shiny application for 10x Genomics Xenium in situ data. It takes the Xenium output of one or several samples, with the morphology image, cell segmentation and transcript positions, through quality control, clustering, annotation, spatial statistics and downstream analyses, without writing code. It is designed for biologists who do not have programming experience.

XeniumFlow is one of the six [SpatioProfiler](https://github.com/GudaLab/SpatioProfiler) applications ([XeniumFlow](https://www.gudalab-rtools.net/XeniumFlow), [MerscopeFlow](https://www.gudalab-rtools.net/MerscopeFlow), [CosmxFlow](https://www.gudalab-rtools.net/CosmxFlow), [GeomxFlow](https://www.gudalab-rtools.net/GeomxFlow), [TetonFlow](https://www.gudalab-rtools.net/TetonFlow), [VisiumFlow](https://www.gudalab-rtools.net/VisiumFlow)).

![XeniumFlow workflow](docs/XeniumFlow_workflow.jpg)

## Features

1. **Xenium Analysis**
    - **Data Upload**: one ZIP per sample, separate files, a built-in example or a saved object
    - **Quality Control**: QC plots, a spatial QC map and cell filters
    - **Normalization and PCA**: LogNormalize or SCTransform; Harmony, CCA or RPCA integration
    - **Clustering and UMAP**: Louvain, SLM or Leiden; sketch-based clustering for large data
    - **Doublet Review**: scDblFinder, with plots before and after removal
    - **Cell Annotation**: SingleR, GPTCelltype (your own API key), marker-based or manual labels
    - **Markers and DE**: Wilcoxon, limma or MAST; volcano plots and heatmaps
    - **Gene Plots**: dot, violin, ridge, feature and spatial plots
    - **Condition Comparison**: cell-level tests or replicate-aware edgeR pseudobulk
2. **Spatial Analysis**
    - **Spatial Images**: cells, segmentation polygons and transcripts on the tissue image
    - **Interactive ROI**: lasso or box selection of cells, saved as regions
    - **Spatial Statistics**: Moran's I, Geary's C and Ripley's L
    - **Neighborhoods and Niches**: niche composition and neighbourhood interaction tests
    - **Spatial Domains**: BANKSY domains with their composition and markers
    - **Spatial Gradients**: genes that change with distance from a region
3. **Advanced Analysis**
    - **Subclustering**: re-cluster and annotate chosen clusters
    - **Trajectory and Pseudotime**: Monocle 3 on the UMAP and on the tissue
    - **Cell-Cell Communication**: CellChat with spatial distance limits and a spatial ligand-receptor screen
    - **Gene Network**: Spearman co-expression networks
    - **GO Enrichment, GSEA and Pathway Analysis**: GO, KEGG, Reactome, WikiPathways and Hallmark against the measured panel, with every enrichment plot style
    - **Pathway and TF Activity**: PROGENy and CollecTRI with decoupleR, or your own signatures with UCell
4. **Outputs**
    - Every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS, and every table as CSV.
    - **Bulk Downloads**: one ZIP with a folder for each menu, the run report, the console log and the session information; the analysis object and per-cell data.
    - **Run Log**: every step with its parameters, start time and duration, a live console and Cancel running analysis.
    - **Manual** and **Session Info** pages.

## Use XeniumFlow online

XeniumFlow is available at https://www.gudalab-rtools.net/XeniumFlow

This website is free and open to all users and there is no login requirement.

## Launch XeniumFlow locally

### Prerequisites

- R (>= 4.5; tested with R 4.6)
- Bioconductor (>= 3.22)
- Shiny (>= 1.11)
- RStudio (optional)

Optional:

- Python 3 with NumPy and Pillow (JPEG-2000 support), only for previews of native OME-TIFF pyramid images. Set `XS_DAVIS_PYTHON` to the Python interpreter to use.

### Installation

Missing R packages are installed automatically the first time the app starts. To install them in advance, run this from the app folder:

```bash
Rscript setup/install_packages.R
```

[docs/INSTALLATION.md](docs/INSTALLATION.md) has step-by-step instructions for Windows and Linux.

## Start the app

#### Option 1: Run directly from GitHub

Run the following code in RStudio or R:

```r
install.packages('shiny')
shiny::runGitHub('XeniumFlow', 'GudaLab')
```

#### Option 2: Download the source code from GitHub and run

Download the code (Code > Download ZIP, or `git clone https://github.com/GudaLab/XeniumFlow.git`), then run:

```r
library(shiny)
runApp('/path/to/XeniumFlow', launch.browser = TRUE)
```

Replace `/path/to/XeniumFlow` with the folder that holds `global.R`, `ui.R` and `server.R`.

## Usage

Open **Xenium Analysis > Data Upload**, upload your files or choose a built-in example, and follow the pages in the sidebar. Each page unlocks when the step it needs has finished. A detailed manual, with the result and run time of a reference run for every page, is under the **Manual** tab of the app (https://www.gudalab-rtools.net/XeniumFlow).

## Input data

| Input | Contents |
| --- | --- |
| One ZIP per sample | cell-feature matrix and cells table; optionally the morphology image, cell and nucleus boundaries and transcripts |
| Separate files | the same Xenium files, each in its own upload box |
| Sample manifest (CSV, optional) | sample, condition, batch and donor of each ZIP |
| Saved XeniumFlow object (.rds) | to resume an earlier analysis |

## Example datasets

- **Mouse skin, mock vs SspA + house dust mite**: GEO [GSE310658](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310658), 2 samples, 62,074 cells
- **Mock sample with DAPI image**: one sample of the same study with its morphology image

The examples are not stored in this repository. They are downloaded automatically from the XeniumFlow website the first time they are chosen. The same per-sample ZIP files and manifest can be downloaded from the Data Upload page and used as templates for your own data.

## Tested platforms

Windows 10 and 11, and Linux.

## Citation

A paper describing XeniumFlow and the SpatioProfiler suite is in preparation. Until it is published, please cite this repository:

Jagadesan S, Guda C. XeniumFlow (2026). https://github.com/GudaLab/XeniumFlow

## Developers

Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of [Gudalab-Rtools](https://www.gudalab-rtools.net).

Questions and bug reports: please open an issue in this repository.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
