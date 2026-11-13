# Install and launch XeniumFlow

Use a current 64-bit R release. RStudio is optional. Install dependencies once,
then run the application from a writable project folder. Setup requires internet
access; viewing Home or Manual does not install software.

The existing application validation used Linux with R 4.6.1. These Windows
instructions have not yet been tested on a fresh Windows machine. Resource needs
depend on dataset size and the chosen analyses.

## Get the application

Copy the supplied project folder, or clone/download its confirmed GitHub
repository. The official XeniumFlow repository URL is pending in
config/site_content.json; do not mistake this template for a published address:

~~~sh
git clone "HTTPS_REPOSITORY_URL" XeniumFlow
cd XeniumFlow
~~~

Alternatively use GitHub's Code → Download ZIP and extract the folder. Keep all
application files together, including R/, config/, setup/, scripts/, www/ and any
supplied data/. XeniumFlow is an application folder, not an installable R package.

See the [GitHub cloning guide](https://docs.github.com/en/repositories/creating-and-managing-repositories/cloning-a-repository).

## Windows

Install [R for Windows](https://cran.r-project.org/bin/windows/base/).
For source packages, use the [Rtools version matching R](https://cran.r-project.org/bin/windows/Rtools/).
In R or RStudio, adjust the project path and run:

~~~r
setwd("C:/path/to/XeniumFlow")
xs_lib <- Sys.getenv("R_LIBS_USER")
stopifnot(nzchar(xs_lib))
dir.create(xs_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(xs_lib, .libPaths()))
source("setup/install_packages.R")
shiny::runApp(".", host = "127.0.0.1", port = 3838, launch.browser = TRUE)
~~~

On later runs only setwd() and shiny::runApp() are needed. From PowerShell,
Rscript run_app.R also works if Rscript is on PATH.

## Linux

Install current R using [CRAN's distribution instructions](https://cran.r-project.org/bin/linux/),
including the [Ubuntu repository setup](https://cran.r-project.org/bin/linux/ubuntu/)
when appropriate. Distribution defaults can provide an older R release.

For Ubuntu/Debian, an administrator can install the build/image/spatial libraries:

~~~sh
sudo apt update
sudo apt install r-base r-base-dev build-essential gfortran cmake pkg-config git \
  libcurl4-openssl-dev libssl-dev libxml2-dev libmagick++-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev libgdal-dev libgeos-dev libproj-dev \
  libudunits2-dev libsqlite3-dev libhdf5-dev libglpk-dev \
  python3 python3-venv
~~~

These commands are not for Fedora/RHEL/Arch; use the equivalent packages for your
distribution. Then, as the account that will run the application:

~~~sh
cd /path/to/XeniumFlow
Rscript -e 'xs_lib <- Sys.getenv("R_LIBS_USER"); stopifnot(nzchar(xs_lib)); dir.create(xs_lib, recursive = TRUE, showWarnings = FALSE)'
Rscript setup/install_packages.R
Rscript run_app.R
~~~

Open http://127.0.0.1:3838. On later runs only the last command is required.
XS_DAVIS_PORT changes the port; XS_DAVIS_THREADS bounds the requested thread count.
Keep loopback binding for local use. Public hosting requires separate
authentication and resource-management work. On a remote cluster, use an
allocation and SSH tunnel; scripts/run_xsdavis.slurm is the supplied example.

Dependency-specific guidance: [sf](https://r-spatial.github.io/sf/#installing),
[magick](https://docs.ropensci.org/magick/articles/intro.html#installing-magick),
[Arrow](https://arrow.apache.org/docs/r/articles/install.html).

## Direct R/GitHub launch

After dependency installation, Home → Installation → GitHub provides a
shiny::runGitHub() example using the repository in config/site_content.json.
Until the URL is confirmed, its owner/repository values are explicit placeholders.
The example sets a persistent visitor file outside the temporary downloaded app.

This shortcut does not install packages. The example ZIP is downloaded the first
time the example is loaded (see Automatic example download below).
A local clone is preferable so that the downloaded files persist.

## Optional native OME-TIFF preview helper

Already prepared example rasters do not require Python. Decoding native Xenium
JPEG-2000 pyramids uses Python 3, NumPy and Pillow with JPEG-2000 support.

Windows PowerShell, inside the project folder:

~~~powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install numpy Pillow
.\.venv\Scripts\python.exe -c "from PIL import features; assert features.check('jpg_2000'), 'JPEG-2000 support is missing'"
$env:XS_DAVIS_PYTHON = (Resolve-Path ".venv\Scripts\python.exe").Path
Rscript run_app.R
~~~

Linux:

~~~sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy Pillow
.venv/bin/python -c "from PIL import features; assert features.check('jpg_2000'), 'JPEG-2000 support is missing'"
export XS_DAVIS_PYTHON="$PWD/.venv/bin/python"
Rscript run_app.R
~~~

Set XS_DAVIS_PYTHON again for a new launch session, or persist the absolute
interpreter path in your R startup configuration.

## Automatic example download

The example is not stored in GitHub. When the example is chosen and Load dataset
(or Home > Try the example data) is clicked, XeniumFlow uses data/example if it is
complete; otherwise it extracts www/example_data/XS-DAVis_example_GSE310658.zip;
otherwise it downloads that ZIP once from

    https://www.gudalab-rtools.net/XeniumFlow/example_data/XS-DAVis_example_GSE310658.zip

into www/example_data, verifies its SHA-256 checksum, validates the ZIP paths and
installs the complete 62,074-cell example with both tissue images. Existing data
are preserved; an incomplete earlier folder is moved aside, never deleted. When
the app folder is read-only, the ZIP and the example are kept in the R user cache
folder instead.

Hosting step for the maintainer: keep XS-DAVis_example_GSE310658.zip (40,414,081
bytes) in www/example_data of the deployed app; Shiny serves the www folder, so the
ZIP is then available at the URL above. The URL and checksum are in
config/example_download.json and can be overridden with XS_DAVIS_EXAMPLE_URL (a
folder URL or the full ZIP URL) and XS_DAVIS_EXAMPLE_SHA256.

An offline installation can copy the ZIP into www/example_data by hand.
If a download fails, inspect Run Log and click Load dataset to retry.
Large examples, source microscopy, user RDS files and exported analyses are
excluded from GitHub by .gitignore; no existing files were deleted.

## Optional trajectory, cell-cell communication, references and source rebuild

Trajectory and Pseudotime Analysis needs Monocle 3 and Cell-Cell Communication
needs CellChat (version 2 or later, which supports spatial data). Both are
optional and are installed from GitHub. For Monocle 3 first follow its
[upstream prerequisites](https://cole-trapnell-lab.github.io/monocle3/docs/installation/)
(Bioconductor packages and, for Monocle 3 1.4 or later, BPCells), then run:

~~~sh
Rscript setup/install_packages.R --with-monocle3
Rscript setup/install_packages.R --with-cellchat
# or both at once
Rscript setup/install_packages.R --with-advanced
~~~

The same in R:

~~~r
remotes::install_github("cole-trapnell-lab/monocle3")
install.packages(c("NMF", "circlize", "ggalluvial", "ggnetwork"))
BiocManager::install(c("ComplexHeatmap", "BiocNeighbors"))
remotes::install_github("jinworks/CellChat")
remotes::install_github("immunogenomics/presto")   # optional, faster tests
~~~

Confirm library(monocle3) and library(CellChat) work in R and restart XeniumFlow.
Without them the two pages explain what to install. Monocle 3 needs a few GB of
memory for large sections: XeniumFlow limits the number of principal-graph nodes to
what fits in half of the available memory (about 2-3 GB for 60,000 cells). On
servers whose memory limit is lower than the memory the system reports, set
"Maximum principal graph nodes" on the page, or the environment variable
XS_DAVIS_TRAJECTORY_NODE_BUDGET (cells x nodes, for example 1e7). The
main installer
also attempts to cache SingleR references; inspect warnings for failed downloads.
If the enrichment caches are not supplied, prepare them online:

~~~sh
Rscript scripts/cache_enrichment_gene_sets.R
~~~

If data/example/xenium_skin_example.rds is supplied, no example rebuild is needed.
Otherwise, with the Python helper ready:

~~~sh
Rscript scripts/download_example.R
Rscript scripts/prepare_example.R
~~~

This downloads about 927 MiB of compressed public data and needs additional disk
space for extraction and processing. It retains all 62,074 source cells.
See ../DATA_SOURCES.md for provenance. Source archives may not be included in a
GitHub checkout.

Optional mixed-cell screening needs scDblFinder:

~~~r
BiocManager::install("scDblFinder", update = FALSE)
~~~

This is an exploratory sequencing-based method, not a validated Xenium doublet
caller. It is opt-in, uses a user-specified assumed rate within each sample, and
requires reviewed row selection and confirmation before removal. Reclustering
preserves original labels and exports a correspondence table, not a promise that
new cluster numbers stay identical.

Cell-Cell Communication runs the CellChat algorithm itself (CellChatDB human or
mouse, including multimeric complexes and cofactors, with spatial distance and
contact constraints), as in VisiumFlow. The compact single-gene reference CSVs
in data/lr_reference are kept for the R helper xs_lr_scores() (a quick
expression x adjacency screen) and can be rebuilt with
Rscript scripts/cache_lr_reference.R.

## Verify

Open Home and Manual; load the example or a small known dataset; inspect QC and
a spatial image; test a JPG figure and CSV table download. Check Run Log and
Session Info. Automated tests are available through Rscript scripts/run_tests.R
after preparing their data/reference dependencies. Browser checks and a fresh
Windows installation remain separate validation tasks.
