# VoltRonStore

On-Disk support and dependencies for [VoltRon](https://github.com/BIMSBbioinfo/VoltRon).

## Installation

### From r-universe

You can install for Linux, Windows and MacOS builds via r-universe which you require R version >= 4.6.0:

``` r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
install.packages(
    "VoltRonStore",
    repos = c(
        "https://bimsbbioinfo.r-universe.dev",
        "https://bnprks.r-universe.dev",
        BiocManager::repositories()
    )
)
```

### From GitHub

Install from the GitHub repository using devtools (with R version 4.3.0 or higher):

``` r
if (!require("devtools", quietly = TRUE))
    install.packages("devtools")
devtools::install_github("BIMSBbioinfo/VoltRonStore")
```

BPCells is installed from the `companion_tools` branch of [BIMSBbioinfo/BPCells](https://github.com/BIMSBbioinfo/BPCells/tree/companion_tools), which BPCellsZarr needs.

### Zarr stores with BPCells (optional)

With [BPCellsZarr](https://github.com/BIMSBbioinfo/BPCellsZarr) installed, `saveVoltRon(format = "ZarrVoltRon")` writes the feature x observation matrices as BPCells matrices. Without it, or with `feature.vs.obs.engine = "DelayedArray"`, they are written with DelayedArray. To install it from r-universe:

``` r
install.packages("BPCellsZarr", repos = c("https://bimsbbioinfo.r-universe.dev", getOption("repos")))
```
