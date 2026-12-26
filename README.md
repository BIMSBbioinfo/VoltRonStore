# VoltRonStore

On-Disk support and dependencies for [VoltRon](https://github.com/BIMSBbioinfo/VoltRon).

## Installation

### From r-universe

The dependencies that are not on CRAN or Bioconductor (`VoltRon`, `HDF5DataFrame`, `ZarrDataFrame` and `BPCells`) are served by the
[bimsbbioinfo](https://bimsbbioinfo.r-universe.dev) and [bnprks](https://bnprks.r-universe.dev) universes, so both are needed
together with the Bioconductor repositories (with R version 4.6.0 or higher):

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

The dependencies are resolved from the `Additional_repositories` (the two r-universe repositories above) and
Bioconductor, as given in the `DESCRIPTION` file.
