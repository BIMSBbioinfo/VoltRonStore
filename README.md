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
