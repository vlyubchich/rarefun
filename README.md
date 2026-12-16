# rarefun: Functions for Rare Events Analysis

<!-- badges: start -->
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN status](https://www.r-pkg.org/badges/version/rarefun)](https://CRAN.R-project.org/package=rarefun)
[![R-CMD-check](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Overview

[`rarefun`](https://vlyubchich.github.io/rarefun/) is an R package for detecting and analyzing rare events in environmental and ecological data, and for interpreting and evaluating quantile regression models, which describe the tails of a response distribution.

## Features

- **Anomaly detection:**
  - Removing trend (and seasonality) to analyze rare events in residuals (`rare_residuals`), using:
    - isolation forest (`rare_iforest`)
    - DBSCAN clustering (`rare_dbscan`), with the Kneedle algorithm for parameter selection (`kneedle`)
  - Heatwaves and cold spells following Hobday et al. (2016) (`rare_heatwaves`)

- **Association between rare events:**
  - Matthews correlation coefficient with bootstrap p-values and confidence intervals, including a block bootstrap for time series (`mcc`)

- **Quantile regression:**
  - Partial dependence for quantile random forests and linear quantile regression (`partial_qrf`)
  - Pinball loss (`pinball_loss`) and goodness-of-fit measures R1 and ATWE (`gof_qr`)
  - Permutation tests of quantile regression model skill, with optional parallel computing (`permutation_test_qr`)

- **Spatial utilities:**
  - Matching points based on geographic coordinates (`match_spatial_points`), including fast nearest neighbor search


## Installation

Install the released version from CRAN:

```r
install.packages("rarefun")
```

Install the development version from GitHub:

```r
# install.packages("devtools")
devtools::install_github("vlyubchich/rarefun")
```

To install the GitHub version with the vignettes built locally, which requires the suggested packages (`bookdown`, `knitr`, `rmarkdown`) and Pandoc:

```r
devtools::install_github("vlyubchich/rarefun",
                         build_vignettes = TRUE,
                         dependencies = TRUE)
browseVignettes("rarefun")
```

If you have a local clone of the repository, you can also build the vignettes from the package root with `devtools::build_vignettes()`. The rendered vignettes are then listed by `browseVignettes("rarefun")`.

## Usage

```r
library(rarefun)

# Detect rare events in the daily maximum temperature of Annapolis, Maryland, USA (1980-2024)
data(Annapolis)
x <- data.frame(time = Annapolis$date, value = Annapolis$tmax)

result <- rare_residuals(x,
                         seasonal = TRUE, period = 365.25,
                         method = "iforest",
                         iforest_args = list(ntrees = 100))
table(result$data$is_anomaly_iforest)
```

The dataset `Annapolis` also includes daily precipitation (`pcp`). See `?Annapolis` for details and `?rare_residuals` for more options.

## Citation

```r
citation("rarefun")
```

## Authors

- **Vyacheslav Lyubchich** (maintainer) - [ORCID: 0000-0001-7936-4285](https://orcid.org/0000-0001-7936-4285)
- **Geneviève Nesslage** - [ORCID: 0000-0003-1770-6803](https://orcid.org/0000-0003-1770-6803)

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Bug reports

If you encounter any bugs or issues, please report them at: https://github.com/vlyubchich/rarefun/issues
