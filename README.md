# rarefun: Functions for Rare Events Analysis

<!-- badges: start -->
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN status](https://www.r-pkg.org/badges/version/rarefun)](https://CRAN.R-project.org/package=rarefun)
[![R-CMD-check](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Overview

`rarefun` is an R package for detecting and analyzing rare events in environmental and ecological data, and for interpreting and evaluating quantile regression models, which describe the tails of a response distribution.

Website: https://vlyubchich.github.io/rarefun/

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

## Vignettes

```r
vignette("getting-started", package = "rarefun")    # overview
vignette("rare-events", package = "rarefun")        # rare events: identification, visualization, testing
vignette("qr-interpretation", package = "rarefun")  # partial dependence for quantile regression
vignette("qr-goodness-of-fit", package = "rarefun") # goodness of fit for quantile regression
```

To build the vignettes when installing from GitHub, use
`devtools::install_github("vlyubchich/rarefun", build_vignettes = TRUE)`.

## Installation

You can install the development version of rarefun from GitHub:

```r
# install.packages("devtools")
devtools::install_github("vlyubchich/rarefun")
```

## Usage

```r
library(rarefun)

# Example: Detect anomalies using Isolation Forest
set.seed(123)
data <- matrix(rnorm(1000), nrow = 500)
data[1:5, ] <- data[1:5, ] + 10  # Add some outliers

result <- rare_iforest(data, ntrees = 100, threshold = 0.7)
table(result$is_anomaly)
```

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
