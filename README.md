# rarefun: Functions for Rare Events Analysis

<!-- badges: start -->
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN status](https://www.r-pkg.org/badges/version/rarefun)](https://CRAN.R-project.org/package=rarefun)
[![R-CMD-check](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/vlyubchich/rarefun/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

## Overview

`rarefun` is an R package that provides a collection of functions for detecting and analyzing rare events in datasets. The package includes implementations of various anomaly detection methods and tools for spatial and temporal analysis of rare events.

## Features

- **Anomaly Detection Methods:**
  - Removing trend (and seasonality) to analyze rare events in residuals (`rare_residuals`), including the following techniques:
  - Isolation forest (`rare_iforest`)
  - DBSCAN clustering (`rare_dbscan`)
  
- **Spatial Analysis:**
  - Spatial point matching based on geographic corrdinates (`match_spatial_points`), including fast nearest neighbor search

- **Statistical Methods:**
  - Matthews Correlation Coefficient (`mcc`), including bootstrap confidence intervals
  - Kneedle algorithm for knee point detection (`kneedle`)

- **Quantile Regression:**
  - Partial dependence for quantile random forests and linear quantile regression (`partial_qrf`)
  - Pinball loss (`pinball_loss`) and goodness-of-fit metrics R1 and ATWE (`gof_qr`)
  - Permutation tests of quantile regression model skill (`permutation_test_qr`)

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

## Authors

- **Vyacheslav Lyubchich** (maintainer) - [ORCID: 0000-0001-7936-4285](https://orcid.org/0000-0001-7936-4285)
- **Geneviève Nesslage** - [ORCID: 0000-0003-1770-6803](https://orcid.org/0000-0003-1770-6803)

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Bug reports

If you encounter any bugs or issues, please report them at: https://github.com/vlyubchich/rarefun/issues
