# Getting started with rarefun

## 1 Introduction

The package `rarefun` provides functions for detecting and analyzing
rare events in environmental and ecological data, and for interpreting
and evaluating quantile regression models, which describe the tails of a
response distribution.

Install the latest release from CRAN and load the package:

``` r

# install.packages("rarefun")
library(rarefun)
```

Load the `ggplot2` package for plotting:

``` r

library(ggplot2)
theme_set(theme_minimal())
```

## 2 Package overview

The functionality is described in three vignettes, which use
environmental and fisheries data examples.

**Rare events: identification, visualization, and testing**
([`vignette("rare-events", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/rare-events.md))

- [`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
  removes trends (LOESS) or trends and seasonality (STL, Fourier) from a
  time series and flags rare events in the residuals;
- [`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
  and
  [`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
  detect anomalies with the isolation forest and DBSCAN in univariate or
  multivariate data;
- [`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md)
  computes the Matthews correlation coefficient between two binary
  series (such as rare-event indicators), with bootstrap p-values and
  confidence intervals that can account for autocorrelation;
- [`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md)
  detects heatwaves and cold spells following the marine heatwave
  definition of Hobday et al. (2016).

**Interpreting quantile regression models**
([`vignette("qr-interpretation", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/qr-interpretation.md))

- [`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
  computes partial dependence for several quantiles at once from
  quantile random forests (`ranger`) and linear quantile regressions
  ([`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html)).

**Goodness of fit for quantile regression**
([`vignette("qr-goodness-of-fit", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/qr-goodness-of-fit.md))

- [`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
  computes the mean pinball (check) loss;
- [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  computes the goodness-of-fit measures $`R^1`$ and ATWE of Haupt et
  al. (2011);
- [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  tests model skill by permuting the response and refitting the model.

The package also includes utilities described below and the dataset
`Annapolis` (daily maximum temperature and precipitation for Annapolis,
Maryland, 1980–2024).

A quick example: detect rare events in the annual flow of the Nile
River.

``` r

set.seed(1)
res_nile <- rare_residuals(Nile, method = "iforest", iforest_args = list(ntrees = 200))

ggplot(res_nile$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_nile$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(x = "Year", y = expression("Annual flow (10"^8*" m"^3*")"))
```

![Annual flow of the Nile River at Aswan with rare events (red)
identified with isolation
forest.](getting-started_files/figure-html/nile-1.png)

Figure 1: Annual flow of the Nile River at Aswan with rare events (red)
identified with isolation forest.

## 3 Utilities

### 3.1 Kneedle algorithm

The function
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md)
detects knee points in curves (Satopaa et al. 2011), which is useful for
choosing thresholds, as in elbow methods. In `rarefun`, it is used
internally by
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
to select the DBSCAN parameter `eps`. A common application is
identifying the number of principal components to keep by finding the
“elbow” in a scree plot (Figure [2](#fig:kneedle)).

``` r

pca_result <- prcomp(mtcars, scale. = TRUE)
variance_explained <- pca_result$sdev^2
pc_number <- seq_along(variance_explained)

(knee <- kneedle(pc_number, variance_explained))
#>         x         y 
#> 3.0000000 0.6271973
```

``` r

scree <- data.frame(pc = pc_number, variance = variance_explained)
knee_point <- data.frame(pc = unname(knee["x"]), variance = unname(knee["y"]))

ggplot(scree, aes(x = pc, y = variance)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    geom_point(data = knee_point, color = "red", size = 4) +
    labs(x = "Principal component", y = "Variance explained")
```

![PCA scree plot with the detected knee
point.](getting-started_files/figure-html/kneedle-1.png)

Figure 2: PCA scree plot with the detected knee point.

### 3.2 Spatial point matching

The function
[`match_spatial_points()`](https://vlyubchich.github.io/rarefun/reference/match_spatial_points.md)
matches each point in one dataset to the nearest point in another
dataset within a distance threshold, for example, to link survey
stations with environmental monitoring sites.

``` r

set.seed(123)
n1 <- 50
n2 <- 30
stations <- data.frame(
    lon = runif(n1, -77, -76),
    lat = runif(n1, 37, 39.5),
    id = paste0("A_", 1:n1)
)
monitors <- data.frame(
    lon = runif(n2, -77, -76),
    lat = runif(n2, 37, 39.5),
    id = paste0("B_", 1:n2)
)

# Match points within 10 km
matches <- match_spatial_points(stations, monitors, max_dist = 10000)
head(matches)
#>   id_stations lat_stations lon_stations id_monitors lat_monitors lon_monitors distance_m
#> 1         A_1     37.11458    -76.71242        <NA>           NA           NA         NA
#> 2         A_2     38.10550    -76.21169        <NA>           NA           NA         NA
#> 3         A_3     38.99731    -76.59102        <NA>           NA           NA         NA
#> 4         A_4     37.30475    -76.11698        <NA>           NA           NA         NA
#> 5         A_5     38.40237    -76.05953        <NA>           NA           NA         NA
#> 6         A_6     37.51633    -76.95444        B_28     37.54223    -76.90896     4942.8
```

Points without a match within the threshold get `NA` in the matched
columns. The output has one row per point in the first dataset:

``` r

nrow(matches) == nrow(stations)
#> [1] TRUE
```

## 4 Further reading

See the help pages for details, for example,
[`?rare_residuals`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md),
[`?partial_qrf`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md),
and
[`?permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md),
and the three topic vignettes listed above.
