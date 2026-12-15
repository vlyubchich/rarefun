# Detect Rare Events Using Isolation Forest

This function applies an isolation forest algorithm (Liu et al. 2008) in
a dataset using the `isotree` package. It fits a model, computes anomaly
scores, and classifies observations based on a specified threshold.

## Usage

``` r
rare_iforest(
  x,
  ndim = 1,
  ntrees = 500,
  missing_action = "fail",
  scoring_metric = "adj_depth",
  penalize_range = TRUE,
  nthreads = getOption("rarefun.nthreads", 1L),
  threshold = 0.5,
  sample_size = NULL,
  ...
)
```

## Arguments

- x:

  A numeric matrix or data frame with no missing values (unless
  `missing_action` is set to handle them). Rows are observations, and
  columns are features.

- ndim:

  Integer, number of dimensions to split at each node (default: 1).
  Higher values may improve detection for multivariate anomalies.

- ntrees:

  Integer, number of trees in the forest (default: 500). More trees
  generally improve stability but increase computation time.

- missing_action:

  Character, how to handle missing values: 'fail', 'impute', or 'auto'
  (default: 'fail').

- scoring_metric:

  Character, scoring method for anomalies: 'depth', 'adj_depth', or
  'density' (default: 'adj_depth').

- penalize_range:

  Logical, whether to penalize features with smaller ranges (default:
  TRUE).

- nthreads:

  Integer, number of threads used by `isotree` (default:
  `getOption("rarefun.nthreads", 1L)`). Set, for example,
  `options(rarefun.nthreads = 4)` to use more threads by default; this
  option is also used by
  [`rare_residuals`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md).

- threshold:

  Numeric, anomaly score threshold for classifying rare events (default:
  0.5). Scores above this value are classified as anomalies. Higher
  values are more conservative.

- sample_size:

  Integer or fraction, number or proportion of rows to sample for
  training (default: NULL, uses all rows). If \<= 1, interpreted as a
  fraction; otherwise as an absolute count.

- ...:

  Additional arguments passed to
  [`isotree::isolation.forest`](https://rdrr.io/pkg/isotree/man/isolation.forest.html).
  If `seed` is not supplied here, it is drawn from R's random-number
  generator, so [`set.seed()`](https://rdrr.io/r/base/Random.html) makes
  the results reproducible.

## Value

A list containing:

- `scores`: Numeric vector of anomaly scores for each observation.

- `is_anomaly`: Logical vector indicating whether each observation is an
  anomaly (score \> threshold).

- `model`: The fitted `isotree` isolation forest model.

## References

Liu FT, Ting KM, Zhou Z (2008). “Isolation Forest.” In *2008 Eighth IEEE
International Conference on Data Mining*, 413–422.
[doi:10.1109/ICDM.2008.17](https://doi.org/10.1109/ICDM.2008.17) .

## See also

[`rare_dbscan`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`rare_residuals`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)

Other anomaly detection:
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md),
[`print.rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/print.rare_heatwaves.md),
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md),
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)

## Examples

``` r
# \donttest{
set.seed(123)
data <- matrix(rnorm(1000), nrow = 500)
data[1:5, ] <- data[1:5, ] + 10  # Add some outliers
result <- rare_iforest(data, ntrees = 100, threshold = 0.7)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>   495     5 
plot(data, col = ifelse(result$is_anomaly, "red", "blue"), pch = 19)


result <- rare_iforest(iris[, 1:4], threshold = 0.5)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>   141     9 

result <- rare_iforest(swiss, threshold = 0.5)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>    44     3 
# }
```
