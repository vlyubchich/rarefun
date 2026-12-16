# Detect Rare Events Using DBSCAN

This function applies the DBSCAN (Density-Based Spatial Clustering of
Applications with Noise) algorithm of Ester et al. (1996) to identify
rare events (anomalies) in a dataset using the `dbscan` package. Points
assigned to the noise cluster (label 0) are considered rare events. The
function computes cluster assignments and returns anomaly labels and
scores based on the DBSCAN model.

## Usage

``` r
rare_dbscan(x, eps = NULL, minPts = NULL, scale = TRUE, ...)
```

## Arguments

- x:

  A numeric matrix or data frame with no missing values. Rows are
  observations, and columns are features.

- eps:

  Numeric, the maximum distance between two points for them to be
  considered in the same neighborhood (default: NULL, estimated using
  k-nearest neighbors).

- minPts:

  Integer, the minimum number of points required to form a dense region
  (default: NULL, computed as max(2 \* ncol(x), 3)).

- scale:

  Logical, whether to scale the data to have mean 0 and standard
  deviation 1 before clustering (default: TRUE).

- ...:

  Additional arguments passed to
  [`dbscan::dbscan`](https://michael.hahsler.net/dbscan/reference/dbscan.html).

## Value

A list containing:

- `scores`: Numeric vector of approximate anomaly scores (distances to
  the `(minPts - 1)`-th nearest neighbor, rescaled to \[0, 1\]; higher
  values indicate more likely anomalies). Note: These are heuristic
  scores and may not align perfectly with DBSCAN's clustering decisions.

- `is_anomaly`: Logical vector indicating whether each observation is a
  rare event (TRUE for noise points, cluster label 0).

- `cluster`: Integer vector of cluster assignments (0 for noise, 1+ for
  clusters).

- `model`: The fitted DBSCAN model object.

## Details

DBSCAN identifies clusters based on density, labeling points that do not
belong to any dense cluster as noise (cluster 0), which are treated as
rare events. If `eps` is not specified, it is estimated using the
kneedle algorithm of Satopaa et al. (2011) on the sorted k-nearest
neighbor distances (where k = `minPts - 1`). If `minPts` is not
specified, it is computed as max(2 \* ncol(x), 3). Scaling is
recommended to ensure features contribute equally to distance
calculations. The `scores` are approximate, based on k-nearest neighbor
distances, and should be interpreted cautiously.

## References

Ester M, Kriegel H, Sander J, Xu X (1996). “A density-based algorithm
for discovering clusters in large spatial databases with noise.” In
*Proceedings of the Second International Conference on Knowledge
Discovery and Data Mining*, 226–231.
<https://dl.acm.org/doi/10.5555/3001460.3001507>.  
  
Satopaa V, Albrecht J, Irwin D, Raghavan B (2011). “Finding a "Kneedle"
in a Haystack: Detecting Knee Points in System Behavior.” In
*Proceedings of the 2011 31st International Conference on Distributed
Computing Systems Workshops*, 166–171.
[doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20) .

## See also

[`rare_iforest`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md),
[`rare_residuals`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md),
[`kneedle`](https://vlyubchich.github.io/rarefun/reference/kneedle.md)

Other anomaly detection:
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md),
[`print.rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/print.rare_heatwaves.md),
[`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md),
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md),
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)

## Examples

``` r
# \donttest{
set.seed(123)
data <- matrix(rnorm(1000), nrow = 500)
data[1:5, ] <- data[1:5, ] + 10  # Add some outliers
result <- rare_dbscan(data)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>   442    58 
plot(data, col = ifelse(result$is_anomaly, "red", "blue"), pch = 19)


result <- rare_dbscan(iris[, 1:4], minPts = 20)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>   144     6 

result <- rare_dbscan(swiss)
table(result$is_anomaly)
#> 
#> FALSE  TRUE 
#>    45     2 
# }
```
