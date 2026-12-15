# Detect Knee Point in a Curve Using the Kneedle Algorithm

This function implements the Kneedle algorithm to detect the "knee" or
"elbow" point in a curve, as described by Satopaa et al. (2011) . The
knee point is the point of maximum curvature, often used to identify a
transition in data behavior (e.g., optimal clustering parameters). The
algorithm normalizes the input data, computes the difference between the
curve and a reference line, and identifies the knee based on peaks in
the difference curve, adjusted by a sensitivity parameter.

## Usage

``` r
kneedle(x, y, decreasing = NULL, concave = NULL, sensitivity = 1)
```

## Arguments

- x:

  A numeric vector of x coordinates, strictly increasing or decreasing.

- y:

  A numeric vector of y coordinates, same length as `x`.

- decreasing:

  Logical, indicating if the curve is decreasing (TRUE) or increasing
  (FALSE). If NULL, the function estimates the direction based on the
  difference between the first and last y values (default: NULL).

- concave:

  Logical, indicating if the curve is concave (TRUE) or convex (FALSE).
  If NULL, the function estimates concavity based on the average second
  derivative of the data (default: NULL).

- sensitivity:

  Numeric, sensitivity for detecting the knee point. Higher values make
  the algorithm more selective, requiring a stronger peak to identify
  the knee (default: 1).

## Value

A named numeric vector of length 2 (`x` and `y`) containing the
coordinates of the detected knee point. If no knee is found, returns
`c(x = NA, y = NA)`. This can occur when the curve is too smooth or
lacks a clear inflection point.

## Details

The code is adapted from
<https://github.com/etam4260/kneedle/blob/main/R/kneedle.R> (copyright
2022 kneedle authors), licensed under the MIT license.

The Kneedle algorithm detects the knee point by normalizing the input
data to \[0, 1\], computing the difference between the normalized curve
and a reference line (x = y or x = 1 - y, depending on direction and
concavity), and identifying peaks in the difference curve. The first
peak exceeding a threshold (adjusted by `sensitivity`) is selected as
the knee. The function automatically estimates `decreasing` and
`concave` if not specified, using the slope from the first to last point
and the average second derivative, respectively.

## References

Satopaa V, Albrecht J, Irwin D, Raghavan B (2011). “Finding a "Kneedle"
in a Haystack: Detecting Knee Points in System Behavior.” In
*Proceedings of the 2011 31st International Conference on Distributed
Computing Systems Workshops*, 166–171.
[doi:10.1109/ICDCSW.2011.20](https://doi.org/10.1109/ICDCSW.2011.20) .

## See also

Other anomaly detection:
[`print.rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/print.rare_heatwaves.md),
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md),
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md),
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)

## Examples

``` r
# \donttest{
# Example with synthetic data
x <- 1:10
y <- c(1, 2, 3, 4, 10, 20, 30, 40, 50, 60)
knee <- kneedle(x, y, sensitivity = 1)
plot(x, y, type = "l", main = "Knee Point Detection")
points(knee[1], knee[2], col = "red", pch = 19)

# }
```
