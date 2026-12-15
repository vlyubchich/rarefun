# Match Spatial Points between Two Datasets

Matches each point in the first dataset (`A`) to the nearest point in
the second dataset (`B`) based on spatial coordinates (latitude and
longitude). The function supports both fast Euclidean distance-based
matching (using
[`RANN::nn2`](https://jefferislab.github.io/RANN/reference/nn2.html))
and slower, more accurate geodesic distance-based matching (using
[`geosphere::distGeo`](https://rdrr.io/pkg/geosphere/man/distGeo.html)).
Geodesic distances are always reported in the output, regardless of the
matching method. An optional maximum distance threshold can be applied
to filter matches.

## Usage

``` r
match_spatial_points(A, B, max_dist = Inf, fast = TRUE, ...)
```

## Arguments

- A:

  A data frame containing the first set of points with columns `id`
  (character or numeric identifier), `lat` (latitude in degrees, -90 to
  90), and `lon` (longitude in degrees, -180 to 180).

- B:

  A data frame containing the second set of points with columns `id`
  (character or numeric identifier), `lat` (latitude in degrees, -90 to
  90), and `lon` (longitude in degrees, -180 to 180).

- max_dist:

  Numeric, the maximum geodesic distance (in meters) for a valid match.
  Points with distances exceeding this threshold are assigned `NA` in
  the output. Default is `Inf` (no threshold).

- fast:

  Logical, indicating whether to use fast Euclidean distance-based
  matching (`TRUE`, default) via
  [`RANN::nn2`](https://jefferislab.github.io/RANN/reference/nn2.html)
  or slower geodesic distance-based matching (`FALSE`) via
  [`geosphere::distGeo`](https://rdrr.io/pkg/geosphere/man/distGeo.html).
  Regardless of the method, final distances are computed as geodesic
  distances.

- ...:

  Additional arguments passed to
  [`RANN::nn2`](https://jefferislab.github.io/RANN/reference/nn2.html)
  (if `fast = TRUE`).

## Value

A data frame with one row per point in `A`, containing the following
columns:

- `id_A`: Identifier of the point from `A`.

- `lat_A`: Latitude of the point from `A`.

- `lon_A`: Longitude of the point from `A`.

- `id_B`: Identifier of the nearest point from `B` (or `NA` if no match
  within `max_dist`).

- `lat_B`: Latitude of the nearest point from `B` (or `NA`).

- `lon_B`: Longitude of the nearest point from `B` (or `NA`).

- `distance_m`: Geodesic distance (in meters) to the nearest point in
  `B` (or `NA` if no match).

Column names are dynamically prefixed with the names of the input data
frames (e.g., `id_Aa` if `A` is named `Aa`).

## Details

The function matches each point in `A` to the nearest point in `B` based
on spatial coordinates. If `fast = TRUE`, it uses Euclidean distances
for matching (faster but less accurate for large distances) via
[`RANN::nn2`](https://jefferislab.github.io/RANN/reference/nn2.html). If
`fast = FALSE`, it computes geodesic distances for matching using
[`geosphere::distGeo`](https://rdrr.io/pkg/geosphere/man/distGeo.html),
which is more accurate but slower. In both cases, the reported
`distance_m` is the geodesic distance. If `max_dist` is specified,
matches exceeding this distance are replaced with `NA`. The function
handles empty inputs by returning an empty data frame with appropriate
column names.

## See also

[`distGeo`](https://rdrr.io/pkg/geosphere/man/distGeo.html),
[`nn2`](https://jefferislab.github.io/RANN/reference/nn2.html)

## Examples

``` r
if (requireNamespace("geosphere", quietly = TRUE) &&
    requireNamespace("RANN", quietly = TRUE)) {
# Example datasets
Aa <- data.frame(
  id = c("fish1", "fish2", "fish3"),
  lat = c(40.7128, 40.7228, 40.7328),
  lon = c(-74.0060, -74.0160, -74.0260)
)
Bb <- data.frame(
  id = c("grid1", "grid2"),
  lat = c(40.7000, 40.7500),
  lon = c(-74.0000, -74.0200)
)

# Fast matching (Euclidean-based)
match_spatial_points(Aa, Bb, fast = TRUE)

# Accurate matching (geodesic-based)
match_spatial_points(Aa, Bb, fast = FALSE)

# Apply maximum distance threshold
match_spatial_points(Aa, Bb, max_dist = 2000)
}
#>   id_Aa  lat_Aa  lon_Aa id_Bb lat_Bb lon_Bb distance_m
#> 1 fish1 40.7128 -74.006 grid1  40.70 -74.00   1509.146
#> 2 fish2 40.7228 -74.016  <NA>     NA     NA         NA
#> 3 fish3 40.7328 -74.026 grid2  40.75 -74.02   1976.128
```
