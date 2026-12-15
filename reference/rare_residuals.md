# Detect Rare Events in Time Series Residuals

This function filters a time series to compute residuals using STL
decomposition (for seasonal data) or LOESS smoothing (for non-seasonal
data) and identifies rare events (anomalies) in the residuals using
Isolation Forest or DBSCAN. For seasonal time series, it applies STL
decomposition and full-length Fourier smoothing separately to model
periodic structure and estimate residuals.

## Usage

``` r
rare_residuals(
  x,
  seasonal = FALSE,
  period = NULL,
  method = c("all", "iforest", "dbscan"),
  fourier_terms = 2,
  stl_args = list(),
  loess_args = list(),
  climatology_period = NULL,
  iforest_args = list(),
  dbscan_args = list()
)
```

## Arguments

- x:

  A numeric vector (time series values), a univariate `ts` object, or a
  data frame with columns `time` (numeric or Date) and `value`
  (numeric). If a vector, assumes regular time steps starting from 1. If
  a `ts` is provided, the time index is derived via `stats::time(x)`.

- seasonal:

  Logical, indicating if the time series is seasonal (TRUE) or
  non-seasonal (FALSE) (default: FALSE). If `x` is a univariate `ts`
  object with `frequency(x) > 1`, the function will automatically treat
  the series as seasonal (i.e., set `seasonal = TRUE`).

- period:

  Numeric, the period of seasonality, e.g., 12 for monthly or 365.25 for
  daily data (default: NULL). If NULL and `seasonal == TRUE`, the period
  is automatically determined. For `ts` input, `frequency(x)` is used;
  otherwise, it is estimated using spectral analysis.

- method:

  Character, specifying the anomaly detection method: "iforest",
  "dbscan", or "all" (default: "all").

- fourier_terms:

  Integer, number of Fourier term pairs for seasonal modeling in Fourier
  smoothing (default: 2).

- stl_args:

  A named list of arguments passed to
  [`stats::stl()`](https://rdrr.io/r/stats/stl.html) for detrending and
  deseasonalizing `x`. Default: empty list
  [`list()`](https://rdrr.io/r/base/list.html). If not provided or
  empty, dynamic defaults for stable seasonal decomposition are used:
  `s.window` is the nearest odd to `max(7, 1.5 * period)`, `t.window` is
  the nearest odd to `max(13, 1.5 * period)`, and `robust = TRUE`. If
  you provide a partial list, missing keys are filled with these dynamic
  defaults.

- loess_args:

  A named list of arguments passed to
  [`stats::loess()`](https://rdrr.io/r/stats/loess.html) for
  non-seasonal smoothing. Default:
  [`list()`](https://rdrr.io/r/base/list.html). If not provided or
  empty, defaults `span = 0.75` and `degree = 1` are used. If you
  provide a partial list, missing keys are filled with these defaults.
  The formula is set to `value ~ time` unless you explicitly provide
  `formula`.

- climatology_period:

  Length-2 character vector with start and end dates (inclusive) for the
  climatology period used to estimate Fourier decomposition in seasonal
  data, e.g., c("1981-01-01","2010-12-31"). Only used when
  `seasonal = TRUE` and `time` is Date. Defaults to a 30-year period if
  available in the data; otherwise the full range of available dates is
  used.

- iforest_args:

  A named list of arguments passed to
  [`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
  (e.g., `list(ntrees = 200)`). Default:
  [`list()`](https://rdrr.io/r/base/list.html).

- dbscan_args:

  A named list of arguments passed to
  [`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
  (e.g., `list(minPts = 10)`). Default:
  [`list()`](https://rdrr.io/r/base/list.html).

## Value

A list containing:

- `data`: A data frame with:

  - `time`: Input time points.

  - `value`: Original time series values.

  - `residual`: Residuals from STL (seasonal) or LOESS (non-seasonal)
    smoothing.

  - `residual_fourier`: Deviations from the fixed Fourier climatology
    (mean level plus seasonal cycle estimated on `climatology_period`),
    if `seasonal = TRUE`; `NA` otherwise.

  - `is_anomaly_iforest`: Logical, anomalies from Isolation Forest (if
    applicable).

  - `is_anomaly_dbscan`: Logical, anomalies from DBSCAN (if applicable).

  - `score_iforest`: Anomaly scores from Isolation Forest.

  - `score_dbscan`: Anomaly scores from DBSCAN.

- `params`: A list of parameters used, including `period`,
  `climatology_period` (if seasonal data with Date time index), and
  `method`.

## Details

For non-seasonal data, residuals are computed using LOESS with `time` as
the predictor. For seasonal data, residuals are computed twice: (1)
using STL decomposition to extract the remainder component, and (2)
using a full-length Fourier series to capture fixed periodicity. The STL
seasonal component is smoothed using the `s.window` parameter (numeric
for flexible smoothing, "periodic" for fixed seasonality). Rare events
are detected in STL (or LOESS for non-seasonal) residuals using
`rare_iforest` or `rare_dbscan`. The period is estimated via spectral
analysis if not provided. Input validation prevents coercion errors.
Separate argument lists (`stl_args`, `iforest_args`, `dbscan_args`)
ensure function-specific parameters are passed correctly.

For seasonal data with Date-based time indices, the `climatology_period`
parameter allows specification of a reference period for estimating the
Fourier climatology. The Fourier model (intercept plus `fourier_terms`
pairs of sine and cosine terms) is fitted to the original values using
only data within this period and then predicted for the whole series.
Unlike the STL residuals, which adapt to changes in trend and
seasonality, `residual_fourier` therefore measures departures from the
fixed baseline, including long-term changes in level. This is useful for
detecting shifts relative to a baseline climatology. For non-Date time
indices, the Fourier climatology is estimated on the full series.

If `x` is a univariate `ts` object with `frequency(x) > 1`, the function
will automatically treat the series as seasonal (i.e., set
`seasonal = TRUE`). When `period` is not provided, `frequency(x)` will
be used.

## See also

[`rare_iforest`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md),
[`rare_dbscan`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`mcc`](https://vlyubchich.github.io/rarefun/reference/mcc.md),
[`stl`](https://rdrr.io/r/stats/stl.html)

Other anomaly detection:
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md),
[`print.rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/print.rare_heatwaves.md),
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md),
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)

## Examples

``` r
# \donttest{
# Annapolis temperature (seasonal, Date index)
data(Annapolis)
x <- data.frame(time = Annapolis$date, value = Annapolis$tmax)
result_tmax <- rare_residuals(x,
                         seasonal = TRUE, period = 365.25,
                         method = "iforest",
                         iforest_args = list(ntrees = 100))
plot(result_tmax$data$time, result_tmax$data$value, type = "l", las = 1,
     xlab = "Date", ylab = "Temperature (°C)",
     main = "Anomalies in Annapolis daily maximum temperature",
)
anomaly_sign <- sign(result_tmax$data$residual[result_tmax$data$is_anomaly_iforest])
points(result_tmax$data$time[result_tmax$data$is_anomaly_iforest],
       result_tmax$data$value[result_tmax$data$is_anomaly_iforest],
       col = c("blue", NA, "red")[anomaly_sign + 2],
       pch = 19)


# Annapolis annual fish catch example (hypothetical data)
years <- 1990:2024
# Annual fish catch (tonnes)
fish_catch <- c(505, 493, 498, 487, 450, 479, 488, 472, 465, 476,
                458, 466, 453, 461, 500, 447, 441, 435, 428, 443,
                425, 418, 432, 421, 345, 412, 407, 418, 405, 397,
                411, 403, 395, 408, 391)
result_fish <- rare_residuals(data.frame(time = years, value = fish_catch),
                              method = "iforest",
                              iforest_args = list(ntrees = 100))

# Aggregate Annapolis daily data to identify rare warm spring years
# and test association with rare fish-catch years
spring_months <- c(3, 4, 5)
tmax_year <- as.integer(format(result_tmax$data$time, "%Y"))
tmax_month <- as.integer(format(result_tmax$data$time, "%m"))
is_spring <- tmax_month %in% spring_months & tmax_year %in% years
warm_spring_anomaly <- with(result_tmax$data, is_anomaly_iforest & residual > 0)
rare_tmax_spring <- tapply(warm_spring_anomaly[is_spring],
                           tmax_year[is_spring], any)

# Test association between rare fish-catch years and rare warm years
mcc_result <- mcc(result_fish$data$is_anomaly_iforest,
                  rare_tmax_spring,
                  ts = TRUE, bootstrap_reps = 999)
#> Warning: No positive_class specified. Inferred positive class: TRUE
#> Warning: Chi-squared approximation may be incorrect
mcc_result$mcc
#> [1] -0.05337605
mcc_result$mcc_bootstrap_pv
#> [1] 0.8938939

# Classic data example (ts input)
result_AirPassengers <- rare_residuals(AirPassengers,
                                      method = "iforest",
                                      iforest_args = list(ntrees = 100,
                                                          threshold = 0.6))
#> Detected 'ts' with frequency > 1; setting seasonal = TRUE.
#> `period` not specified. Using ts frequency: 12.
# View results
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  ggplot2::ggplot(result_AirPassengers$data, aes(x = time, y = value)) +
     geom_line(color = "gray") +
     geom_point(aes(color = is_anomaly_iforest)) +
     labs(title = "Anomaly detection in AirPassengers using isolation forest",
          x = "Time",
          y = "Number of passengers",
          color = "Anomaly status") +
     scale_color_manual(values = c("gray", "red"), labels = c("Normal", "Anomaly")) +
     theme_minimal()
}
#> Don't know how to automatically pick scale for object of type <ts>. Defaulting
#> to continuous.

# }
```
