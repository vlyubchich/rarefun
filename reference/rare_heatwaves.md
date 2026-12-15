# Detect Heatwaves (or Cold Spells) Using heatwaveR

This is a thin wrapper around heatwaveR that detects discrete,
prolonged, anomalous high-temperature events (Hobday et al. 2016) . It
constructs a seasonal climatology and a percentile-based threshold, and
then identifies events that exceed the threshold for a minimum duration.

## Usage

``` r
rare_heatwaves(
  data,
  date_col = "date",
  value_col = "value",
  climatology_period = NULL,
  pctile = 90,
  min_duration = 5,
  cold_spells = FALSE,
  ...
)
```

## Arguments

- data:

  A data.frame (or tibble) containing a Date column and a numeric
  temperature column.

- date_col:

  Name of the Date column (default: "date").

- value_col:

  Name of the numeric temperature column (default: "value").

- climatology_period:

  Length-2 character vector with start and end dates (inclusive) for the
  fixed long-term climatology period, e.g.,
  c("1981-01-01","2010-12-31"). Defaults to Hobday-style 30-year period
  if present in the data; otherwise the range of available dates will be
  used.

- pctile:

  Percentile threshold for events (default: 90 for 90th percentile).

- min_duration:

  Minimum consecutive days above threshold to define an event (default:
  5).

- cold_spells:

  Logical; if TRUE, detect cold-spells (events below the threshold)
  instead of heatwaves (default: FALSE).

- ...:

  Additional arguments passed to heatwaveR::ts2clm() or
  heatwaveR::detect_event().

## Value

A list with class "rare_heatwaves" containing:

- data:

  A data.frame with the full time series, seasonal climatology,
  threshold, and event indicators (follows heatwaveR column naming
  conventions).

- events:

  A data.frame summarising detected events (start, peak, end, duration,
  intensities, rates, etc.).

- params:

  A list of key parameters used: pctile, min_duration,
  climatology_period, and cold_spells.

## Details

This function uses heatwaveR::ts2clm() to compute a seasonal climatology
and a percentile-based threshold over a fixed climatology window, then
heatwaveR::detect_event() to detect events. It assumes daily data. If
your data are not daily, aggregate or resample to daily before calling
this function to ensure meaningful climatologies and durations in days.

Printing the result shows a compact summary of the settings and the
number, duration, and maximum intensity of events.

## References

Hobday AJ, Alexander LV, Perkins SE, Smale DA, Straub SC, Oliver ECJ,
Benthuysen JA, Burrows MT, Donat MG, Feng M, Holbrook NJ, Moore PJ,
Scannell HA, Gupta AS, Wernberg T (2016). “A hierarchical approach to
defining marine heatwaves.” *Progress in Oceanography*, **141**,
227–238.
[doi:10.1016/j.pocean.2015.12.014](https://doi.org/10.1016/j.pocean.2015.12.014)
.

## See also

Other anomaly detection:
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md),
[`print.rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/print.rare_heatwaves.md),
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md),
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)

## Examples

``` r
# \donttest{
if (requireNamespace("heatwaveR", quietly = TRUE)) {
# Example with Annapolis data
data(Annapolis)
summary(Annapolis)

# Detect heatwaves
hw <- rare_heatwaves(Annapolis, date_col = "date", value_col = "tmax",
                     cold_spells = FALSE,
                     pctile = 90, min_duration = 5)

# Detected events
head(hw$events)
tail(hw$events)

# Flagged days in the full series
table(hw$data$event)

# Detect cold spells
cs <- rare_heatwaves(Annapolis, date_col = "date", value_col = "tmax",
                     cold_spells = TRUE,
                     pctile = 10, min_duration = 5)

# Detected events
head(cs$events)
tail(cs$events)

# Flagged days in the full series
table(cs$data$event)

# Compact summary
cs
}
#> 
#> Cold spells detected with heatwaveR (Hobday et al. 2016)
#> 
#> Data: 1980-01-01 to 2024-12-30 (16436 days)
#> Climatology period: 1980-01-01 to 2009-12-31
#> Threshold: 10th percentile; minimum duration: 5 days
#> 
#> Events: 33
#> Total event days: 191
#> Duration (days): median 5, max 18
#> Most intense event: 2015-02-15 to 2015-02-21 (maximum intensity -16.2)
#> 
#> Use $events for the event table and $data for the daily series.
# }
```
