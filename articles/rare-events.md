# Rare events: identification, visualization, and testing

## 1 Introduction

This vignette shows how to identify rare events (anomalies) in time
series with `rarefun`, visualize them, and test whether rare events in
two series co-occur more often than expected by chance. The workflow is:

1.  remove the smooth trend (and seasonality) from a series and flag
    unusual residuals with
    [`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md),
    which uses the isolation forest (Liu et al. 2008) and DBSCAN (Ester
    et al. 1996);
2.  plot the flagged events;
3.  quantify the association between two sets of rare events with the
    Matthews correlation coefficient using
    [`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md);
4.  for daily temperature data, detect prolonged heatwaves and cold
    spells with
    [`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md)
    (Hobday et al. 2016).

``` r

library(rarefun)
library(dplyr)
library(ggplot2)
theme_set(theme_minimal())
library(patchwork)
```

## 2 Residual-based anomaly detection (non-seasonal time series)

### 2.1 Minimal example

As a minimal example, we use the built-in `BJsales` and `BJsales.lead`
non-seasonal time series (Figure [1](#fig:BJsales)). The leading
indicator `BJsales.lead` is known to lead `BJsales` by about 3 time
steps, which makes these series convenient for illustrating tests of
lagged associations.

``` r

par(mfrow = c(1, 2))
plot(BJsales, ylab = "BJsales", xlab = "Time", las = 1)
grid()
plot(BJsales.lead, ylab = "BJsales.lead", xlab = "Time", las = 1)
grid()
```

![BJsales and BJsales.lead time
series.](rare-events_files/figure-html/BJsales-1.png)

Figure 1: BJsales and BJsales.lead time series.

``` r

par(mfrow = c(1, 1))
```

**First, detect anomalies** in each time series using the function
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md),
which removes smooth trends and identifies rare events in the residuals.
Since the trends in the data are not very smooth, we use a small span
for the locally weighted regression (LOESS) smoother, for the smooth to
be more local. We use `ntrees = 100` for the isolation forest to speed
up the computation (increase `ntrees` for more consistent results).

``` r

set.seed(123)
res_sales <- rare_residuals(BJsales,
                            loess_args = list(span = 0.1),
                            iforest_args = list(ntrees = 100))
res_lead <- rare_residuals(BJsales.lead,
                           loess_args = list(span = 0.1),
                           iforest_args = list(ntrees = 100))
```

**Second, visualize the identified anomalies** (Figure
[2](#fig:rareBJsales)).

``` r

p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with isolation forest",
         x = "Time", y = "BJsales")

p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with isolation forest",
         x = "Time", y = "BJsales.lead")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")
```

![Anomalies detected in BJsales and BJsales.lead using isolation
forest.](rare-events_files/figure-html/rareBJsales-1.png)

Figure 2: Anomalies detected in BJsales and BJsales.lead using isolation
forest.

**Third, study the associations** between the rare events in these two
time series. Use `ts = TRUE` so that the time series structure is taken
into account (block bootstrap) when computing the p-value for the
Matthews correlation coefficient (MCC). The `positive_class` argument
defines the label for the rare events. The contemporaneous associations
are as follows:

``` r

res0 <- mcc(res_sales$data$is_anomaly_iforest,
            res_lead$data$is_anomaly_iforest,
            positive_class = "TRUE",
            ts = TRUE)
#> Warning in chisq.test(conf_matrix, correct = TRUE): Chi-squared approximation may be incorrect
res0$mcc_bootstrap_pv
#> [1] 0.4614615
res0$chi_square_test$p.value
#> [1] 0.610301
```

Since `BJsales.lead` leads `BJsales` by about 3 time steps, we also
explore associations between rare events at lag 3 (now displaying all
outputs of the function):

``` r

mcc(res_sales$data$is_anomaly_iforest,
    dplyr::lag(res_lead$data$is_anomaly_iforest, 3),
    positive_class = "TRUE",
    ts = TRUE)
#> Warning in chisq.test(conf_matrix, correct = TRUE): Chi-squared approximation may be incorrect
#> 
#> Matthews correlation coefficient
#> 
#> Confusion matrix (positive class: TRUE):
#>                                  dplyr::lag(res_lead$data$is_anomaly_iforest, 3)
#> res_sales$data$is_anomaly_iforest TRUE FALSE
#>                             TRUE     7     4
#>                             FALSE    7   129
#> 
#> MCC: 0.5243
#> Chi-squared test p-value: 5.799e-09
#> Bootstrap p-value (block bootstrap, 999 replicates): 0.001001
#> 95% bootstrap CI: [0.2136, 0.7536]
```

**Finally, extract the identified rare events** for `BJsales.lead` and
classify them as positive or negative anomalies:

``` r

res_lead$data |>
    filter(is_anomaly_iforest) |>
    mutate(type = ifelse(residual > 0, "positive", "negative")) |>
    select(time, value, type)
#>    time value     type
#> 1     4  9.75 negative
#> 2    14 11.20 positive
#> 3    17 10.48 negative
#> 4    25 11.94 positive
#> 5    28 10.96 negative
#> 6    37 10.38 negative
#> 7    44 11.91 positive
#> 8    45 11.69 positive
#> 9    63 10.34 negative
#> 10   87 12.62 positive
#> 11   91 13.01 positive
#> 12  103 12.47 negative
#> 13  104 12.47 negative
#> 14  114 13.87 positive
```

### 2.2 Extended analysis

The function
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
also applies the DBSCAN method by default (Figure
[3](#fig:rareBJsalesDBSCAN); the argument `method` controls which
methods are used), and the same analysis with
[`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md) can be
performed on the DBSCAN flags.

``` r

p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_dbscan),
               color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with DBSCAN",
         x = "Time", y = "BJsales")

p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_dbscan),
               color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with DBSCAN",
         x = "Time", y = "BJsales.lead")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")
```

![Anomalies detected in BJsales and BJsales.lead using
DBSCAN.](rare-events_files/figure-html/rareBJsalesDBSCAN-1.png)

Figure 3: Anomalies detected in BJsales and BJsales.lead using DBSCAN.

The
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
output provides anomaly scores for each method that can be used to
customize the anomaly detection further. The scores range from 0 to 1,
with higher values indicating more anomalous points. Thus, we can make
the threshold more or less strict without re-running the code. For
example, a sensitivity analysis counting the number of rare events for
several isolation forest thresholds:

``` r

thresholds <- seq(0.4, 0.9, by = 0.1)
results_list <- sapply(thresholds, function(thresh)
    sum(res_sales$data$score_iforest > thresh)
)
names(results_list) <- paste0("Threshold_", thresholds)
results_list
#> Threshold_0.4 Threshold_0.5 Threshold_0.6 Threshold_0.7 Threshold_0.8 Threshold_0.9 
#>            38            11             5             1             1             0
```

The output also contains the original data (`value`) and the residuals
from the LOESS/STL smoother (`residual`), which can be analyzed further
(Figure [4](#fig:trendBJsales)).

``` r

p1 <- ggplot(res_sales$data, aes(x = time, y = value - residual)) +
    geom_line() +
    labs(title = "BJsales trend", x = "Time", y = "BJsales")

p2 <- ggplot(res_sales$data, aes(x = time, y = residual)) +
    geom_line() +
    labs(title = "BJsales trend residuals", x = "Time", y = "BJsales")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")
```

![BJsales trend and
residuals.](rare-events_files/figure-html/trendBJsales-1.png)

Figure 4: BJsales trend and residuals.

If you would like to remove trends in a different way (for example,
`diff(BJsales)`) or bypass the trend removal step, use the functions
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
and
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
directly (see [Supporting functions](#supporting-functions)).

### 2.3 Fisheries example: salmon productivity and sea surface temperature

The dataset `PSalmonAK` from the package `FSAdata` contains harvest,
escapement (spawners), and returns of pink salmon (*Oncorhynchus
gorbuscha*) in northern Southeast Alaska, along with the average
June–November sea surface temperature (SST) off Sitka, Alaska (Quinn and
Deriso 1999). Returns are already matched to the brood year (returns two
years later), and SST is matched to the year the juveniles are at sea,
so all variables in a row refer to the same cohort. We compute the
productivity index \\\log(R/S)\\, the log of returns per spawner, which
is the response variable in the Ricker stock-recruitment model. (If
`FSAdata` is not installed, the code in this section is not run.)

``` r

data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement))
range(salmon$year)
#> [1] 1960 1989
nrow(salmon)
#> [1] 30
```

Detect rare years in productivity and in SST. With only 30 years of
data, we increase the number of trees for more stable isolation forest
scores.

``` r

set.seed(2024)
rare_rs <- rare_residuals(data.frame(time = salmon$year, value = salmon$logRS),
                          iforest_args = list(ntrees = 500))
rare_sst <- rare_residuals(data.frame(time = salmon$year, value = salmon$SST),
                           iforest_args = list(ntrees = 500))
```

Figure [5](#fig:raresalmon) shows the two series with the years flagged
by the isolation forest.

``` r

plot_rare <- function(res, ylab) {
    ggplot(res$data, aes(x = time, y = value)) +
        geom_line(color = "gray50") +
        geom_point(data = subset(res$data, is_anomaly_iforest),
                   color = "red", size = 2) +
        labs(x = "Brood year", y = ylab)
}
plot_rare(rare_rs, "log(R/S)") +
    plot_rare(rare_sst, "SST (°C)") +
    plot_layout(ncol = 1, axes = "collect")
```

![Pink salmon productivity (log returns per spawner) and sea surface
temperature off Sitka, Alaska, by brood year. Points mark rare years
identified with isolation
forest.](rare-events_files/figure-html/raresalmon-1.png)

Figure 5: Pink salmon productivity (log returns per spawner) and sea
surface temperature off Sitka, Alaska, by brood year. Points mark rare
years identified with isolation forest.

The flagged years and the direction of each anomaly:

``` r

rare_years <- data.frame(
    year = salmon$year,
    logRS_rare = rare_rs$data$is_anomaly_iforest,
    logRS_sign = sign(rare_rs$data$residual),
    SST_rare = rare_sst$data$is_anomaly_iforest,
    SST_sign = sign(rare_sst$data$residual)
)
rare_years |>
    filter(logRS_rare | SST_rare)
#>   year logRS_rare logRS_sign SST_rare SST_sign
#> 1 1962      FALSE          1     TRUE        1
#> 2 1974      FALSE         -1     TRUE       -1
#> 3 1980       TRUE          1     TRUE        1
#> 4 1983       TRUE          1    FALSE        1
#> 5 1984       TRUE         -1     TRUE       -1
```

Do rare productivity years coincide with rare SST years? The MCC
summarizes the agreement between the two binary series; with
`ts = TRUE`, the p-value is based on a block bootstrap that preserves
short-term autocorrelation.

``` r

mcc_salmon <- mcc(rare_rs$data$is_anomaly_iforest,
                  rare_sst$data$is_anomaly_iforest,
                  positive_class = "TRUE",
                  ts = TRUE, l = 3)
#> Warning in chisq.test(conf_matrix, correct = TRUE): Chi-squared approximation may be incorrect
mcc_salmon$confusion_matrix
#>                                rare_sst$data$is_anomaly_iforest
#> rare_rs$data$is_anomaly_iforest TRUE FALSE
#>                           TRUE     2     1
#>                           FALSE    2    25
mcc_salmon$mcc
#> [1] 0.5229764
mcc_salmon$mcc_bootstrap_pv
#> [1] 0.1911912
```

In this run, two of the three rare productivity years (1980 and 1984)
were also rare SST years, with matching signs: a warm year with
unusually high productivity and a cool year with unusually low
productivity. However, with 30 years and only a handful of rare years in
each series, the confusion matrix has very small cell counts and the
test has little power; a single matching year changes the MCC
substantially, and the bootstrap p-value does not provide strong
evidence of association. (For the same reason,
[`chisq.test()`](https://rdrr.io/r/stats/chisq.test.html) warns that its
approximation may be incorrect, which is why the bootstrap p-value is
preferred.) Such results are best treated as exploratory and checked
against longer records or other stocks. The relationship between SST and
productivity across the whole distribution, not only in rare years, is
examined with quantile regression in
[`vignette("qr-interpretation", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/qr-interpretation.md).

## 3 Anomaly detection in seasonal time series

For seasonal time series, we use the built-in `Annapolis` dataset, which
contains daily maximum air temperature (`tmax`) and precipitation
(`pcp`) from Daymet for Annapolis, Maryland, from 1980 to 2024. Daymet
uses 365-day years (31 December is dropped in leap years), which makes a
daily `ts` object with `frequency = 365` exact. Air temperature is a
common proxy for shallow-water temperature in Chesapeake Bay, where
temperature extremes affect fish habitat and survival.

``` r

data(Annapolis)
head(Annapolis)
#> # A tibble: 6 × 3
#>   date         pcp  tmax
#>   <date>     <dbl> <dbl>
#> 1 1980-01-01  0     8.2 
#> 2 1980-01-02  0     5.2 
#> 3 1980-01-03  0     6.7 
#> 4 1980-01-04  3.34  3.35
#> 5 1980-01-05 10     0.75
#> 6 1980-01-06  1.85  2.25
summary(Annapolis)
#>       date                 pcp               tmax       
#>  Min.   :1980-01-01   Min.   :  0.000   Min.   :-12.29  
#>  1st Qu.:1991-04-02   1st Qu.:  0.000   1st Qu.: 11.45  
#>  Median :2002-07-02   Median :  0.000   Median : 20.21  
#>  Mean   :2002-07-01   Mean   :  3.209   Mean   : 19.39  
#>  3rd Qu.:2013-10-01   3rd Qu.:  2.200   3rd Qu.: 28.01  
#>  Max.   :2024-12-30   Max.   :156.660   Max.   : 39.22
```

Visualize the temperature time series (Figure [6](#fig:annapolistmax)).

``` r

ggplot(Annapolis, aes(x = date, y = tmax)) +
    geom_line(color = "gray50", linewidth = 0.3) +
    labs(x = "Date", y = "Maximum temperature (°C)")
```

![Daily maximum temperature in Annapolis, Maryland
(1980-2024).](rare-events_files/figure-html/annapolistmax-1.png)

Figure 6: Daily maximum temperature in Annapolis, Maryland (1980-2024).

### 3.1 Residual-based anomalies

We detect anomalies in seasonal time series by first removing the trend
and seasonal components. The function
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
supports seasonal decomposition via STL (seasonal-trend decomposition
using LOESS), then applies the isolation forest and/or DBSCAN to the
residuals.

``` r

# Convert to a ts object (frequency = 365 for daily Daymet data)
tmax_ts <- ts(Annapolis$tmax, start = c(1980, 1), frequency = 365)

set.seed(456)
res_tmax <- rare_residuals(tmax_ts,
                           seasonal = TRUE,
                           period = frequency(tmax_ts),
                           stl_args = list(l.window = 365 * 2 + 1),
                           method = "iforest",
                           iforest_args = list(ntrees = 100, threshold = 0.6))
```

Visualize the detected anomalies for the last 10 years (Figure
[7](#fig:raretmax)). Positive anomalies are not necessarily the highest
temperatures but rather days unusually warm for their time of year
(often in winter and spring), while many negative anomalies correspond
to the coldest days.

``` r

tmax_anom <- res_tmax$data |>
    mutate(date = Annapolis$date,
           type = ifelse(residual > 0, "positive", "negative"))

tmax_anom |>
    filter(date >= as.Date("2015-01-01")) |>
    ggplot(aes(x = date, y = value)) +
    geom_line(color = "gray50", linewidth = 0.3) +
    geom_point(data = \(d) filter(d, is_anomaly_iforest),
               aes(color = type), size = 1.5) +
    labs(x = "Date", y = "Temperature (°C)", color = "Anomaly type") +
    scale_color_manual(values = c("positive" = "tomato", "negative" = "cornflowerblue"))
```

![Anomalies detected in daily maximum temperature using isolation forest
(2015-2024).](rare-events_files/figure-html/raretmax-1.png)

Figure 7: Anomalies detected in daily maximum temperature using
isolation forest (2015-2024).

Export the anomalous days for further examination:

``` r

anomalous_tmax <- tmax_anom |>
    filter(is_anomaly_iforest) |>
    select(date, value, residual, type)

head(anomalous_tmax, 10)
#>          date  value  residual     type
#> 1  1980-03-01  -4.56 -15.91487 negative
#> 2  1980-03-02  -4.56 -14.58875 negative
#> 3  1981-01-12  -6.16 -14.34311 negative
#> 4  1981-02-18  21.39  13.97880 positive
#> 5  1983-03-04  25.10  16.39087 positive
#> 6  1983-12-25 -10.86 -18.17414 negative
#> 7  1984-12-29  24.50  16.12661 positive
#> 8  1985-01-21  -9.46 -14.00358 negative
#> 9  1985-02-24  26.03  15.83745 positive
#> 10 1987-11-11   3.03 -12.76997 negative
table(anomalous_tmax$type)
#> 
#> negative positive 
#>       27       41
```

Visualize the trend-seasonal component and the residuals (Figure
[8](#fig:stltmax)). The residuals should be centered around zero and
show as little pattern as possible, indicating that the STL
decomposition has removed the trend and seasonal patterns.

``` r

p1 <- ggplot(res_tmax$data, aes(x = time, y = value - residual)) +
    geom_line(linewidth = 0.3) +
    labs(title = "Trend + seasonal components", x = "Year", y = "Temperature (°C)")

p2 <- ggplot(res_tmax$data, aes(x = time, y = residual)) +
    geom_line(linewidth = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    labs(title = "Residuals after STL", x = "Year", y = "Residual (°C)")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")
```

![STL decomposition components for daily maximum
temperature.](rare-events_files/figure-html/stltmax-1.png)

Figure 8: STL decomposition components for daily maximum temperature.

### 3.2 Seasonality shifts

Beyond isolated anomalies, we can look for shifts relative to a fixed
baseline climatology. STL adapts its trend and seasonal components over
time, so its residuals describe short-term departures. In contrast, when
[`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
receives a `Date` time index and `seasonal = TRUE`, it also fits a fixed
Fourier seasonal cycle within a reference `climatology_period` and
returns the deviations from it as `residual_fourier`. Here we use the
1981–2010 period as the baseline.

``` r

tmax_df <- data.frame(time = Annapolis$date, value = Annapolis$tmax)
set.seed(456)
res_clim <- rare_residuals(tmax_df,
                           seasonal = TRUE,
                           period = 365,
                           climatology_period = c("1981-01-01", "2010-12-31"),
                           method = "iforest",
                           iforest_args = list(ntrees = 100, threshold = 0.6))
res_clim$params$climatology_period
#> [1] "1981-01-01" "2010-12-31"
```

Averaging `residual_fourier` by year and season shows how temperatures
in each season depart from the 1981–2010 baseline (Figure
[9](#fig:seasonalshift)).

``` r

seasonal_anom <- res_clim$data |>
    mutate(month = as.integer(format(time, "%m")),
           year = as.integer(format(time, "%Y")),
           # Assign December to the following year's winter
           year = ifelse(month == 12, year + 1, year),
           season = case_when(
               month %in% c(12, 1, 2) ~ "Winter",
               month %in% c(3, 4, 5) ~ "Spring",
               month %in% c(6, 7, 8) ~ "Summer",
               month %in% c(9, 10, 11) ~ "Fall"
           ),
           season = factor(season, levels = c("Winter", "Spring", "Summer", "Fall"))) |>
    filter(year >= 1981, year <= 2024) |>
    group_by(year, season) |>
    summarize(mean_anomaly = mean(residual_fourier, na.rm = TRUE),
              .groups = "drop")

ggplot(seasonal_anom, aes(x = year, y = mean_anomaly)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line() +
    geom_point(size = 1) +
    facet_wrap(~season, ncol = 2) +
    labs(x = "Year", y = "Deviation from 1981-2010 climatology (°C)")
```

![Seasonal mean deviations of daily maximum temperature from the
1981-2010 Fourier climatology in Annapolis,
MD.](rare-events_files/figure-html/seasonalshift-1.png)

Figure 9: Seasonal mean deviations of daily maximum temperature from the
1981-2010 Fourier climatology in Annapolis, MD.

Winter deviations are the most variable (up to about 3 °C in either
direction), and in none of the seasons does the departure from the
baseline in recent years stand out from the year-to-year variability.
The same seasonal summaries can be used as annual binary indicators (for
example, years with an unusually warm spring) and compared with rare
biological events using
[`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md), as in
the salmon example above.

### 3.3 Heatwaves and cold spells

The
[`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md)
function provides a wrapper around the package `heatwaveR` to detect
discrete, prolonged high- or low-temperature events following Hobday et
al. (2016). Although the definition was developed for marine heatwaves,
the same approach applies to detecting prolonged negative temperature
events (cold spells) and can be applied to entirely different daily
temperature series (e.g., detect droughts or wet seasons based on time
series of precipitation).

Detect heatwaves in the Annapolis temperature data, using the 1991–2020
climatology, a 90th percentile threshold, and a minimum duration of 5
days:

``` r

hw <- rare_heatwaves(Annapolis,
                     date_col = "date",
                     value_col = "tmax",
                     climatology_period = c("1991-01-01", "2020-12-30"),
                     pctile = 90,
                     min_duration = 5)
nrow(hw$events)
#> [1] 51
```

Examine the detected heatwaves:

``` r

hw$events |>
    select(event_no, date_start, date_end, duration,
           intensity_max, intensity_cumulative) |>
    tail(10)
#>    event_no date_start   date_end duration intensity_max intensity_cumulative
#> 42       42 2012-07-04 2012-07-08        5        8.1367              27.5677
#> 43       43 2015-12-11 2015-12-15        5       11.2797              47.9099
#> 44       44 2015-12-22 2015-12-27        6       13.0888              64.5280
#> 45       45 2016-08-11 2016-08-16        6        6.0706              29.5466
#> 46       46 2016-10-17 2016-10-21        5        9.7372              37.9332
#> 47       47 2018-10-07 2018-10-11        5        7.7403              34.2690
#> 48       48 2023-01-01 2023-01-05        5       11.2111              49.1300
#> 49       49 2023-09-03 2023-09-08        6        7.2714              38.8625
#> 50       50 2023-10-26 2023-10-30        5       10.7328              41.2166
#> 51       51 2024-07-05 2024-07-09        5        4.8952              22.0650
```

Visualize the temperature time series with the 90th percentile threshold
and detected heatwaves (Figure [10](#fig:heatwaves)).

``` r

hw$data |>
    filter(date >= as.Date("2022-01-01")) |>
    ggplot(aes(x = date, y = tmax)) +
    heatwaveR::geom_flame(aes(y2 = thresh), n = 5, fill = "salmon") +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    labs(x = "Date", y = "Temperature (°C)")
```

![Detected heatwaves in Annapolis, MD (last 3 years shown). Black line:
daily tmax; blue line: climatology; green dashed line: 90th percentile
threshold; red filled areas: heatwaves. Note the heatwaveR syntax for
filled polygons.](rare-events_files/figure-html/heatwaves-1.png)

Figure 10: Detected heatwaves in Annapolis, MD (last 3 years shown).
Black line: daily tmax; blue line: climatology; green dashed line: 90th
percentile threshold; red filled areas: heatwaves. Note the heatwaveR
syntax for filled polygons.

Detect cold spells by setting `cold_spells = TRUE`:

``` r

cs <- rare_heatwaves(Annapolis,
                     date_col = "date",
                     value_col = "tmax",
                     climatology_period = c("1991-01-01", "2020-12-30"),
                     pctile = 10,
                     min_duration = 5,
                     cold_spells = TRUE)
nrow(cs$events)
#> [1] 31

cs$events |>
    select(event_no, date_start, date_end, duration,
           intensity_max, intensity_cumulative) |>
    tail(10)
#>    event_no date_start   date_end duration intensity_max intensity_cumulative
#> 22       22 2007-04-15 2007-04-19        5      -11.0504             -41.2772
#> 23       23 2007-08-19 2007-08-23        5       -8.6455             -32.2440
#> 24       24 2009-10-14 2009-10-18        5      -12.6454             -52.0104
#> 25       25 2010-12-05 2010-12-10        6       -8.2675             -45.7631
#> 26       26 2013-08-14 2013-08-19        6       -6.6372             -31.3669
#> 27       27 2014-02-08 2014-02-12        5       -9.0403             -40.4431
#> 28       28 2015-02-15 2015-02-21        7      -16.0141             -89.4763
#> 29       29 2017-12-27 2018-01-07       12      -14.4751            -132.6258
#> 30       30 2021-07-31 2021-08-04        5       -6.5075             -23.7290
#> 31       31 2022-09-30 2022-10-05        6      -10.5743             -44.9782
```

``` r

cs_recent <- cs$data |>
    filter(date >= as.Date("2022-01-01"))

ggplot(cs_recent, aes(x = date, y = tmax)) +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    geom_ribbon(data = filter(cs_recent, event),
                aes(x = date, ymin = tmax, ymax = thresh),
                fill = "cornflowerblue", color = NA) +
    labs(x = "Date", y = "Temperature (°C)")
```

![Detected cold spells in Annapolis, MD (last 3 years shown). Black
line: daily tmax; blue line: climatology; green dashed line: 10th
percentile threshold; blue filled areas: cold spells. Note the default
ggplot2 syntax for filled
polygons.](rare-events_files/figure-html/coldspells-1.png)

Figure 11: Detected cold spells in Annapolis, MD (last 3 years shown).
Black line: daily tmax; blue line: climatology; green dashed line: 10th
percentile threshold; blue filled areas: cold spells. Note the default
ggplot2 syntax for filled polygons.

Annual counts of heatwave days can be compared with annual biological
indices, and years with heatwaves can be treated as rare-event
indicators in
[`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md). Figure
[12](#fig:annualhw) shows the number of heatwave days in each year,
where years with no heatwave days have a count of zero.

``` r

annual_hw <- hw$data |>
    mutate(year = as.integer(format(date, "%Y"))) |>
    group_by(year) |>
    summarize(heatwave_days = sum(event, na.rm = TRUE), .groups = "drop")
tail(annual_hw, 10)
#> # A tibble: 10 × 2
#>     year heatwave_days
#>    <int>         <int>
#>  1  2015            11
#>  2  2016            11
#>  3  2017             0
#>  4  2018             5
#>  5  2019             0
#>  6  2020             0
#>  7  2021             0
#>  8  2022             0
#>  9  2023            16
#> 10  2024             5
```

``` r

ggplot(annual_hw, aes(x = year, y = heatwave_days)) +
    geom_col(fill = "salmon") +
    labs(x = "Year", y = "Heatwave days")
```

![Number of heatwave days per year in Annapolis, MD
(1980-2024).](rare-events_files/figure-html/annualhw-1.png)

Figure 12: Number of heatwave days per year in Annapolis, MD
(1980-2024).

## 4 Supporting functions

### 4.1 Isolation forest

The isolation forest algorithm can be applied separately using the
[`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
function. For example, apply it to the `BJsales` time series detrended
by taking consecutive differences:

``` r

x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_iforest(x, ntrees = 100)
```

Count the detected anomalies (`TRUE`) at the default threshold of 0.5
and report their times:

``` r

table(res_diffsales$is_anomaly)
#> 
#> FALSE  TRUE 
#>   133    16
time(diff(BJsales))[res_diffsales$is_anomaly]
#>  [1]  17  22  25  28  31  40  47  49  69  88  90  91  93  94 106 117
```

The algorithm also works with **multivariate data.** For example, apply
it to the differenced `BJsales` and `BJsales.lead` time series:

``` r

x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_iforest(x, ntrees = 100)
table(res_diffsales2$is_anomaly)
#> 
#> FALSE  TRUE 
#>   134    15
```

See the help page
[`?rare_iforest`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
for other examples.

### 4.2 DBSCAN clustering

The DBSCAN clustering algorithm is adapted to label the noise cluster
(observations not belonging to any cluster) as anomalies. It can be
applied separately using the function
[`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md),
similarly to the isolation forest example above:

``` r

x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_dbscan(x)
table(res_diffsales$is_anomaly)
#> 
#> FALSE  TRUE 
#>   103    46
time(diff(BJsales))[res_diffsales$is_anomaly]
#>  [1]   2   5   7  14  16  17  22  25  26  28  31  40  43  47  48  49  52  57  63  64  66  67  69  71
#> [25]  75  78  82  84  86  88  89  90  91  93  94 102 106 111 115 117 118 120 122 124 143 145
```

For **multivariate data**, each variable is re-scaled automatically with
the default setting `scale = TRUE`:

``` r

x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_dbscan(x)
table(res_diffsales2$is_anomaly)
#> 
#> FALSE  TRUE 
#>    12   137
```

Here, the automatically selected neighborhood radius `eps` is too small
for the bivariate data, so most points are labeled as noise (anomalies).
In such cases, set `eps` and `minPts` manually (see
[`?rare_dbscan`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md))
and inspect the clusters. The DBSCAN output includes the assigned
clusters (Figure [13](#fig:dbscan)).

``` r

x |>
    as.data.frame() |>
    mutate(cluster = as.factor(res_diffsales2$cluster)) |>
    ggplot(aes(x = `diff(BJsales)`, y = `diff(BJsales.lead)`, color = cluster)) +
    geom_point(size = 2) +
    labs(color = "Cluster")
```

![DBSCAN clustering results for differenced BJsales and
BJsales.lead.](rare-events_files/figure-html/dbscan-1.png)

Figure 13: DBSCAN clustering results for differenced BJsales and
BJsales.lead.

The `eps` parameter of DBSCAN is selected with the Kneedle algorithm
(Satopaa et al. 2011), implemented in
[`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md);
see
[`vignette("getting-started", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/getting-started.md)
and
[`?rare_dbscan`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
for details.

## 5 Best practices

1.  **Data processing**: check for missing values and consider
    transformations (for example, log of abundance) before applying
    anomaly detection.
2.  **Parameter tuning**: results depend on the smoothing span,
    `threshold`, `minPts`, and `ntrees`. Use sensitivity analyses and
    domain knowledge to choose them.
3.  **Validation**: validate detected anomalies with domain expertise or
    additional data.
4.  **Multiple methods**: compare the isolation forest and DBSCAN
    results; events flagged by both are more robust.
5.  **Short series**: with few rare events, MCC estimates and their
    p-values are unstable; report the confusion matrix along with the
    MCC.

## References

Ester, M., H.-P. Kriegel, J. Sander, and X. Xu. 1996. “A Density-Based
Algorithm for Discovering Clusters in Large Spatial Databases with
Noise.” *Proceedings of the Second International Conference on Knowledge
Discovery and Data Mining*, 226–31.

Hobday, A. J., L. V. Alexander, S. E. Perkins, et al. 2016. “A
Hierarchical Approach to Defining Marine Heatwaves.” *Progress in
Oceanography* 141: 227–38.
<https://doi.org/10.1016/j.pocean.2015.12.014>.

Liu, F. T., K. M. Ting, and Z.-H. Zhou. 2008. “Isolation Forest.” *2008
Eighth IEEE International Conference on Data Mining*, 413–22.
<https://doi.org/10.1109/ICDM.2008.17>.

Quinn, T. J., and R. B. Deriso. 1999. *Quantitative Fish Dynamics*.
Oxford University Press.

Satopaa, V., J. Albrecht, D. Irwin, and B. Raghavan. 2011. “Finding a
"Kneedle" in a Haystack: Detecting Knee Points in System Behavior.”
*Proceedings of the 2011 31st International Conference on Distributed
Computing Systems Workshops*, 166–71.
<https://doi.org/10.1109/ICDCSW.2011.20>.
