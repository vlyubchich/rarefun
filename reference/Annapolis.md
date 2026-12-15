# Annapolis Daily Daymet Time Series (1980-2024)

Daily maximum temperature and precipitation for a single Daymet pixel
near Annapolis, Maryland (USA). These data were retrieved via the
package `daymetr` version 1.7.1 and pared down for compact examples in
this package.

- Source: Daymet (ORNL DAAC / NASA ESDIS) via the package `daymetr`.

- Units: `tmax` in degrees Celsius; `pcp` in millimeters per day.

- Coverage: `1980-01-01` through `2024-12-31` (inclusive; 365-day years
  excluding 31 December from leap years), one location (Annapolis, MD;
  approx. 38.9784° N, 76.4922° W).

## Usage

``` r
Annapolis
```

## Format

A tibble (data frame) with the following columns:

- `date` Date. Calendar date.

- `tmax` numeric. Daily maximum 2 m air temperature (°C).

- `pcp` numeric. Daily total precipitation (mm/day).

## Source

Thornton, M. M., Shrestha, R., Wei, Y., Thornton, P. E., & Kao, S.-C.
(2022). Daymet: Daily Surface Weather Data on a 1-km Grid for North
America, Version 4 R1 (Version 4.1). ORNL Distributed Active Archive
Center.
[doi:10.3334/ORNLDAAC/2129](https://doi.org/10.3334/ORNLDAAC/2129) Date
Accessed: 2025-11-18.

## Examples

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

# Quick check of data
summary(Annapolis)
#>       date                 pcp               tmax       
#>  Min.   :1980-01-01   Min.   :  0.000   Min.   :-12.29  
#>  1st Qu.:1991-04-02   1st Qu.:  0.000   1st Qu.: 11.45  
#>  Median :2002-07-02   Median :  0.000   Median : 20.21  
#>  Mean   :2002-07-01   Mean   :  3.209   Mean   : 19.39  
#>  3rd Qu.:2013-10-01   3rd Qu.:  2.200   3rd Qu.: 28.01  
#>  Max.   :2024-12-30   Max.   :156.660   Max.   : 39.22  

# Minimal plot (if graphics device available)
plot(Annapolis$date, Annapolis$tmax, type = "l",
     xlab = "Date", ylab = "Tmax (°C)",
     las = 1)
```
