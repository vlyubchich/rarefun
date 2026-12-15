# Calculate and Test the Matthews Correlation Coefficient (MCC)

Based on two vectors of binary values, compute the confusion matrix and
the MCC (mean square contingency coefficient). The function implements
two methods for testing significance: 1. A parametric chi-square test.
2. A non-parametric bootstrap test for a more robust p-value.

## Usage

``` r
mcc(
  x,
  y,
  positive_class = NULL,
  bootstrap_reps = 999,
  confidence = 0.95,
  ts = FALSE,
  l = 5,
  sim = "fixed",
  ...
)
```

## Arguments

- x:

  A vector of binary labels. Can be numeric (0/1), logical (TRUE/FALSE),
  character, or factor.

- y:

  A vector of binary labels, of the same type and length as `x`.

- positive_class:

  An optional value explicitly specifying the "positive" class label. If
  `NULL`, the function will infer it.

- bootstrap_reps:

  The number of bootstrap replicates for p-value calculation. Default
  is 999. Set to 0 to disable bootstrapping.

- confidence:

  The confidence level for the bootstrap confidence interval (default:
  0.95). Must be between 0 and 1 (exclusive).

- ts:

  A logical flag indicating if the data are time series. Default is
  FALSE. If TRUE, a version of bootstrap for time series is applied to
  account for potential autocorrelation; the data are then assumed to be
  ordered in time.

- l:

  The block length for the time series bootstrap (default: 5). Only used
  if `ts` is TRUE, see
  [`?boot::tsboot`](https://rdrr.io/pkg/boot/man/tsboot.html).

- sim:

  The type of simulation for the time series bootstrap (default:
  "fixed"). Options are "fixed" (moving block bootstrap) or "geom"
  (stationary bootstrap), see
  [`?boot::tsboot`](https://rdrr.io/pkg/boot/man/tsboot.html).

- ...:

  Additional arguments passed to
  [`boot::tsboot`](https://rdrr.io/pkg/boot/man/tsboot.html) when `ts`
  is TRUE.

## Value

An object of class `"rarefun_mcc"`: a list containing

- `confusion_matrix`: The 2x2 confusion matrix.

- `mcc`: The Matthews Correlation Coefficient (-1 to +1).

- `chi_square_test`: The output of
  [`chisq.test()`](https://rdrr.io/r/stats/chisq.test.html). `$p.value`
  is the parametric p-value.

- `mcc_bootstrap_pv`: The two-sided bootstrap p-value for the null
  hypothesis MCC = 0 (see Details).

- `mcc_bootstrap_ci`: The bootstrap confidence interval for the MCC.

- `mcc_bootstrap_reps`: The number of bootstrap replicates used.

- `positive_class`: The positive class label used.

- `confidence`: The confidence level for the bootstrap confidence
  interval.

- `ts`: Whether the data were treated as time series.

## Details

The MCC is a robust metric for binary classification, especially on
imbalanced data. It ranges from -1 (perfect negative correlation) to +1
(perfect positive correlation). For 2x2 confusion matrices: \$\$MCC =
\frac{TP\\TN - FP\\FN}{\sqrt{(TP + FP)(TP + FN)(TN + FP)(TN + FN)}}\$\$
where: - TP: True Positives - TN: True Negatives - FP: False Positives -
FN: False Negatives

and \$\$\|MCC\| = \sqrt{\frac{\chi^2}{n}}\$\$

The \*\*chi-square test\*\* is fast but assumes that each observation is
independent, which is often not true for time series data.

\*\*For Time Series:\*\* Both standard chi-square and standard
bootstrapping assume data independence. If the `ts` parameter is set to
TRUE, the function applies a version of bootstrapping suitable for time
series data to account for potential autocorrelation. The data are
assumed to be ordered in time. The block length `l` can be adjusted
based on the expected autocorrelation structure. The chi-square test is
still provided for reference but should be interpreted with caution. The
bootstrap p-value is more reliable for time series data.

The \*\*bootstrap test\*\* is more computationally intensive but does
not assume independence and is more robust, especially for small sample
sizes or when the data may be autocorrelated. The bootstrap resamples
the observed pairs \\(x_i, y_i)\\ (in blocks if `ts = TRUE`), so the
bootstrap distribution approximates the sampling distribution of the
MCC. Percentile confidence intervals are taken from this distribution,
and the two-sided p-value for the null hypothesis MCC = 0 is obtained by
inverting the percentile intervals: it is the smallest \\\alpha\\ (on a
grid with step `1 / bootstrap_reps`) for which the \\1 - \alpha\\
interval excludes zero, following the approach of the `boot.pval`
package (Thulin). The smallest attainable p-value is therefore
`1 / bootstrap_reps`. The function uses the `boot` package for the time
series bootstrap.

Printing the result shows a compact summary; the list elements can be
accessed as usual (e.g., `res$mcc`).

## See also

[`chisq.test`](https://rdrr.io/r/stats/chisq.test.html),
[`tsboot`](https://rdrr.io/pkg/boot/man/tsboot.html)

Other rare event association:
[`print.rarefun_mcc()`](https://vlyubchich.github.io/rarefun/reference/print.rarefun_mcc.md)

## Examples

``` r
# Example 1: A clear, significant correlation
x_vals <- rep(c(1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1), 3)
y_vals <- rep(c(1, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0), 3)
mcc_results <- mcc(x_vals, y_vals, positive_class = 1)
mcc_results
#> 
#> Matthews correlation coefficient
#> 
#> Confusion matrix (positive class: 1):
#>       y_vals
#> x_vals  1  0
#>      1 18  3
#>      0  6 15
#> 
#> MCC: 0.5774
#> Chi-squared test p-value: 0.0006039
#> Bootstrap p-value (bootstrap, 999 replicates): 0.001001
#> 95% bootstrap CI: [0.3314, 0.8132]
mcc_results$mcc
#> [1] 0.5773503

# Example 2: No significant correlation
x_rand <- rep(c(1, 0, 1, 0, 1, 0, 1, 0, 1, 0), 3)
y_rand <- rep(c(1, 1, 0, 0, 1, 1, 0, 0, 1, 0), 3)
mcc_rand <- mcc(x_rand, y_rand, bootstrap_reps = 999)
#> Warning: No positive_class specified. Inferred positive class: 1
print(paste("MCC:", round(mcc_rand$mcc, 3)))
#> [1] "MCC: 0.2"
print(paste("Bootstrap p-value:", round(mcc_rand$mcc_bootstrap_pv, 4)))
#> [1] "Bootstrap p-value: 0.3033"

# Example 3: Time series data with autocorrelation in both series
n <- 100
set.seed(12345)
ts_x <- rbinom(n, 1, 0.3)
ts_y <- ifelse(runif(n) < 0.3,
               ts_x,
               1 - ts_x)
# Introduce autocorrelation
for (i in 2:n) {
   if (runif(1) < 0.7) {
       ts_x[i] <- ts_x[i - 1]
       ts_y[i] <- ts_y[i - 1]
   }
}

# Check autocorrelation at lag 1
lag1 <- function(v) c(NA, v[-length(v)])
mcc(ts_x[-1], lag1(ts_x)[-1], positive_class = 1, ts = TRUE, l = 7)$mcc
#> [1] 0.5844216
acf(ts_x, main = "ACF of X Time Series, treated as numeric")

mcc(ts_y[-1], lag1(ts_y)[-1], positive_class = 1, ts = TRUE, l = 7)$mcc
#> [1] 0.5731314
acf(ts_y, main = "ACF of Y Time Series")


# Visualize the time series
plot.ts(cbind(ts_x, ts_y),
       main = "Time Series of X and Y", xlab = "Time")


# Calculate MCC treating data as time series
mcc(ts_x,
    ts_y,
    positive_class = 1,
    ts = TRUE, l = 7, bootstrap_reps = 999)
#> 
#> Matthews correlation coefficient
#> 
#> Confusion matrix (positive class: 1):
#>     ts_y
#> ts_x  1  0
#>    1  9 24
#>    0 45 22
#> 
#> MCC: -0.3764
#> Chi-squared test p-value: 0.0003849
#> Bootstrap p-value (block bootstrap, 999 replicates): 0.04304
#> 95% bootstrap CI: [-0.708460, -0.008811]
```
