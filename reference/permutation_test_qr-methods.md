# Methods for Permutation Tests of Quantile Regression

Print, summarize, and plot the results of
[`permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md).

## Usage

``` r
# S3 method for class 'permutation_test_qr'
summary(object, ...)

# S3 method for class 'permutation_test_qr'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'permutation_test_qr'
plot(x, which = c("R1", "pinball_loss"), breaks = 30, ...)
```

## Arguments

- ...:

  Further arguments passed to or from other methods. For
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed to
  [`hist`](https://rdrr.io/r/graphics/hist.html).

- x, object:

  An object of class `"permutation_test_qr"`.

- digits:

  Number of significant digits to print.

- which:

  Statistic to plot: `"R1"` (default) or `"pinball_loss"`.

- breaks:

  Passed to [`hist`](https://rdrr.io/r/graphics/hist.html).

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per quantile and columns `tau`, `observed_R1`,
`p_value_R1`, `observed_pinball_loss`, and `p_value_pinball_loss`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one
histogram of the permutation distribution per quantile, with a vertical
line at the observed statistic, and returns `x` invisibly.

## See also

Other quantile regression:
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md),
[`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md),
[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)

## Examples

``` r
toy_data <- data.frame(y = c(1, 2, 4, 5, 7, 8), x = 1:6)
toy_fit <- function(data) stats::lm(y ~ x, data = data)
toy_predict <- function(model, data, tau) {
  matrix(predict(model, newdata = data), nrow = nrow(data), ncol = length(tau))
}
res <- permutation_test_qr(toy_data, response_col = "y", tau = c(0.25, 0.75),
                           fit_fn = toy_fit, predict_fn = toy_predict,
                           MC = 99, seed = 1)
res
#> 
#> Permutation test for quantile regression goodness of fit
#> 
#> Permutations: 99 (global)
#> H1: R1 greater / pinball loss smaller than under random permutation
#> 
#>   tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#>  0.25      0.8556       0.01                0.1143                 0.01
#>  0.75      0.8556       0.01                0.1143                 0.01
#> 
#> P-values are not adjusted for multiple quantiles.
summary(res)
#>    tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#> 1 0.25   0.8556391       0.01             0.1142857                 0.01
#> 2 0.75   0.8556391       0.01             0.1142857                 0.01
plot(res)
```
