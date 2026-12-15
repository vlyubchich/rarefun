# Goodness-of-fit Measures for Quantile Regression

Calculate goodness-of-fit measures for quantile regression as given in
Haupt et al. (2011) . Specifically, for a given quantile \\v\\, let
\\p_v(u) = (v - I\_{u\<0})u\\, where \\I\\ is an indicator function with
outputs \\\\0,1\\\\; and let \\y_i\\ be the observed values,
\\\hat{y}\_i(v)\\ fitted values for the sample of size \\n\\ (\\i =
1,\dots,n\\), and \\y_v\\ be the observed \\v\\-quantile (the type 1
sample quantile, see
[`quantile`](https://rdrr.io/r/stats/quantile.html), which minimizes
\\\sum_i p_v(y_i - c)\\ over constants \\c\\). Then, \\R^1\\–an analogue
of \\R^2\\–is defined as \$\$R^1(v) = 1 - \frac{\sum\_{i=1}^n p_v(y_i -
\hat{y}\_i(v))}{\sum\_{i=1}^n p_v(y_i - y_v)},\$\$ and average
\\v\\-weighted absolute error (ATWE) is \$\$ATWE(v) =
n^{-1}\sum\_{i=1}^n p_v(y_i - \hat{y}\_i(v)).\$\$ Higher \\R^1\\ and
lower ATWE are preferred. ATWE is the mean pinball (check) loss, the
same quantity returned by
[`pinball_loss`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
and reported as `pinball_loss` by
[`permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md).

## Usage

``` r
gof_qr(obs, pred, tau = NULL)
```

## Arguments

- obs:

  A numeric vector or a column matrix of observed values.

- pred:

  A numeric vector or a matrix of predicted quantiles. Columns represent
  different quantiles.

- tau:

  Numeric vector of quantile probabilities strictly between 0 and 1 for
  which the predictions were made (default: NULL). If `pred` is a
  vector, `length(tau)` must be 1; if `pred` is a matrix, `length(tau)`
  must be `ncol(pred)`. If NULL, the probabilities are guessed from
  `colnames(pred)` assuming `pred` are predictions from
  [`ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md) or
  [`rq`](https://rdrr.io/pkg/quantreg/man/rq.html).

## Value

A matrix with rows for `R1` and `ATWE`, with one column per quantile
(matching the number of columns in `pred`).

## Details

This function computes two goodness-of-fit measures for quantile
regression models. `R1` is analogous to the coefficient of determination
(\\R^2\\) used in ordinary least squares regression, while `ATWE`
measures the average prediction error weighted by the quantile. Both
measures are computed using the check function \\p_v(u)\\ which
asymmetrically penalizes over- and under-prediction based on the target
quantile \\v\\.

Because the baseline is the best constant prediction for the evaluated
data, in-sample \\R^1\\ is non-negative for models fitted by minimizing
the check loss with an intercept (such as
[`rq`](https://rdrr.io/pkg/quantreg/man/rq.html)); out of sample (e.g.,
on a test set), \\R^1\\ can be negative when the model predicts worse
than the test-set quantile.

## References

Haupt H, Kagerer K, Schnurbus J (2011). “Cross-validating fit and
predictive accuracy of nonlinear quantile regressions.” *Journal of
Applied Statistics*, **38**(12), 2939–2954.
[doi:10.1080/02664763.2011.573542](https://doi.org/10.1080/02664763.2011.573542)
.

## See also

[`partial_qrf`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
for partial dependence with quantile random forests,
[`pinball_loss`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
for the loss function used by `ATWE`, and
[`permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
for permutation tests of the goodness-of-fit measures in quantile
regression.

Other quantile regression:
[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md),
[`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md),
[`permutation_test_qr-methods`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr-methods.md),
[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)

## Examples

``` r
# \donttest{
if (requireNamespace("ranger", quietly = TRUE) &&
    requireNamespace("quantreg", quietly = TRUE)) {
# Example: Quantile regression goodness-of-fit on swiss data
# Select 30% of data for testing
n <- nrow(swiss)
testindex <- sample(1:n, 0.3 * n, replace = FALSE)
# Desired quantile probabilities
qs <- c(0.025, 0.5, 0.975)

# Example 1: Quantile random forest
# Fit a model on the training set
qrf <- ranger::ranger(Examination ~ ., data = swiss[-testindex, ], quantreg = TRUE)
# Predict on the testing set
pred_qrf <- predict(qrf, swiss[testindex, ], type = "quantiles", quantiles = qs)$predictions
# Get goodness-of-fit summary on the testing set
gof_qr(swiss[testindex, "Examination"], pred_qrf)

# Example 2: Quantile regression
# Fit a model on the training set
qrm <- quantreg::rq(Examination ~ ., data = swiss[-testindex, ], tau = qs)
# Predict on the testing set
pred_qrm <- predict(qrm, newdata = swiss[testindex, ])
# Get goodness-of-fit summary on the testing set
gof_qr(swiss[testindex, "Examination"], pred_qrm)
}
#>      quantile= 0.025 quantile= 0.5 quantile= 0.975
#> R1         0.3382851     0.2385161       0.1549934
#> ATWE       0.2339635     2.6108018       0.4194854
# }
```
