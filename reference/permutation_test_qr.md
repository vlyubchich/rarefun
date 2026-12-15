# Permutation Test for Quantile Regression Goodness of Fit

Test the quantile-regression goodness-of-fit statistics by permuting the
response, refitting the model, and evaluating each refit on the permuted
data. Responses are shuffled globally unless `group_col` is supplied, in
which case they are shuffled separately within each group. The test
returns an upper-tail p-value for `R1` and a lower-tail p-value for
pinball loss (ATWE).

## Usage

``` r
permutation_test_qr(
  data,
  model = NULL,
  response_col,
  tau,
  fit_fn,
  predict_fn,
  group_col = NULL,
  observed_predictions = NULL,
  MC = 999,
  seed = NULL,
  parallel = FALSE
)
```

## Arguments

- data:

  A non-empty data frame used for fitting and prediction.

- model:

  Fitted model used to obtain predictions for the observed data. If both
  `model` and `observed_predictions` are `NULL` (default), the model is
  fitted as `fit_fn(data)`.

- response_col:

  Name of the numeric response column in `data`.

- tau:

  Unique numeric quantile probabilities strictly between 0 and 1.

- fit_fn:

  Function that fits a model from a data frame; called as
  `fit_fn(permuted_data)` for each permutation.

- predict_fn:

  Function that returns predictions; called as
  `predict_fn(model, data, tau)`. It must return a numeric vector (for a
  single quantile) or a matrix with one row per row of `data` and one
  column per element of `tau`.

- group_col:

  Optional name of a grouping column. If `NULL`, responses are permuted
  globally.

- observed_predictions:

  Optional predictions for the observed data. If `NULL`, they are
  obtained using `predict_fn` and `model`. When supplied directly, they
  must be in-sample predictions on `data`, computed in the same manner
  as `predict_fn` evaluates each permuted fit. Supplying out-of-sample
  (e.g., cross-validated) predictions while the permuted fits are
  evaluated in sample would make the observed statistics look worse than
  the null distribution and invalidate the test.

- MC:

  Number of Monte Carlo permutations. Defaults to 999.

- seed:

  Optional random seed. When supplied, the result is reproducible and
  the caller's existing R random-number state is restored on exit.

- parallel:

  Logical. If `TRUE`, the permutations are evaluated with
  [`future_lapply`](https://future.apply.futureverse.org/reference/future_lapply.html)
  using the parallel backend set by the user with
  [`future::plan()`](https://future.futureverse.org/reference/plan.html)
  (e.g., `future::plan("multisession", workers = 4)`). Requires the
  package `future.apply`. Defaults to `FALSE`.

## Value

An object of class `"permutation_test_qr"`: a list containing observed
statistics, permutation distributions, and Monte Carlo p-values for `R1`
and pinball loss (`observed_R1`, `permutation_R1`, `p_value_R1`,
`observed_pinball_loss`, `permutation_pinball_loss`,
`p_value_pinball_loss`), and the settings `tau`, `MC`, and `group_col`.
Statistics and p-values are named by quantile; permutation distributions
have one row per replicate and one column per quantile. Use
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to inspect the
results (see
[`print.permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr-methods.md)).

## Details

Each permutation refits the model and scores it on the same permuted
rows, so the observed and permuted statistics include the same in-sample
optimism. Because permuting the response leaves its empirical quantiles
unchanged, the null-model baseline pinball loss used in `R1` is computed
once prior to the permutation loop. As a consequence, `R1` is a
decreasing function of the pinball loss across permutations, and the two
p-values coincide; both are reported because `R1` is unitless while the
pinball loss (ATWE, see
[`gof_qr`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)) is
in the units of the response.

The Monte Carlo p-values use the plus-one correction with a small
numerical tolerance for floating-point ties. Larger `R1` values are
considered more extreme; smaller pinball-loss values are considered more
extreme. A separate p-value is returned for each quantile; no adjustment
for multiple testing is applied.

**Reproducibility and parallel computing.** Each permutation uses its
own L'Ecuyer-CMRG random-number stream derived from `seed` (or from the
current random-number state if `seed = NULL`). Both the permutation and
any randomness inside `fit_fn` (e.g., in random forests) use that
stream, so results are identical for sequential and parallel evaluation
and for any number of workers. With `parallel = TRUE`, `fit_fn` and
`predict_fn` are evaluated on the workers; refer to functions from other
packages with `pkg::fun` so that the workers can find them. To avoid
oversubscribing cores, set multithreaded models (e.g., `ranger`) to use
one thread when running permutations in parallel.

## See also

[`gof_qr`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`pinball_loss`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)

Other quantile regression:
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md),
[`permutation_test_qr-methods`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr-methods.md),
[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)

## Examples

``` r
toy_data <- data.frame(y = c(1, 2, 4, 5, 7, 8))
toy_fit <- function(data) mean(data$y)
toy_predict <- function(model, data, tau) {
  matrix(model, nrow = nrow(data), ncol = length(tau))
}
permutation_test_qr(
  data = toy_data,
  response_col = "y",
  tau = 0.5,
  fit_fn = toy_fit,
  predict_fn = toy_predict,
  MC = 19,
  seed = 1
)
#> 
#> Permutation test for quantile regression goodness of fit
#> 
#> Permutations: 19 (global)
#> H1: R1 greater / pinball loss smaller than under random permutation
#> 
#>  tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#>  0.5           0          1                 1.083                    1
#> 
#> P-values are not adjusted for multiple quantiles.

# \donttest{
if (requireNamespace("quantreg", quietly = TRUE)) {
  fit_rq <- function(data) {
    quantreg::rq(Examination ~ Education, data = data, tau = c(0.25, 0.75))
  }
  predict_rq <- function(model, data, tau) predict(model, newdata = data)
  res <- permutation_test_qr(swiss, response_col = "Examination",
                             tau = c(0.25, 0.75), fit_fn = fit_rq,
                             predict_fn = predict_rq, MC = 199, seed = 1)
  res
  summary(res)
  plot(res)
}
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique
#> Warning: Solution may be nonunique

# }
```
