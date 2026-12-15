# Pinball Loss for Quantile Predictions

Calculate the mean pinball (check) loss for predictions at a quantile
level. For residuals \\u = obs - pred\\, the loss is \\\tau u\\ when \\u
\geq 0\\ and \\(\tau - 1)u\\ otherwise. This is the average
\\\tau\\-weighted error (ATWE) of Eq. 11, calculated using the check
function defined in Eq. 2 of Haupt et al. (2011) .

## Usage

``` r
pinball_loss(obs, pred, tau, na.rm = FALSE)
```

## Arguments

- obs:

  Numeric vector of observed values.

- pred:

  Numeric scalar or vector of predictions. A scalar is recycled;
  otherwise it must have the same length as `obs`.

- tau:

  A single quantile probability between 0 and 1, inclusive.

- na.rm:

  Remove missing residuals before calculating the mean? Defaults to
  `FALSE`.

## Value

A numeric scalar containing the mean pinball loss.

## Details

The mean pinball loss is the ATWE row of
[`gof_qr`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md) and
the `pinball_loss` statistic of
[`permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md).
Unlike those functions, `pinball_loss` accepts `tau = 0` and `tau = 1`.

## References

Haupt H, Kagerer K, Schnurbus J (2011). “Cross-validating fit and
predictive accuracy of nonlinear quantile regressions.” *Journal of
Applied Statistics*, **38**(12), 2939–2954.
[doi:10.1080/02664763.2011.573542](https://doi.org/10.1080/02664763.2011.573542)
.

## See also

[`gof_qr`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md) for
quantile-regression goodness-of-fit measures, and
[`permutation_test_qr`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
for permutation tests of the goodness-of-fit measures in quantile
regression.

Other quantile regression:
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md),
[`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md),
[`permutation_test_qr-methods`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr-methods.md)

## Examples

``` r
pinball_loss(obs = c(1, 2, 3), pred = 2.2, tau = 0.5)
#> [1] 0.3666667
```
