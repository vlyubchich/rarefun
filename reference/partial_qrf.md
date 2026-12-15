# Partial Dependence for Quantile Regression and Quantile Random Forests

Get a data frame for partial dependence plots from a quantile random
forest fitted with
[`ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md)
(`quantreg = TRUE`) or from a linear quantile regression fitted with
[`rq`](https://rdrr.io/pkg/quantreg/man/rq.html). The plots can be
obtained using plotting functions from other packages.

## Usage

``` r
partial_qrf(object, pred.var, Q = c(0.05, 0.5, 0.95), ...)
```

## Arguments

- object:

  a fitted model: either a
  [`ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  quantile random forest (class `"ranger"`, fitted with
  `quantreg = TRUE`) or a quantile regression from
  [`rq`](https://rdrr.io/pkg/quantreg/man/rq.html) (class `"rq"` for a
  single `tau` or `"rqs"` for several).

- pred.var:

  character string giving the names of the predictor variables of
  interest (see
  [`partial`](https://bgreenwell.github.io/pdp/reference/partial.html)).

- Q:

  a numeric vector of probabilities for which the partial dependence is
  desired (default: `c(0.05, 0.5, 0.95)`). Values should be between 0
  and 1. For `ranger` models, any probabilities can be requested. For
  `rq` models, the probabilities must be among those used to fit the
  model (`object$tau`); if `Q` is not specified, all fitted `tau` are
  used.

- ...:

  other arguments passed to
  [`partial`](https://bgreenwell.github.io/pdp/reference/partial.html),
  such as `train` (the training data, recommended when the data used for
  fitting are not available in the environment where the model was
  fitted) or `grid.resolution`.

## Value

A `data.frame` with the following columns: the predictor variables
supplied in `pred.var`, response variable (the name is extracted from
the model formula or call), and, if `length(Q) > 1`, one more column
named `"Quantile"`. `Quantile` is a factor with labels such as `"q0_05"`
and levels ordered by increasing probability, for an appropriate order
of labels in plots.

## Details

Partial dependence (Friedman 2001) shows the average predicted quantile
as a function of the selected predictor(s), with the remaining
predictors held at their observed values. For a linear quantile
regression without interactions or nonlinear terms, the partial
dependence is a straight line with slope equal to the estimated
coefficient; the comparison is most informative for models with splines
or interactions, and for quantile random forests (Meinshausen 2006) .

## References

Friedman JH (2001). “Greedy function approximation: A gradient boosting
machine.” *The Annals of Statistics*, **29**(5), 1189–1232.
[doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451) .  
  
Meinshausen N (2006). “Quantile regression forests.” *Journal of Machine
Learning Research*, **7**, 983–999.
<https://jmlr.org/papers/v7/meinshausen06a.html>.

## See also

[`partial`](https://bgreenwell.github.io/pdp/reference/partial.html),
[`ranger`](http://imbs-hl.github.io/ranger/reference/ranger.md),
[`rq`](https://rdrr.io/pkg/quantreg/man/rq.html),
[`gof_qr`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)

Other quantile regression:
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md),
[`permutation_test_qr-methods`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr-methods.md),
[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)

## Examples

``` r
# \donttest{
if (requireNamespace("pdp", quietly = TRUE) &&
    requireNamespace("ranger", quietly = TRUE) &&
    requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)

  # fit a quantile random forest
  qrf <- ranger::ranger(Examination ~ ., data = swiss, quantreg = TRUE, num.trees = 10)

  # 1) a plot for one quantile
  partial_qrf(qrf, pred.var = "Agriculture", Q = 0.5) |>
      ggplot(aes(Agriculture, Examination)) +
          geom_line()

  # 2) a plot for several quantiles
  partial_qrf(qrf, pred.var = "Agriculture") |>
     ggplot(aes(Agriculture, Examination, color = Quantile)) +
         geom_line()

  # 3) a plot for one quantile for 2 predictors (use small grid.resolution to save time)
  df <- partial_qrf(qrf, pred.var = c("Agriculture", "Catholic"), Q = 0.5,
      grid.resolution = 5)
  ggplot(df, aes(Agriculture, Catholic)) +
      geom_tile(aes(fill = Examination)) +
      labs(fill = "Median\nexamination")
}


if (requireNamespace("pdp", quietly = TRUE) &&
    requireNamespace("quantreg", quietly = TRUE) &&
    requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)

  # 4) linear quantile regression with a spline term
  qrm <- quantreg::rq(Examination ~ splines::bs(Agriculture, df = 3) + Catholic,
                      data = swiss, tau = c(0.1, 0.5, 0.9))
  partial_qrf(qrm, pred.var = "Agriculture", train = swiss) |>
      ggplot(aes(Agriculture, Examination, color = Quantile)) +
          geom_line()
}

# }
```
