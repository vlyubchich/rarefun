# Goodness of fit for quantile regression

## 1 Introduction

Least-squares regression is evaluated with the mean squared error and
$`R^2`$, but these measures are not suitable for quantile regression,
which minimizes a different loss. This vignette shows how to evaluate
quantile regression models with three functions:

- [`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
  computes the mean pinball (check) loss for one quantile;
- [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  computes the goodness-of-fit measures $`R^1`$ and ATWE of Haupt et
  al. (2011) for several quantiles at once;
- [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  tests whether a model has more skill than expected by chance, by
  permuting the response and refitting the model.

The examples use fisheries data from the package `FSAdata` and models
from the packages `quantreg` and `ranger`.

``` r

library(rarefun)
library(dplyr)
library(ggplot2)
theme_set(theme_minimal())
```

``` r

library(quantreg)
library(ranger)
```

## 2 Pinball loss

For a quantile probability $`\tau`$ and residual $`u = y - \hat{y}`$,
the check function (Koenker and Bassett 1978) is
``` math
\rho_\tau(u) = (\tau - I_{u<0})\,u,
```
which equals $`\tau u`$ for $`u \ge 0`$ (under-prediction) and
$`(\tau - 1)u`$ for $`u < 0`$ (over-prediction). The pinball loss is the
average of $`\rho_\tau(u)`$ over observations. For $`\tau = 0.9`$,
under-predicting costs nine times more than over-predicting by the same
amount, so the loss is minimized by the 0.9 quantile (Figure
[1](#fig:checkfun)). For $`\tau = 0.5`$, the loss is half the mean
absolute error.

``` r

check_df <- expand.grid(u = seq(-2, 2, by = 0.05), tau = c(0.1, 0.5, 0.9)) |>
    mutate(loss = (tau - (u < 0)) * u,
           tau = factor(tau))

ggplot(check_df, aes(u, loss, color = tau)) +
    geom_line() +
    labs(x = "Residual, u = y - prediction", y = "Check loss", color = "Quantile")
```

![The check function for three quantile
probabilities.](qr-goodness-of-fit_files/figure-html/checkfun-1.png)

Figure 1: The check function for three quantile probabilities.

[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
takes observations, predictions (a vector of the same length or a single
value that is recycled), and one `tau`:

``` r

y <- c(1, 2, 3, 4, 10)
pinball_loss(obs = y, pred = 3, tau = 0.5)
#> [1] 1.1
pinball_loss(obs = y, pred = 3, tau = 0.9)
#> [1] 1.5
```

For a fixed set of observations, the constant prediction that minimizes
the pinball loss is a sample $`\tau`$-quantile, which makes the pinball
loss a natural score for quantile predictions:

``` r

candidates <- seq(0, 12, by = 0.5)
loss_09 <- sapply(candidates, function(p) pinball_loss(y, p, tau = 0.9))
candidates[which.min(loss_09)]
#> [1] 10
quantile(y, 0.9, type = 1)
#> 90% 
#>  10
```

Here, the minimizer coincides with the sample quantile defined by the
inverse of the empirical distribution function (`type = 1`); the default
[`quantile()`](https://rdrr.io/r/stats/quantile.html) method
(`type = 7`) interpolates between observations and gives a different
value for small samples. Missing values propagate unless `na.rm = TRUE`.
Unlike
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md),
[`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
also accepts $`\tau = 0`$ and $`\tau = 1`$.

## 3 Goodness-of-fit measures: R1 and ATWE

Haupt et al. (2011) define two measures for a quantile $`\tau`$. The
average $`\tau`$-weighted absolute error is the pinball loss of the
model,
``` math
\mathrm{ATWE}(\tau) = n^{-1} \sum_{i=1}^n \rho_\tau(y_i - \hat{y}_i(\tau)),
```
and $`R^1`$ compares it with the loss of a baseline model that predicts
the observed $`\tau`$-quantile $`y_\tau`$ for every observation:
``` math
R^1(\tau) = 1 - \frac{\sum_{i=1}^n \rho_\tau(y_i - \hat{y}_i(\tau))}{\sum_{i=1}^n \rho_\tau(y_i - y_\tau)}.
```
Following the result above,
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
uses the type 1 sample quantile for $`y_\tau`$, so the baseline is the
best constant prediction. $`R^1`$ is an analogue of $`R^2`$: it equals 0
when the model is no better than the constant quantile, and 1 for
perfect predictions. In sample, quantile regression with an intercept
cannot do worse than the best constant, so $`R^1 \ge 0`$. It can be
negative out of sample, when the model predicts worse than the constant
quantile. Lower ATWE and higher $`R^1`$ are better. ATWE is in the units
of the response, while $`R^1`$ is unitless.

### 3.1 Example: length-weight relationships of lake fish

The dataset `InchLake2` from `FSAdata` contains total lengths (inches)
and weights (grams) of fish caught in Inch Lake, Wisconsin, in 2007 and
2008. We keep species with at least 25 fish and model log weight as a
function of log length and species, the usual allometric length-weight
model. The upper and lower quantiles of weight at a given length
describe fish in better and worse condition.

``` r

data(InchLake2, package = "FSAdata")
fish <- InchLake2 |>
    group_by(species) |>
    filter(n() >= 25) |>
    ungroup() |>
    mutate(species = droplevels(species),
           logW = log(weight),
           logL = log(length)) |>
    as.data.frame()
table(fish$species)
#> 
#>    Black Crappie         Bluegill Bluntnose Minnow      Iowa Darter  Largemouth Bass 
#>               25              210               98               32               90 
#>     Yellow Perch 
#>               38
```

Small fish show more scatter on the log scale, partly because lengths
and weights are recorded to 0.1 units (Figure [2](#fig:fishdata)). One
Bluntnose Minnow recorded at 0.4 inches and 2.2 g is implausibly heavy
for its length; we keep it because quantile regression is robust to
outlying responses, but in a real analysis it should be checked.

``` r

ggplot(fish, aes(logL, logW, color = species)) +
    geom_point(alpha = 0.6) +
    labs(x = "log(length, inches)", y = "log(weight, g)", color = "Species")
```

![Length-weight data of fish from Inch Lake, Wisconsin, on the log
scale.](qr-goodness-of-fit_files/figure-html/fishdata-1.png)

Figure 2: Length-weight data of fish from Inch Lake, Wisconsin, on the
log scale.

Split the data into training (70%) and testing (30%) sets within each
species, so that all species are represented in both sets:

``` r

set.seed(42)
test_idx <- unlist(lapply(split(seq_len(nrow(fish)), fish$species),
                          function(i) sample(i, round(0.3 * length(i)))))
train <- fish[-test_idx, ]
test <- fish[test_idx, ]
c(train = nrow(train), test = nrow(test))
#> train  test 
#>   345   148
```

Fit three models on the training set for $`\tau \in \{0.1, 0.5, 0.9\}`$:
linear quantile regression with a common slope, linear quantile
regression with species-specific slopes, and a quantile random forest.
The interaction model may print a warning that the solution may be
nonunique, which is common for linear programming solutions of quantile
regression and does not affect predictions here.

``` r

taus <- c(0.1, 0.5, 0.9)
m_rq <- rq(logW ~ logL + species, data = train, tau = taus)
m_rq_int <- rq(logW ~ logL * species, data = train, tau = taus)
set.seed(1)
m_qrf <- ranger(logW ~ logL + species, data = train, quantreg = TRUE, num.trees = 500)
```

Predict the quantiles on the testing set. Predictions from
[`rq()`](https://rdrr.io/pkg/quantreg/man/rq.html) and
[`ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md) have
column names that contain the quantile probabilities:

``` r

pred_rq <- predict(m_rq, newdata = test)
pred_rq_int <- predict(m_rq_int, newdata = test)
pred_qrf <- predict(m_qrf, test, type = "quantiles", quantiles = taus)$predictions
colnames(pred_rq)
#> [1] "tau= 0.1" "tau= 0.5" "tau= 0.9"
colnames(pred_qrf)
#> [1] "quantile= 0.1" "quantile= 0.5" "quantile= 0.9"
```

Therefore,
[`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
can infer `tau` from the column names, so the argument can be omitted:

``` r

gof_qr(test$logW, pred_rq)
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> R1      0.86597092    0.90934048    0.84597909
#> ATWE    0.04717617    0.09342834    0.04727178
```

For predictions from other sources, supply `tau` explicitly (for
example, `gof_qr(obs, pred, tau = c(0.1, 0.5, 0.9))`). The ATWE values
equal the pinball loss computed for each column separately:

``` r

sapply(seq_along(taus), function(j) pinball_loss(test$logW, pred_rq[, j], taus[j]))
#> [1] 0.04717617 0.09342834 0.04727178
```

Compare the three models on the testing set (Figure
[3](#fig:gofcompare)).

``` r

gof_all <- list("Linear QR" = pred_rq,
                "Linear QR, species slopes" = pred_rq_int,
                "Quantile random forest" = pred_qrf) |>
    lapply(function(p) gof_qr(test$logW, p))

gof_df <- bind_rows(lapply(names(gof_all), function(m) {
    data.frame(model = m,
               tau = taus,
               measure = rep(rownames(gof_all[[m]]), each = length(taus)),
               value = c(t(gof_all[[m]])))
}))

ggplot(gof_df, aes(factor(tau), value, color = model, group = model)) +
    geom_point(size = 2) +
    geom_line() +
    facet_wrap(~measure, scales = "free_y") +
    labs(x = "Quantile", y = NULL, color = "Model")
```

![Out-of-sample goodness of fit of three quantile regression models for
fish weight. Higher R1 and lower ATWE are
better.](qr-goodness-of-fit_files/figure-html/gofcompare-1.png)

Figure 3: Out-of-sample goodness of fit of three quantile regression
models for fish weight. Higher R1 and lower ATWE are better.

``` r

lapply(gof_all, round, 3)
#> $`Linear QR`
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> R1           0.866         0.909         0.846
#> ATWE         0.047         0.093         0.047
#> 
#> $`Linear QR, species slopes`
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> R1           0.866         0.910         0.834
#> ATWE         0.047         0.093         0.051
#> 
#> $`Quantile random forest`
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> R1           0.804         0.882         0.761
#> ATWE         0.069         0.121         0.073
```

The linear models have higher $`R^1`$ and lower ATWE than the quantile
random forest at all three quantiles, and allowing species-specific
slopes changes the results little. This is expected: the allometric
length-weight relationship is close to linear on the log scale, which
the linear models capture with few parameters, whereas the forest
approximates it with steps. The more flexible model is not always
better, which is why out-of-sample comparisons are useful.

Note that out of sample, the denominator of $`R^1`$ uses the quantile of
the *testing* data, so $`R^1`$ measures improvement over a constant
prediction that has access to the test-set quantile.

## 4 Permutation tests

Goodness-of-fit measures computed on the data used for fitting are
optimistic, and with small samples, even a model with no real predictive
skill can achieve a positive $`R^1`$.
[`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
assesses whether the observed fit is better than expected under the null
hypothesis that the response is unrelated to the predictors:

1.  compute $`R^1`$ and the pinball loss for the model fitted to the
    observed data;
2.  permute the response (globally or within groups), refit the model to
    the permuted data, and compute the statistics on the same permuted
    data;
3.  repeat `MC` times and compute Monte Carlo p-values: the proportion
    of permutations with $`R^1`$ at least as large as observed (upper
    tail) and with pinball loss at least as small as observed (lower
    tail), using the plus-one correction.

Because the model is refitted for each permutation, both the observed
and permuted statistics include the same in-sample optimism, so the
comparison is fair. The user supplies two functions:

- `fit_fn(data)` returns a fitted model;
- `predict_fn(model, data, tau)` returns a matrix of predictions with
  one column per quantile in `tau`.

### 4.1 Example: does SST explain salmon productivity?

We return to the pink salmon data used in
[`vignette("qr-interpretation", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/qr-interpretation.md):
30 brood years of escapement and returns, with sea surface temperature
(SST) off Sitka, Alaska (Quinn and Deriso 1999). The response is the log
of returns per spawner, $`\log(R/S)`$, and the predictors are escapement
(millions of fish) and SST, following a Ricker model with an
environmental covariate (Ricker 1954).

``` r

data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement),
           S = escapement / 1000) |>
    select(year, S, SST, logRS)

fit_ricker <- function(data) rq(logRS ~ S + SST, data = data, tau = taus)
predict_rq <- function(model, data, tau) predict(model, newdata = data)
```

Run the permutation test with 999 permutations; the `seed` argument
makes the result reproducible without changing the random number state
of the session. When `model` is not supplied, the observed model is
fitted with `fit_fn(data)`.

``` r

pt_ricker <- permutation_test_qr(
    data = salmon,
    response_col = "logRS",
    tau = taus,
    fit_fn = fit_ricker,
    predict_fn = predict_rq,
    MC = 999,
    seed = 1
)
pt_ricker
#> 
#> Permutation test for quantile regression goodness of fit
#> 
#> Permutations: 999 (global)
#> H1: R1 greater / pinball loss smaller than under random permutation
#> 
#>  tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#>  0.1      0.2842      0.008               0.07129                0.008
#>  0.5      0.2727      0.001               0.17990                0.001
#>  0.9      0.1968      0.020               0.07377                0.020
#> 
#> P-values are not adjusted for multiple quantiles.
```

The printed summary is also available as a data frame with
`summary(pt_ricker)`, and the full permutation distributions are stored
in `pt_ricker$permutation_R1` and `pt_ricker$permutation_pinball_loss`.

The observed in-sample $`R^1`$ values are modest, but larger than in
most permutations, giving small p-values at each quantile. Note that the
p-values for $`R^1`$ and for the pinball loss are identical. Permuting
the response does not change its empirical quantiles, so the baseline
loss in the denominator of $`R^1`$ is the same for all permutations, and
$`R^1`$ is a decreasing function of the pinball loss. The two statistics
therefore order the permutations identically; both are reported because
$`R^1`$ is easier to interpret, while the pinball loss is in the units
of the response.

The [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
shows the permutation distributions with the observed values (Figure
[4](#fig:permdist)); use `which = "pinball_loss"` for the loss.

``` r

plot(pt_ricker)
```

![Permutation distributions of R1 for the Ricker model with SST (999
permutations). Vertical lines mark the observed
values.](qr-goodness-of-fit_files/figure-html/permdist-1.png)

Figure 4: Permutation distributions of R1 for the Ricker model with SST
(999 permutations). Vertical lines mark the observed values.

Compare with a model that uses escapement only:

``` r

fit_ricker0 <- function(data) rq(logRS ~ S, data = data, tau = taus)
pt_ricker0 <- permutation_test_qr(
    data = salmon,
    response_col = "logRS",
    tau = taus,
    fit_fn = fit_ricker0,
    predict_fn = predict_rq,
    MC = 999,
    seed = 1
)
summary(pt_ricker0)
#>   tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#> 1 0.1  0.02238208      0.562            0.09737445                0.562
#> 2 0.5  0.06599443      0.098            0.23103836                0.098
#> 3 0.9  0.00132849      0.948            0.09172984                0.948
```

The escapement-only model shows little evidence of skill beyond what is
expected by chance (the smallest p-value, at the median, is about 0.1),
so the skill of the full model comes mainly from SST. Keep in mind that
the test assesses the whole model against a model with no predictors,
separately for each quantile, and the p-values are not adjusted for
testing several quantiles. With 30 years of data, these results are
suggestive rather than definitive.

### 4.2 Example: permutations within groups

When some structure in the data should be preserved under the null
hypothesis, permute the response within groups using `group_col`. In the
fish data, species differ greatly in size, so weight is associated with
species regardless of length. Permuting weights within species keeps
these species differences and tests whether length explains weight
beyond species.

``` r

fit_lw <- function(data) rq(logW ~ logL + species, data = data, tau = taus)
pt_lw <- permutation_test_qr(
    data = fish,
    response_col = "logW",
    tau = taus,
    fit_fn = fit_lw,
    predict_fn = predict_rq,
    group_col = "species",
    MC = 199,
    seed = 1
)
pt_lw
#> 
#> Permutation test for quantile regression goodness of fit
#> 
#> Permutations: 199 (within groups of 'species')
#> H1: R1 greater / pinball loss smaller than under random permutation
#> 
#>  tau observed_R1 p_value_R1 observed_pinball_loss p_value_pinball_loss
#>  0.1      0.8749      0.005               0.04534                0.005
#>  0.5      0.9135      0.005               0.09277                0.005
#>  0.9      0.8330      0.005               0.05114                0.005
#> 
#> P-values are not adjusted for multiple quantiles.
apply(pt_lw$permutation_R1, 2, range)
#>      quantile= 0.1 quantile= 0.5 quantile= 0.9
#> [1,]     0.2883141     0.5456407     0.5319592
#> [2,]     0.2998462     0.5501030     0.5379678
```

Even with the response permuted within species, the refitted models
reach $`R^1`$ values well above zero because species alone explains much
of the variation in weight. A global permutation would destroy the
species effect as well and would compare the observed model with an
unrealistically weak null. None of the 199 permutations reached the
observed $`R^1`$, so the p-values equal the smallest possible value,
$`1/(\mathrm{MC} + 1) = 0.005`$; increase `MC` for finer resolution.

### 4.3 Computational notes

- Each permutation refits the model, so the computing time is about `MC`
  times the time to fit and predict once. Linear quantile regression is
  fast; for quantile random forests, use fewer trees, a smaller `MC`, or
  parallel computing.
- With `parallel = TRUE`, the permutations are distributed with the
  package `future.apply` according to the backend set by
  [`future::plan()`](https://future.futureverse.org/reference/plan.html).
  Each permutation uses its own random-number stream derived from
  `seed`, so the results are identical to the sequential run. Inside
  `fit_fn` and `predict_fn`, refer to functions from other packages as
  `pkg::fun`, and use a single thread for multithreaded models to avoid
  oversubscribing cores:

``` r

fit_qrf <- function(data) {
    ranger::ranger(logW ~ logL + species, data = data, quantreg = TRUE,
                   num.trees = 200, num.threads = 1)
}
predict_qrf <- function(model, data, tau) {
    predict(model, data, type = "quantiles", quantiles = tau)$predictions
}
future::plan("multisession", workers = 4)
pt_qrf <- permutation_test_qr(fish, response_col = "logW", tau = taus,
                              fit_fn = fit_qrf, predict_fn = predict_qrf,
                              group_col = "species", MC = 199, seed = 1,
                              parallel = TRUE)
future::plan("sequential")
```

- Statistics are computed in sample for each refit. Flexible models such
  as random forests fit their training data very closely, so both the
  observed and permuted $`R^1`$ can be high, and the test may have
  little power. For such models, consider comparing out-of-sample
  performance with
  [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  on held-out data.
- Supply `observed_predictions` instead of `model` if the observed
  predictions are already available; they should be computed on `data`
  in the same way as `predict_fn` computes predictions for each permuted
  fit.

## 5 Summary

| Function | Purpose | Notes |
|----|----|----|
| [`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md) | Mean check loss for one quantile | Accepts a scalar prediction; `tau` in \[0, 1\]; `na.rm` option |
| [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md) | $`R^1`$ and ATWE for one or more quantiles | Infers `tau` from [`rq()`](https://rdrr.io/pkg/quantreg/man/rq.html) and [`ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md) column names |
| [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md) | Permutation test of model skill | User-defined `fit_fn` and `predict_fn`; optional `group_col`; reproducible with `seed`; `parallel = TRUE` with `future`; [`print()`](https://rdrr.io/r/base/print.html), [`summary()`](https://rdrr.io/r/base/summary.html), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods |

## References

Haupt, H., K. Kagerer, and J. Schnurbus. 2011. “Cross-Validating Fit and
Predictive Accuracy of Nonlinear Quantile Regressions.” *Journal of
Applied Statistics* 38 (12): 2939–54.
<https://doi.org/10.1080/02664763.2011.573542>.

Koenker, R., and G. Bassett. 1978. “Regression Quantiles.”
*Econometrica* 46 (1): 33–50. <https://doi.org/10.2307/1913643>.

Quinn, T. J., and R. B. Deriso. 1999. *Quantitative Fish Dynamics*.
Oxford University Press.

Ricker, W. E. 1954. “Stock and Recruitment.” *Journal of the Fisheries
Research Board of Canada* 11 (5): 559–623.
<https://doi.org/10.1139/f54-039>.
