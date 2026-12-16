# Interpreting quantile regression models with partial dependence

## 1 Introduction

Environmental conditions often affect not only the average response of
fish populations but also its variability. For example, favorable
conditions may allow, but not guarantee, high recruitment, so that the
upper quantiles of recruitment respond more strongly than the mean, a
pattern common for limiting factors in ecology (Cade and Noon 2003).
Quantile regression (Koenker and Bassett 1978) models conditional
quantiles directly, and quantile random forests (Meinshausen 2006) do so
nonparametrically, capturing nonlinear effects and interactions.

Unlike linear models, random forests do not have coefficients to
interpret. Partial dependence (Friedman 2001) summarizes a fitted model
by the average prediction as a function of one or two predictors,
averaging over the observed values of the other predictors. The function
[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
computes partial dependence for several quantiles at once, for

- quantile random forests fitted with
  `ranger::ranger(..., quantreg = TRUE)`, and
- linear quantile regressions fitted with
  [`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html).

The output has the same format for both model types, which makes the
models easy to compare. This vignette requires the packages `FSAdata`,
`quantreg`, and `ranger`.

``` r

library(rarefun)
library(dplyr)
library(ggplot2)
theme_set(theme_minimal())
library(patchwork)
library(quantreg)
library(ranger)
```

## 2 Data: pink salmon productivity and sea surface temperature

We use the dataset `PSalmonAK` from the package `FSAdata`: escapement
(spawners) and returns of pink salmon in northern Southeast Alaska by
brood year, 1960–1989, and the average June–November sea surface
temperature (SST) off Sitka, Alaska, in the year the juveniles enter the
ocean (Quinn and Deriso 1999).

The Ricker stock-recruitment model (Ricker 1954) with an environmental
covariate is linear on the log scale:
``` math
\log(R/S) = a - bS + cT + \varepsilon,
```
where $`R`$ is returns, $`S`$ is spawners, and $`T`$ is SST. Here $`a`$
is the productivity at low stock size, $`b`$ represents density
dependence, and $`c`$ is the SST effect. Quantile regression estimates
these parameters separately for each quantile $`\tau`$ of $`\log(R/S)`$.
We express escapement in millions of fish.

``` r

data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement),
           S = escapement / 1000) |>
    select(year, S, SST, logRS)
nrow(salmon)
#> [1] 30
summary(salmon)
#>       year            S              SST            logRS        
#>  Min.   :1960   Min.   :1.373   Min.   :10.26   Min.   :-0.2178  
#>  1st Qu.:1967   1st Qu.:2.473   1st Qu.:11.07   1st Qu.: 0.4554  
#>  Median :1974   Median :2.875   Median :11.48   Median : 0.8703  
#>  Mean   :1974   Mean   :3.225   Mean   :11.40   Mean   : 0.8691  
#>  3rd Qu.:1982   3rd Qu.:4.019   3rd Qu.:11.80   3rd Qu.: 1.4383  
#>  Max.   :1989   Max.   :8.799   Max.   :12.38   Max.   : 1.9453
```

Figure [1](#fig:salmondata) shows the productivity index against each
predictor.

``` r

p1 <- ggplot(salmon, aes(S, logRS)) +
    geom_point() +
    labs(x = "Escapement (millions)", y = "log(R/S)")
p2 <- ggplot(salmon, aes(SST, logRS)) +
    geom_point() +
    labs(x = "SST (°C)", y = "log(R/S)")
p1 + p2 + plot_layout(axes = "collect")
```

![Pink salmon productivity, log(R/S), versus escapement and sea surface
temperature
(SST).](qr-interpretation_files/figure-html/salmondata-1.png)

Figure 1: Pink salmon productivity, log(R/S), versus escapement and sea
surface temperature (SST).

With 30 observations, extreme quantiles are estimated from few data
points, so we use $`\tau \in \{0.1, 0.5, 0.9\}`$ and interpret the outer
quantiles with caution.

``` r

taus <- c(0.1, 0.5, 0.9)
```

## 3 Linear quantile regression

Fit the Ricker model with SST at the three quantiles and inspect the
coefficients with bootstrap standard errors:

``` r

qr_lin <- rq(logRS ~ S + SST, data = salmon, tau = taus)
set.seed(1)
summary(qr_lin, se = "boot", R = 999)
#> 
#> Call: rq(formula = logRS ~ S + SST, tau = taus, data = salmon)
#> 
#> tau: [1] 0.1
#> 
#> Coefficients:
#>             Value    Std. Error t value  Pr(>|t|)
#> (Intercept) -5.56087  1.97798   -2.81139  0.00907
#> S           -0.04686  0.10414   -0.44999  0.65631
#> SST          0.52935  0.18477    2.86493  0.00798
#> 
#> Call: rq(formula = logRS ~ S + SST, tau = taus, data = salmon)
#> 
#> tau: [1] 0.5
#> 
#> Coefficients:
#>             Value    Std. Error t value  Pr(>|t|)
#> (Intercept) -6.50224  2.54116   -2.55877  0.01643
#> S           -0.13968  0.09017   -1.54914  0.13299
#> SST          0.68796  0.21370    3.21923  0.00333
#> 
#> Call: rq(formula = logRS ~ S + SST, tau = taus, data = salmon)
#> 
#> tau: [1] 0.9
#> 
#> Coefficients:
#>             Value    Std. Error t value  Pr(>|t|)
#> (Intercept) -4.74556  3.33838   -1.42152  0.16662
#> S           -0.12841  0.15091   -0.85086  0.40233
#> SST          0.57091  0.30770    1.85545  0.07448
```

The estimated SST coefficient is positive at all three quantiles, and
the escapement coefficient is negative (density dependence), though
imprecisely estimated.

[`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
accepts the `rq` model directly. By default, it uses all quantiles the
model was fitted for (`Q` must be a subset of the fitted `tau`). We pass
the training data with `train` and use `grid.resolution` to set the
number of predictor values.

``` r

pd_lin_sst <- partial_qrf(qr_lin, pred.var = "SST", train = salmon, grid.resolution = 20)
head(pd_lin_sst)
#>        SST       logRS Quantile
#> 1 10.26000 -0.28088954     q0_1
#> 2 10.37158 -0.22182519     q0_1
#> 3 10.48316 -0.16276083     q0_1
#> 4 10.59474 -0.10369647     q0_1
#> 5 10.70632 -0.04463212     q0_1
#> 6 10.81789  0.01443224     q0_1
levels(pd_lin_sst$Quantile)
#> [1] "q0_1" "q0_5" "q0_9"
```

For a linear model without interactions, partial dependence is a
straight line with slope equal to the coefficient, which we can confirm:

``` r

pd_lin_sst |>
    group_by(Quantile) |>
    summarize(slope = diff(range(logRS)) / diff(range(SST)))
#> # A tibble: 3 × 2
#>   Quantile slope
#>   <fct>    <dbl>
#> 1 q0_1     0.529
#> 2 q0_5     0.688
#> 3 q0_9     0.571
coef(qr_lin)["SST", ]
#>  tau= 0.1  tau= 0.5  tau= 0.9 
#> 0.5293504 0.6879615 0.5709132
```

Partial dependence becomes more informative when the model includes
nonlinear terms. For example, using a B-spline for SST:

``` r

qr_spl <- rq(logRS ~ S + splines::bs(SST, df = 3), data = salmon, tau = taus)
pd_spl_sst <- partial_qrf(qr_spl, pred.var = "SST", train = salmon, grid.resolution = 20)
```

Note that `pred.var` refers to the original variable name (`SST`), even
though it enters the model through
[`splines::bs()`](https://rdrr.io/r/splines/bs.html).

## 4 Quantile random forest

A quantile random forest grows a regression forest and keeps all
responses in the terminal nodes, so any conditional quantile can be
estimated from the same model. Because predictions are not restricted to
any functional form, partial dependence is the main tool for
interpretation.

``` r

set.seed(2024)
qrf <- ranger(logRS ~ S + SST, data = salmon,
              quantreg = TRUE, num.trees = 1000, min.node.size = 5)
pd_qrf_sst <- partial_qrf(qrf, pred.var = "SST", Q = taus, grid.resolution = 20)
```

For a `ranger` model, `Q` can be any set of probabilities; they do not
need to be specified when fitting.

## 5 Comparing models

Combine the partial dependence results for SST from the three models
(Figure [2](#fig:pdsst)). The rug shows the observed SST values; partial
dependence is unreliable outside the range of the data and where data
are sparse.

``` r

pd_sst <- bind_rows(
    mutate(pd_lin_sst, model = "Linear QR"),
    mutate(pd_spl_sst, model = "Spline QR"),
    mutate(pd_qrf_sst, model = "Quantile random forest")
) |>
    mutate(model = factor(model, levels = c("Linear QR", "Spline QR", "Quantile random forest")))

ggplot(pd_sst, aes(SST, logRS, color = Quantile)) +
    geom_line() +
    geom_rug(data = salmon, aes(x = SST), inherit.aes = FALSE) +
    facet_wrap(~model) +
    scale_color_discrete(labels = taus) +
    guides(color = guide_legend(reverse = TRUE)) +
    labs(x = "SST (°C)", y = "log(R/S)")
```

![Partial dependence of pink salmon productivity on SST for the 0.1,
0.5, and 0.9
quantiles.](qr-interpretation_files/figure-html/pdsst-1.png)

Figure 2: Partial dependence of pink salmon productivity on SST for the
0.1, 0.5, and 0.9 quantiles.

The linear and random forest models both suggest that productivity tends
to increase with SST over the observed range at all three quantiles. The
spline model is much more variable: its curves bend sharply, and the 0.5
and 0.9 curves cross at low SST, which is impossible for true quantiles.
With 30 observations, three spline degrees of freedom per quantile are
likely too many, and these wiggles are probably overfitting rather than
real features of the SST response. The random forest produces step-like
curves (a consequence of tree splits); with 30 observations, their
details should not be over-interpreted either. The vertical distance
between the 0.1 and 0.9 curves describes the spread of the conditional
distribution; where it changes with the predictor, the effect differs
among quantiles.

The same comparison for escapement (Figure [3](#fig:pdesc)):

``` r

pd_esc <- bind_rows(
    mutate(partial_qrf(qr_lin, pred.var = "S", train = salmon, grid.resolution = 20),
           model = "Linear QR"),
    mutate(partial_qrf(qrf, pred.var = "S", Q = taus, grid.resolution = 20),
           model = "Quantile random forest")
)

ggplot(pd_esc, aes(S, logRS, color = Quantile)) +
    geom_line() +
    geom_rug(data = salmon, aes(x = S), inherit.aes = FALSE) +
    facet_wrap(~model) +
    scale_color_discrete(labels = taus) +
    guides(color = guide_legend(reverse = TRUE)) +
    labs(x = "Escapement (millions)", y = "log(R/S)")
```

![Partial dependence of pink salmon productivity on escapement for the
0.1, 0.5, and 0.9
quantiles.](qr-interpretation_files/figure-html/pdesc-1.png)

Figure 3: Partial dependence of pink salmon productivity on escapement
for the 0.1, 0.5, and 0.9 quantiles.

Both models suggest lower productivity at higher escapement, as expected
under density dependence, but the shapes differ. A single large
escapement (1985, about 8.8 million) occupies most of the upper range of
`S`, so the right part of these curves rests on one observation: the
linear model extends its trend there, whereas the random forest
predictions stay flat because the trees have no observations between
about 5 and 8.8 million to split on.

## 6 Two predictors

Partial dependence on two predictors shows how they act jointly. Use a
small `grid.resolution` to limit computation, since the model is
evaluated on every combination of grid values (Figure [4](#fig:pd2d)).

``` r

pd_2d <- partial_qrf(qrf, pred.var = c("S", "SST"), Q = 0.5, grid.resolution = 15)

ggplot(pd_2d, aes(S, SST)) +
    geom_tile(aes(fill = logRS)) +
    geom_point(data = salmon, shape = 1) +
    scale_fill_viridis_c() +
    labs(x = "Escapement (millions)", y = "SST (°C)", fill = "Median\nlog(R/S)")
```

![Partial dependence of the median log(R/S) on escapement and SST from
the quantile random forest. Points show the observed
data.](qr-interpretation_files/figure-html/pd2d-1.png)

Figure 4: Partial dependence of the median log(R/S) on escapement and
SST from the quantile random forest. Points show the observed data.

Large parts of the grid have no nearby observations (for example, high
escapement with low SST), and the predictions there are extrapolations.
For a single quantile, the output has no `Quantile` column.

## 7 Interpretation notes

- Partial dependence shows the average model prediction, not a causal
  effect. When predictors are strongly correlated, it averages over
  combinations that may not occur in the data.
- For linear quantile regression without interactions, partial
  dependence is a straight line, and the coefficients carry the same
  information. Partial dependence is most useful for nonlinear terms,
  interactions, and machine-learning models such as quantile random
  forests.
- Quantile curves from separate
  [`rq()`](https://rdrr.io/pkg/quantreg/man/rq.html) fits can cross,
  especially with small samples and outside the data range; quantile
  random forests do not have this problem within the same model because
  all quantiles come from one conditional distribution.
- Check out-of-sample performance before interpreting a model: see
  [`vignette("qr-goodness-of-fit", package = "rarefun")`](https://vlyubchich.github.io/rarefun/articles/qr-goodness-of-fit.md)
  for goodness-of-fit measures and permutation tests for quantile
  regression.

## References

Cade, B. S., and B. R. Noon. 2003. “A Gentle Introduction to Quantile
Regression for Ecologists.” *Frontiers in Ecology and the Environment* 1
(8): 412–20.
<https://doi.org/10.1890/1540-9295(2003)001%5B0412:AGITQR%5D2.0.CO;2>.

Friedman, J. H. 2001. “Greedy Function Approximation: A Gradient
Boosting Machine.” *The Annals of Statistics* 29 (5): 1189–232.
<https://doi.org/10.1214/aos/1013203451>.

Koenker, R., and G. Bassett. 1978. “Regression Quantiles.”
*Econometrica* 46 (1): 33–50. <https://doi.org/10.2307/1913643>.

Meinshausen, N. 2006. “Quantile Regression Forests.” *Journal of Machine
Learning Research* 7: 983–99.
<https://jmlr.org/papers/v7/meinshausen06a.html>.

Quinn, T. J., and R. B. Deriso. 1999. *Quantitative Fish Dynamics*.
Oxford University Press.

Ricker, W. E. 1954. “Stock and Recruitment.” *Journal of the Fisheries
Research Board of Canada* 11 (5): 559–623.
<https://doi.org/10.1139/f54-039>.
