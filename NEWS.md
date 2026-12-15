# rarefun 0.2.0

## New features

* Added `pinball_loss()` as the shared quantile-loss calculation used by `gof_qr()`.
* Added `permutation_test_qr()` for permutation-based inference on `R1` and pinball
  loss, returning an object of class `"permutation_test_qr"` with `print()`,
  `summary()`, and `plot()` methods.
* `permutation_test_qr()` gains `parallel = TRUE` to evaluate permutations with
  `future.apply` under the user's `future::plan()`. Each permutation (and the
  observed fit) uses its own L'Ecuyer-CMRG random-number stream derived from
  `seed`, so results are identical for sequential and parallel evaluation.
* `permutation_test_qr()` fits the observed model with `fit_fn(data)` when both
  `model` and `observed_predictions` are `NULL`.
* `partial_qrf()` now also accepts linear quantile regressions from `quantreg::rq()`
  (classes `rq` and `rqs`), and the `Quantile` column is now a factor ordered by
  probability, as documented.
* `mcc()` returns an object of class `"rarefun_mcc"` with a compact `print()` method;
  `rare_heatwaves()` results gain a compact `print()` method. List elements are
  unchanged.
* Added `inst/CITATION`, a pkgdown site configuration, and `@family` cross-links
  between help pages.

## Changes in results

* The `R1` baseline in `gof_qr()` and `permutation_test_qr()` now uses the type 1
  sample quantile (`stats::quantile(type = 1)`), which minimizes the pinball loss
  among constant predictions. Previously, the default type 7 quantile slightly
  inflated `R1` in small samples.
* `rare_residuals()`: `residual_fourier` now contains deviations from the fixed
  Fourier climatology (mean level plus seasonal cycle) estimated on
  `climatology_period`. Previously, the long-term trend level was included, so the
  values were not centered at zero.
* `rare_dbscan()`: anomaly `scores` are now the rescaled k-nearest-neighbor
  distances, so isolated points have scores close to 1, as documented. Previously,
  the scores were inverted.
* `rare_iforest()` draws the `isotree` seed from R's random-number generator
  (unless `seed` is passed via `...`), so `set.seed()` makes results reproducible.
  The default `nthreads` is now `getOption("rarefun.nthreads", 1L)` instead of
  `parallel::detectCores() - 1`.

## Dependencies

* `kneedle()` no longer requires `quantmod` (peaks are found internally), which also
  removes the hidden `quantmod` requirement of `rare_dbscan()` and `rare_residuals()`.
* `pdp`, `RANN`, and `geosphere` moved from Imports to Suggests; they are needed only
  by `partial_qrf()` and `match_spatial_points()`.

## Documentation

* Reorganized the vignettes: a short "Getting started" overview and three topic
  vignettes ("Rare events: identification, visualization, and testing",
  "Interpreting quantile regression models with partial dependence", and
  "Goodness of fit for quantile regression") with fisheries examples from `FSAdata`.
  Vignettes are now built with the package.
* Documented that ATWE in `gof_qr()` is the mean pinball loss reported by
  `pinball_loss()` and `permutation_test_qr()`.
* Corrected the description of the bootstrap p-value in `mcc()` (obtained by
  inverting bootstrap percentile intervals).

# rarefun 0.1.0

* Initial release of the rarefun package
* Added `rare_iforest()` for anomaly detection using Isolation Forest
* Added `rare_dbscan()` for anomaly detection using DBSCAN clustering
* Added `rare_residuals()` for residual-based anomaly detection
* Added `match_spatial_points()` for spatial point matching
* Added `gof_qr()` for goodness-of-fit tests in quantile regression
* Added `mcc()` for Matthews Correlation Coefficient calculation
* Added `partial_qrf()` for partial quantile random forest analysis
* Added `kneedle()` for knee point detection in curves
