# Changelog

## rarefun 0.2.0

### New features

- Added
  [`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
  as the shared quantile-loss calculation used by
  [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md).
- Added
  [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  for permutation-based inference on `R1` and pinball loss, returning an
  object of class `"permutation_test_qr"` with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
- [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  gains `parallel = TRUE` to evaluate permutations with `future.apply`
  under the user’s
  [`future::plan()`](https://future.futureverse.org/reference/plan.html).
  Each permutation (and the observed fit) uses its own L’Ecuyer-CMRG
  random-number stream derived from `seed`, so results are identical for
  sequential and parallel evaluation.
- [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  fits the observed model with `fit_fn(data)` when both `model` and
  `observed_predictions` are `NULL`.
- [`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
  now also accepts linear quantile regressions from
  [`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html) (classes
  `rq` and `rqs`), and the `Quantile` column is now a factor ordered by
  probability, as documented.
- [`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md)
  returns an object of class `"rarefun_mcc"` with a compact
  [`print()`](https://rdrr.io/r/base/print.html) method;
  [`rare_heatwaves()`](https://vlyubchich.github.io/rarefun/reference/rare_heatwaves.md)
  results gain a compact [`print()`](https://rdrr.io/r/base/print.html)
  method. List elements are unchanged.
- Added `inst/CITATION`, a pkgdown site configuration, and `@family`
  cross-links between help pages.

### Changes in results

- The `R1` baseline in
  [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  and
  [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md)
  now uses the type 1 sample quantile (`stats::quantile(type = 1)`),
  which minimizes the pinball loss among constant predictions.
  Previously, the default type 7 quantile slightly inflated `R1` in
  small samples.
- [`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md):
  `residual_fourier` now contains deviations from the fixed Fourier
  climatology (mean level plus seasonal cycle) estimated on
  `climatology_period`. Previously, the long-term trend level was
  included, so the values were not centered at zero.
- [`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md):
  anomaly `scores` are now the rescaled k-nearest-neighbor distances, so
  isolated points have scores close to 1, as documented. Previously, the
  scores were inverted.
- [`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
  draws the `isotree` seed from R’s random-number generator (unless
  `seed` is passed via `...`), so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) makes results
  reproducible. The default `nthreads` is now
  `getOption("rarefun.nthreads", 1L)` instead of
  `parallel::detectCores() - 1`.

### Dependencies

- [`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md)
  no longer requires `quantmod` (peaks are found internally), which also
  removes the hidden `quantmod` requirement of
  [`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
  and
  [`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md).
- `pdp`, `RANN`, and `geosphere` moved from Imports to Suggests; they
  are needed only by
  [`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
  and
  [`match_spatial_points()`](https://vlyubchich.github.io/rarefun/reference/match_spatial_points.md).

### Documentation

- Reorganized the vignettes: a short “Getting started” overview and
  three topic vignettes (“Rare events: identification, visualization,
  and testing”, “Interpreting quantile regression models with partial
  dependence”, and “Goodness of fit for quantile regression”) with
  fisheries examples from `FSAdata`. Vignettes are now built with the
  package.
- Documented that ATWE in
  [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  is the mean pinball loss reported by
  [`pinball_loss()`](https://vlyubchich.github.io/rarefun/reference/pinball_loss.md)
  and
  [`permutation_test_qr()`](https://vlyubchich.github.io/rarefun/reference/permutation_test_qr.md).
- Corrected the description of the bootstrap p-value in
  [`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md)
  (obtained by inverting bootstrap percentile intervals).

## rarefun 0.1.0

CRAN release: 2026-06-02

- Initial release of the rarefun package
- Added
  [`rare_iforest()`](https://vlyubchich.github.io/rarefun/reference/rare_iforest.md)
  for anomaly detection using Isolation Forest
- Added
  [`rare_dbscan()`](https://vlyubchich.github.io/rarefun/reference/rare_dbscan.md)
  for anomaly detection using DBSCAN clustering
- Added
  [`rare_residuals()`](https://vlyubchich.github.io/rarefun/reference/rare_residuals.md)
  for residual-based anomaly detection
- Added
  [`match_spatial_points()`](https://vlyubchich.github.io/rarefun/reference/match_spatial_points.md)
  for spatial point matching
- Added
  [`gof_qr()`](https://vlyubchich.github.io/rarefun/reference/gof_qr.md)
  for goodness-of-fit tests in quantile regression
- Added [`mcc()`](https://vlyubchich.github.io/rarefun/reference/mcc.md)
  for Matthews Correlation Coefficient calculation
- Added
  [`partial_qrf()`](https://vlyubchich.github.io/rarefun/reference/partial_qrf.md)
  for partial quantile random forest analysis
- Added
  [`kneedle()`](https://vlyubchich.github.io/rarefun/reference/kneedle.md)
  for knee point detection in curves
