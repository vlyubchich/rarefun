# rarefun 0.1.0

## Initial Release

* Initial release of the rarefun package
* Added `rare_iforest()` for anomaly detection using Isolation Forest
* Added `rare_dbscan()` for anomaly detection using DBSCAN clustering
* Added `rare_residuals()` for residual-based anomaly detection
* Added `match_spatial_points()` for spatial point matching
* Added `gof_qr()` for goodness-of-fit tests in quantile regression
* Added `mcc()` for Matthews Correlation Coefficient calculation
* Added `partial_qrf()` for partial quantile random forest analysis
* Added `kneedle()` for knee point detection in curves

## Development

* Added `pinball_loss()` as the shared quantile-loss calculation used by `gof_qr()`.
* Added `permutation_test_qr()` for permutation-based inference on `R1` and pinball loss.
* `partial_qrf()` now also accepts linear quantile regressions from `quantreg::rq()`
  (classes `rq` and `rqs`), and the `Quantile` column is now a factor ordered by
  probability, as documented.
* Reorganized the vignettes: a short "Getting started" overview and three topic
  vignettes ("Rare events: identification, visualization, and testing",
  "Interpreting quantile regression models with partial dependence", and
  "Goodness of fit for quantile regression") with fisheries examples from `FSAdata`.
  Vignettes are now built with the package.
