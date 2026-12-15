## Submission

This is a new submission (rarefun 0.2.0).

## Test environments

* local: Windows 11, R 4.6.0
* GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)
* win-builder: R-devel (to do: `devtools::check_win_devel()`)
* R-hub (to do: `rhub::rhub_check()`)

## R CMD check results

0 errors | 0 warnings | 0 notes (local `R CMD check --as-cran`)

* win-builder is expected to add the "New submission" note.

## Notes for CRAN

* Examples, tests, and vignettes use at most 2 cores: the default number of
  threads in `rare_iforest()` is 1 (option `rarefun.nthreads`), and the
  parallel test of `permutation_test_qr()` (2 workers) is skipped on CRAN.
* Suggested packages are used conditionally (`requireNamespace()` checks in
  code, examples, tests, and vignettes).
