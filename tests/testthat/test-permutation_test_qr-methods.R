lm_fit <- function(data) stats::lm(y ~ x, data = data)
lm_predict <- function(model, data, tau) {
  matrix(stats::predict(model, newdata = data), nrow = nrow(data), ncol = length(tau))
}
toy <- data.frame(x = 1:20, y = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8, 9, 7, 9, 3, 2, 3, 8, 4) + 1:20)

test_that("permutation_test_qr fits the model when model and predictions are NULL", {
  res_auto <- permutation_test_qr(toy, response_col = "y", tau = c(0.25, 0.75),
                                  fit_fn = lm_fit, predict_fn = lm_predict,
                                  MC = 19, seed = 1)
  res_model <- permutation_test_qr(toy, model = lm_fit(toy), response_col = "y",
                                   tau = c(0.25, 0.75), fit_fn = lm_fit,
                                   predict_fn = lm_predict, MC = 19, seed = 1)
  expect_s3_class(res_auto, "permutation_test_qr")
  expect_identical(unclass(res_auto), unclass(res_model))
})

test_that("R1 and pinball-loss p-values coincide under permutation", {
  res <- permutation_test_qr(toy, response_col = "y", tau = c(0.25, 0.5, 0.75),
                             fit_fn = lm_fit, predict_fn = lm_predict,
                             MC = 49, seed = 2)
  expect_equal(res$p_value_R1, res$p_value_pinball_loss)
})

test_that("print, summary, and plot methods work", {
  res <- permutation_test_qr(toy, response_col = "y", tau = c(0.25, 0.75),
                             fit_fn = lm_fit, predict_fn = lm_predict,
                             MC = 19, seed = 1)
  s <- summary(res)
  expect_s3_class(s, "data.frame")
  expect_named(s, c("tau", "observed_R1", "p_value_R1",
                    "observed_pinball_loss", "p_value_pinball_loss"))
  expect_equal(s$tau, c(0.25, 0.75))
  expect_equal(s$p_value_R1, unname(res$p_value_R1))

  out <- capture.output(print(res))
  expect_true(any(grepl("Permutations: 19 \\(global\\)", out)))
  expect_false(any(grepl("permutation_R1", out)))

  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  expect_invisible(plot(res))
  expect_invisible(plot(res, which = "pinball_loss"))
  expect_error(plot(res, which = "other"))
})

test_that("results are reproducible and leave the RNG kind unchanged", {
  # Randomness inside fit_fn uses the per-permutation streams
  noisy_fit <- function(data) {
    stats::lm(y ~ x, data = data[sample(nrow(data), nrow(data) - 2), ])
  }
  old_kind <- RNGkind()
  r1 <- permutation_test_qr(toy, response_col = "y", tau = 0.5, fit_fn = noisy_fit,
                            predict_fn = lm_predict, MC = 9, seed = 5)
  r2 <- permutation_test_qr(toy, response_col = "y", tau = 0.5, fit_fn = noisy_fit,
                            predict_fn = lm_predict, MC = 9, seed = 5)
  expect_identical(unclass(r1), unclass(r2))
  expect_identical(RNGkind(), old_kind)
})

test_that("parallel evaluation with future.apply matches sequential results", {
  skip_if_not_installed("future.apply")
  skip_if_not_installed("future")
  skip_on_cran()
  noisy_fit <- function(data) {
    stats::lm(y ~ x, data = data[sample(nrow(data), nrow(data) - 2), ])
  }
  r_seq <- permutation_test_qr(toy, response_col = "y", tau = c(0.25, 0.75),
                               fit_fn = noisy_fit, predict_fn = lm_predict,
                               MC = 9, seed = 3)
  old_plan <- future::plan("multisession", workers = 2)
  on.exit(future::plan(old_plan), add = TRUE)
  r_par <- permutation_test_qr(toy, response_col = "y", tau = c(0.25, 0.75),
                               fit_fn = noisy_fit, predict_fn = lm_predict,
                               MC = 9, seed = 3, parallel = TRUE)
  expect_identical(unclass(r_seq), unclass(r_par))
})

test_that("permutation_test_qr validates the parallel and seed arguments", {
  expect_error(
    permutation_test_qr(toy, response_col = "y", tau = 0.5, fit_fn = lm_fit,
                        predict_fn = lm_predict, MC = 5, parallel = NA),
    "'parallel' must be TRUE or FALSE"
  )
  expect_error(
    permutation_test_qr(toy, response_col = "y", tau = 0.5, fit_fn = lm_fit,
                        predict_fn = lm_predict, MC = 5, seed = -1),
    "'seed' must be NULL or a non-negative integer"
  )
})
