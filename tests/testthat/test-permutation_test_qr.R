permutation_test_fixture <- function(data, group_col = NULL, MC = 19, seed = 12,
                                     observed_predictions = NULL, predict_fn = NULL) {
  fit_fn <- function(data) list(first_response = data$y[1])
  if (is.null(predict_fn)) {
    predict_fn <- function(model, data, tau) {
      prediction_values <- lapply(tau, function(tau_i) {
        rep(model$first_response + tau_i / 4, nrow(data))
      })
      matrix(unlist(prediction_values), nrow = nrow(data), ncol = length(tau))
    }
  }
  model <- fit_fn(data)
  permutation_test_qr(
    data = data,
    model = model,
    response_col = "y",
    tau = c(0.25, 0.75),
    fit_fn = fit_fn,
    predict_fn = predict_fn,
    group_col = group_col,
    observed_predictions = observed_predictions,
    MC = MC,
    seed = seed
  )
}

test_that("permutation_test_qr returns both statistics with directional p-values", {
  data <- data.frame(y = c(1, 3, 2, 7, 5, 8))
  result <- permutation_test_fixture(data)

  expect_named(result, c(
    "observed_R1", "permutation_R1", "p_value_R1",
    "observed_pinball_loss", "permutation_pinball_loss",
    "p_value_pinball_loss", "tau", "MC", "group_col"
  ))
  expect_equal(names(result$observed_R1), c("quantile= 0.25", "quantile= 0.75"))
  expect_equal(colnames(result$permutation_R1), c("quantile= 0.25", "quantile= 0.75"))
  expect_equal(dim(result$permutation_R1), c(19L, 2L))
  expect_equal(dim(result$permutation_pinball_loss), c(19L, 2L))
  expect_true(all(result$p_value_R1 >= 0 & result$p_value_R1 <= 1))
  expect_true(all(result$p_value_pinball_loss >= 0 & result$p_value_pinball_loss <= 1))
  expect_equal(unname(result$p_value_R1), vapply(seq_along(result$tau), function(i) {
    (1 + sum(result$permutation_R1[, i] >= result$observed_R1[i])) / (result$MC + 1)
  }, numeric(1)))
  expect_equal(unname(result$p_value_pinball_loss), vapply(seq_along(result$tau), function(i) {
    (1 + sum(result$permutation_pinball_loss[, i] <= result$observed_pinball_loss[i])) /
      (result$MC + 1)
  }, numeric(1)))
})

test_that("permutation_test_qr supports optional within-group permutations", {
  data <- data.frame(
    y = c(1, 3, 2, 7, 5, 8),
    group = rep(c("a", "b", "c"), each = 2)
  )
  permuted_responses <- list()
  fit_fn <- function(data) {
    permuted_responses[[length(permuted_responses) + 1L]] <<- data$y
    list(first_response = data$y[1])
  }
  predict_fn <- function(model, data, tau) {
    matrix(model$first_response, nrow = nrow(data), ncol = length(tau))
  }

  permutation_test_qr(
    data = data,
    model = fit_fn(data),
    response_col = "y",
    tau = 0.5,
    fit_fn = fit_fn,
    predict_fn = predict_fn,
    group_col = "group",
    MC = 10,
    seed = 123
  )

  expect_length(permuted_responses, 11L)
  expect_true(all(vapply(permuted_responses[-1], function(response) {
    all(vapply(split(seq_along(response), data$group), function(row_indices) {
      identical(sort(response[row_indices]), sort(data$y[row_indices]))
    }, logical(1)))
  }, logical(1))))
  data$unique <- seq_len(nrow(data))
  expect_error(
    permutation_test_fixture(data, group_col = "unique"),
    "permutation group must contain"
  )
})

test_that("permutation_test_qr restores RNG state when a seed is supplied", {
  data <- data.frame(y = c(1, 3, 2, 7, 5, 8))
  set.seed(999)
  old_seed <- .Random.seed

  permutation_test_fixture(data, MC = 5, seed = 123)

  expect_identical(.Random.seed, old_seed)
})

test_that("permutation_test_qr accepts observed predictions without an observed model", {
  data <- data.frame(y = c(1, 3, 2, 7, 5, 8))
  calls <- 0L
  predict_fn <- function(model, data, tau) {
    calls <<- calls + 1L
    matrix(model$first_response, nrow = nrow(data), ncol = length(tau))
  }
  fit_fn <- function(data) list(first_response = data$y[1])
  predictions <- matrix(2, nrow = nrow(data), ncol = 1L)

  result <- permutation_test_qr(
    data = data,
    response_col = "y",
    tau = 0.5,
    fit_fn = fit_fn,
    predict_fn = predict_fn,
    observed_predictions = predictions,
    MC = 4,
    seed = 2
  )

  expect_equal(calls, 4L)
  expect_length(result$observed_R1, 1L)
})

test_that("permutation_test_qr validates inputs and prediction dimensions", {
  data <- data.frame(y = c(1, 3, 2, 7))
  fit_fn <- function(data) 1
  predict_fn <- function(model, data, tau) {
    rep(1, nrow(data) - 1L)
  }

  expect_error(
    permutation_test_qr(data, 1, "missing", 0.5, fit_fn, predict_fn),
    "contain the response_col"
  )
  expect_error(
    permutation_test_qr(data, 1, "y", 1, fit_fn, predict_fn),
    "'tau' must contain unique finite values strictly between 0 and 1"
  )
  expect_error(
    permutation_test_qr(data, 1, "y", 0.5, fit_fn, predict_fn, MC = 0),
    "positive integer"
  )
  expect_error(
    permutation_test_qr(data, 1, "y", 0.5, fit_fn, predict_fn),
    "one row per data row"
  )
})
