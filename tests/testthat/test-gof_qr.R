test_that("pinball_loss matches the check-loss formula", {
  actual <- c(2, 0, 4, 3)
  predicted <- c(1, 1, 5, 3)
  tau <- 0.25
  residual <- actual - predicted
  expected <- mean((tau - (residual < 0)) * residual)

  expect_equal(pinball_loss(actual, predicted, tau), expected)
  expect_equal(pinball_loss(actual, predicted, tau = 0), 0.5)
  expect_equal(pinball_loss(actual, predicted, tau = 1), 0.25)
})

test_that("pinball_loss handles missing values when requested", {
  actual <- c(1, NA, 3)
  predicted <- c(2, 2, 2)

  expect_true(is.na(pinball_loss(actual, predicted, tau = 0.5)))
  expect_equal(
    pinball_loss(actual, predicted, tau = 0.5, na.rm = TRUE),
    mean(c(0.5, 0.5))
  )
})

test_that("pinball_loss validates its inputs", {
  expect_error(pinball_loss(1:2, 1:3, tau = 0.5), "same non-zero length")
  expect_error(pinball_loss(1:2, 1:2, tau = c(0.25, 0.75)), "single finite value")
  expect_error(pinball_loss(1:2, 1:2, tau = NA_real_), "single finite value")
  expect_error(pinball_loss(1:2, 1:2, tau = 0.5, na.rm = NA), "na.rm")
})

test_that("gof_qr uses the shared loss and preserves its output shape", {
  obs <- c(1, 2, 4, 5, 7)
  pred <- cbind(c(1.2, 2.5, 3.8, 4.5, 6.8), c(0.5, 2, 4.5, 5.5, 7.5))
  quantiles <- c(0.25, 0.75)

  result <- gof_qr(obs, pred, quantiles)
  expected_atwe <- vapply(seq_along(quantiles), function(i) {
    pinball_loss(obs, pred[, i], quantiles[i])
  }, numeric(1))
  expected_r1 <- vapply(seq_along(quantiles), function(i) {
    baseline <- stats::quantile(obs, probs = quantiles[i], type = 1)
    prediction_residual <- obs - pred[, i]
    baseline_residual <- obs - baseline
    prediction_sum <- sum((quantiles[i] - (prediction_residual < 0)) * prediction_residual)
    baseline_sum <- sum((quantiles[i] - (baseline_residual < 0)) * baseline_residual)
    1 - prediction_sum / baseline_sum
  }, numeric(1))

  expect_equal(dim(result), c(2L, 2L))
  expect_identical(rownames(result), c("R1", "ATWE"))
  expect_identical(colnames(result), c("quantile= 0.25", "quantile= 0.75"))
  expect_equal(unname(result["ATWE", ]), expected_atwe)
  expect_equal(unname(result["R1", ]), expected_r1)
})

test_that("gof_qr baseline is the loss-minimizing (type 1) sample quantile", {
  obs <- c(1, 2, 3, 4, 10)
  tau <- 0.9
  # type 7 and type 1 quantiles differ here
  expect_false(isTRUE(all.equal(stats::quantile(obs, tau, names = FALSE),
                                stats::quantile(obs, tau, names = FALSE, type = 1))))

  constants <- seq(0, 12, by = 0.01)
  best_constant_loss <- min(sapply(constants, function(p) pinball_loss(obs, p, tau)))
  pred_constant <- rep(stats::quantile(obs, tau, names = FALSE, type = 1), length(obs))

  result <- gof_qr(obs, pred_constant, tau)
  expect_equal(unname(result["ATWE", 1]), best_constant_loss)
  expect_equal(unname(result["R1", 1]), 0)

  # Any constant prediction has R1 <= 0 in sample
  r1_other <- gof_qr(obs, rep(5, length(obs)), tau)["R1", 1]
  expect_lte(r1_other, 0)
})

test_that("gof_qr infers tau from column names when tau is NULL", {
  obs <- c(1, 2, 4, 5, 7)
  pred <- cbind(c(1.2, 2.5, 3.8, 4.5, 6.8), c(0.5, 2, 4.5, 5.5, 7.5))
  colnames(pred) <- c("quantile= 0.25", "quantile= 0.75")

  expect_equal(gof_qr(obs, pred), gof_qr(obs, pred, tau = c(0.25, 0.75)))

  colnames(pred) <- NULL
  expect_error(gof_qr(obs, pred), "no column names")
})

test_that("gof_qr validates obs, pred, and tau", {
  obs <- c(1, 2, 4)
  expect_error(gof_qr(c(1, NA, 3), c(1, 2, 3), 0.5), "finite values")
  expect_error(gof_qr(obs, c(1, 2), 0.5), "must match the number of rows")
  expect_error(gof_qr(obs, c(1, 2, 3), 1), "strictly between 0 and 1")
  expect_error(gof_qr(obs, cbind(1:3, 1:3), 0.5), "must match length")
})