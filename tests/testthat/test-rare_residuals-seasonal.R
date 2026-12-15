make_daily <- function(years = 4, start = "2001-01-01") {
  dates <- seq(as.Date(start), by = "day", length.out = 365 * years)
  set.seed(11)
  value <- 10 + 8 * sin(2 * pi * seq_along(dates) / 365) + rnorm(length(dates))
  data.frame(time = dates, value = value)
}

test_that("seasonal Date input uses the climatology period for Fourier residuals", {
  x <- make_daily()
  res <- rare_residuals(x, seasonal = TRUE, period = 365,
                        climatology_period = c("2001-01-01", "2002-12-31"),
                        method = "iforest", iforest_args = list(ntrees = 20))
  expect_equal(res$params$period, 365)
  expect_equal(res$params$climatology_period, c("2001-01-01", "2002-12-31"))
  expect_false(anyNA(res$data$residual_fourier))
  # Fourier residuals are centered within the climatology period
  in_clim <- res$data$time <= as.Date("2002-12-31")
  expect_lt(abs(mean(res$data$residual_fourier[in_clim])), 0.2)
})

test_that("default climatology period is the full range for short series", {
  x <- make_daily(years = 3)
  res <- rare_residuals(x, seasonal = TRUE, period = 365, method = "dbscan")
  expect_equal(res$params$climatology_period,
               c(as.character(min(x$time)), as.character(max(x$time))))
  expect_true("is_anomaly_dbscan" %in% names(res$data))
})

test_that("a climatology period without data falls back to the full series", {
  x <- make_daily(years = 3)
  expect_warning(
    rare_residuals(x, seasonal = TRUE, period = 365,
                   climatology_period = c("1950-01-01", "1960-12-31"),
                   method = "iforest", iforest_args = list(ntrees = 20)),
    "No data found in specified climatology_period"
  )
})

test_that("the period is estimated by spectral analysis when missing", {
  set.seed(3)
  y <- sin(2 * pi * (1:240) / 12) + rnorm(240, sd = 0.2)
  expect_message(
    res <- rare_residuals(y, seasonal = TRUE, method = "iforest",
                          iforest_args = list(ntrees = 20)),
    "Estimated as"
  )
  expect_equal(round(res$params$period), 12)
})

test_that("partial stl_args and loess_args are completed with defaults", {
  res_stl <- rare_residuals(AirPassengers, stl_args = list(robust = FALSE),
                            method = "iforest", iforest_args = list(ntrees = 20))
  expect_equal(res_stl$params$period, 12)

  res_loess <- rare_residuals(as.numeric(Nile), loess_args = list(span = 0.3),
                              method = "iforest", iforest_args = list(ntrees = 20))
  expect_true(all(is.na(res_loess$data$residual_fourier)))
})

test_that("rare_residuals validates its inputs", {
  expect_error(rare_residuals(data.frame(a = 1:3)), "must contain `time` and `value`")
  expect_error(rare_residuals(data.frame(time = 1:3, value = letters[1:3])), "must be numeric")
  expect_error(rare_residuals(data.frame(time = letters[1:3], value = 1:3)),
               "must be numeric or Date")
  expect_error(rare_residuals(list(1, 2)), "must be a numeric vector")
  expect_error(rare_residuals(1:20 + 0, seasonal = "yes"), "must be logical")
  expect_error(rare_residuals(1:20 + 0, seasonal = TRUE, period = -1), "positive")
  expect_error(rare_residuals(1:20 + 0, fourier_terms = 0), "positive integer")
})
