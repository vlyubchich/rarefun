skip_if_not_installed("pdp")

test_that("partial_qrf works with ranger quantile forests", {
  skip_if_not_installed("ranger")
  set.seed(1)
  qrf <- ranger::ranger(Examination ~ Agriculture + Catholic, data = swiss,
                        quantreg = TRUE, num.trees = 20)

  out <- partial_qrf(qrf, pred.var = "Agriculture", Q = c(0.9, 0.1, 0.5),
                     grid.resolution = 4)
  expect_named(out, c("Agriculture", "Examination", "Quantile"))
  expect_equal(nrow(out), 12L)
  expect_s3_class(out$Quantile, "factor")
  expect_identical(levels(out$Quantile), c("q0_1", "q0_5", "q0_9"))

  out1 <- partial_qrf(qrf, pred.var = "Agriculture", Q = 0.5, grid.resolution = 4)
  expect_named(out1, c("Agriculture", "Examination"))
  expect_equal(out1$Examination, out$Examination[out$Quantile == "q0_5"])
})

test_that("partial_qrf rejects ranger forests without quantile regression", {
  skip_if_not_installed("ranger")
  rf <- ranger::ranger(Examination ~ Agriculture, data = swiss, num.trees = 5)
  expect_error(partial_qrf(rf, "Agriculture"), "quantreg = TRUE")
})

test_that("partial_qrf works with rq and rqs models", {
  skip_if_not_installed("quantreg")
  taus <- c(0.25, 0.5, 0.75)
  qrm <- quantreg::rq(Examination ~ Agriculture + Catholic, data = swiss, tau = taus)

  # Q defaults to the fitted tau
  out <- partial_qrf(qrm, pred.var = "Agriculture", train = swiss, grid.resolution = 3)
  expect_named(out, c("Agriculture", "Examination", "Quantile"))
  expect_identical(levels(out$Quantile), c("q0_25", "q0_5", "q0_75"))

  # Linear model: partial dependence equals the average prediction at each grid value
  grid_values <- unique(out$Agriculture)
  expected <- vapply(grid_values, function(v) {
    newdata <- swiss
    newdata$Agriculture <- v
    mean(predict(qrm, newdata = newdata)[, 2])
  }, numeric(1))
  expect_equal(out$Examination[out$Quantile == "q0_5"], expected)

  # A subset of the fitted tau
  out_sub <- partial_qrf(qrm, pred.var = "Agriculture", Q = 0.75, train = swiss,
                         grid.resolution = 3)
  expect_named(out_sub, c("Agriculture", "Examination"))
  expect_equal(out_sub$Examination, out$Examination[out$Quantile == "q0_75"])

  # Single-tau rq model
  qrm1 <- quantreg::rq(Examination ~ Agriculture + Catholic, data = swiss, tau = 0.5)
  out1 <- partial_qrf(qrm1, pred.var = "Agriculture", train = swiss, grid.resolution = 3)
  expect_named(out1, c("Agriculture", "Examination"))
  expect_equal(out1$Examination, out$Examination[out$Quantile == "q0_5"])
})

test_that("partial_qrf validates Q for rq models and the model class", {
  skip_if_not_installed("quantreg")
  qrm <- quantreg::rq(Examination ~ Agriculture, data = swiss, tau = c(0.25, 0.75))
  expect_error(
    partial_qrf(qrm, pred.var = "Agriculture", Q = 0.5, train = swiss),
    "subset of the fitted tau"
  )
  expect_error(
    partial_qrf(lm(Examination ~ Agriculture, data = swiss), "Agriculture"),
    "must be a 'ranger'"
  )
})
