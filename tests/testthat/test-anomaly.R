test_that("kneedle finds the knee of simple curves", {
  expect_equal(kneedle(1:10, c(1, 2, 3, 4, 10, 20, 30, 40, 50, 60)), c(x = 5, y = 10))

  v <- prcomp(mtcars, scale. = TRUE)$sdev^2
  knee <- kneedle(seq_along(v), v)
  expect_named(knee, c("x", "y"))
  expect_equal(unname(knee["x"]), 3)
})

test_that("kneedle validates inputs and returns named NA without a knee", {
  expect_error(kneedle(1:3, 1:2), "same length")
  expect_error(kneedle(1:3, c(1, NA, 3)), "must not contain")
  expect_error(kneedle(1:3, 1:3, sensitivity = 0), "positive")
  expect_warning(out <- kneedle(1:5, rep(2, 5)), "no variation")
  expect_identical(out, c(x = NA_real_, y = NA_real_))
})

test_that("internal peak finder matches the quantmod::findPeaks definition", {
  x <- c(1, 3, 2, 5, 5, 4, 6, 1)
  # positions where the sign of the slope decreases; as in quantmod::findPeaks(),
  # both ends of the plateau (indices 4 and 5) are returned
  expect_equal(rarefun:::.find_peaks(x), c(2L, 4L, 5L, 7L))
  expect_length(rarefun:::.find_peaks(1:10), 0L)
})

test_that("rare_iforest is reproducible with set.seed and flags planted outliers", {
  set.seed(1)
  x <- matrix(rnorm(400), ncol = 2)
  x[1:3, ] <- x[1:3, ] + 8

  set.seed(10)
  r1 <- rare_iforest(x, ntrees = 50)
  set.seed(10)
  r2 <- rare_iforest(x, ntrees = 50)
  expect_identical(r1$scores, r2$scores)
  expect_named(r1, c("scores", "is_anomaly", "model"))
  expect_true(all(r1$is_anomaly[1:3]))
  expect_true(all(r1$scores[1:3] > stats::median(r1$scores)))

  expect_error(rare_iforest(1:10), "matrix or data frame")
  expect_error(rare_iforest(x, threshold = 2), "'threshold'")
  expect_error(rare_iforest(x, nthreads = 0), "'nthreads'")
})

test_that("rare_dbscan labels isolated points as noise with high scores", {
  set.seed(1)
  x <- rbind(matrix(rnorm(200), ncol = 2), c(6, 6), c(-6, 5))
  r <- rare_dbscan(x)
  expect_named(r, c("scores", "is_anomaly", "cluster", "model"))
  expect_true(all(r$is_anomaly[101:102]))
  expect_true(all(r$scores >= 0 & r$scores <= 1))
  expect_true(all(r$scores[101:102] > 0.9))
  expect_identical(r$is_anomaly, r$cluster == 0)

  r_eps <- rare_dbscan(x, eps = 0.8, minPts = 5)
  expect_equal(r_eps$model$eps, 0.8)
  expect_error(rare_dbscan(x, eps = -1), "positive")
  x_na <- x
  x_na[1, 1] <- NA
  expect_error(rare_dbscan(x_na), "NA")
})

test_that("rare_residuals works for non-seasonal numeric vectors", {
  set.seed(2)
  y <- sin(seq(0, 6, length.out = 100)) + rnorm(100, sd = 0.1)
  y[50] <- y[50] + 2
  res <- rare_residuals(y, method = "iforest", iforest_args = list(ntrees = 50))
  expect_equal(nrow(res$data), 100L)
  expect_true(res$data$is_anomaly_iforest[50])
  expect_error(rare_residuals(c(1, NA, 3)), "NA")
})

test_that("rare_heatwaves detects events and prints a compact summary", {
  skip_if_not_installed("heatwaveR")
  hw <- rare_heatwaves(Annapolis, date_col = "date", value_col = "tmax",
                       climatology_period = c("1991-01-01", "2020-12-30"))
  expect_s3_class(hw, "rare_heatwaves")
  expect_named(hw, c("data", "events", "params"))
  expect_gt(nrow(hw$events), 0)
  expect_true(all(hw$events$duration >= 5))
  out <- capture.output(print(hw))
  expect_true(any(grepl("Heatwaves detected", out)))
  expect_true(any(grepl(paste0("Events: ", nrow(hw$events)), out)))

  cs <- rare_heatwaves(Annapolis, date_col = "date", value_col = "tmax",
                       climatology_period = c("1991-01-01", "2020-12-30"),
                       pctile = 10, cold_spells = TRUE)
  expect_true(any(grepl("Cold spells", capture.output(print(cs)))))
  expect_error(rare_heatwaves(Annapolis, date_col = "nope", value_col = "tmax"), "not found")
})
