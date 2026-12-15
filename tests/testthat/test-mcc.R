test_that("mcc computes expected confusion matrix and bootstrap summary", {
  skip_if_not_installed("boot")

  x <- c(1, 1, 1, 0, 0, 0, 1, 0)
  y <- c(1, 1, 0, 1, 0, 0, 1, 0)

  set.seed(123)
  # chisq.test() warns about small expected counts in this tiny example
  res <- suppressWarnings(
    mcc(x, y, positive_class = 1, bootstrap_reps = 200, confidence = 0.90)
  )

  expect_equal(unname(res$confusion_matrix), matrix(c(3, 1, 1, 3), nrow = 2, byrow = TRUE))
  expect_equal(res$mcc, (3 * 3 - 1 * 1) / sqrt(4 * 4 * 4 * 4))
  expect_true(is.numeric(res$mcc_bootstrap_pv))
  expect_true(is.finite(res$mcc_bootstrap_pv))
  expect_length(res$mcc_bootstrap_ci, 2)
  expect_true(all(is.finite(res$mcc_bootstrap_ci)))
})

test_that("mcc returns a classed list with a compact print method", {
  x <- c(1, 1, 1, 0, 0, 0, 1, 0)
  y <- c(1, 1, 0, 1, 0, 0, 1, 0)
  set.seed(1)
  res <- suppressWarnings(mcc(x, y, positive_class = 1, bootstrap_reps = 99))
  expect_s3_class(res, "rarefun_mcc")
  out <- capture.output(print(res))
  expect_true(any(grepl("Matthews correlation coefficient", out)))
  expect_true(any(grepl("MCC: 0.5", out)))
  expect_true(any(grepl("Bootstrap p-value", out)))

  res0 <- suppressWarnings(mcc(x, y, positive_class = 1, bootstrap_reps = 0))
  expect_false(any(grepl("Bootstrap", capture.output(print(res0)))))
})

test_that("mcc handles degenerate inputs with warnings and NA results", {
  expect_warning(res1 <- mcc(rep(1, 5), rep(1, 5)), "Only one class")
  expect_true(is.na(res1$mcc))
  expect_s3_class(res1, "rarefun_mcc")

  expect_warning(res2 <- mcc(c(1, 1, 1, 1), c(1, 0, 1, 0), positive_class = 1),
                 "row or column with all zeros")
  expect_true(is.na(res2$mcc))
  expect_true(is.matrix(res2$confusion_matrix))
  expect_output(print(res2), "Confusion matrix")

  expect_warning(mcc(c(TRUE, FALSE, TRUE, FALSE), c(TRUE, TRUE, FALSE, FALSE),
                     bootstrap_reps = 0),
                 "Inferred positive class: TRUE")
  expect_warning(mcc(c("a", "b", "a", "b"), c("a", "b", "c", "b"),
                     positive_class = "a", bootstrap_reps = 0),
                 "more than two unique values")
  expect_error(suppressWarnings(mcc(c("a", "b", "c"), c("a", "b", "a"))), "must be binary")
})

test_that("mcc validates its arguments", {
  x <- c(1, 0, 1, 0)
  expect_error(mcc(x, x[-1]), "same length")
  expect_error(mcc(x, x, positive_class = 1, ts = NA), "'ts' must be TRUE or FALSE")
  expect_error(mcc(x, x, positive_class = 1, bootstrap_reps = -1), "'bootstrap_reps'")
  expect_error(mcc(x, x, positive_class = 1, confidence = 1), "'confidence'")
})

test_that("mcc supports time-series bootstrap with compact encoding", {
  skip_if_not_installed("boot")

  x <- rep(c(1, 1, 0, 0), 10)
  y <- c(x[-1], x[1])

  set.seed(321)
  res <- mcc(x, y, positive_class = 1, ts = TRUE, l = 4, bootstrap_reps = 50)

  expect_type(res, "list")
  expect_equal(dim(res$confusion_matrix), c(2, 2))
  expect_true(is.finite(res$mcc))
  expect_true(is.numeric(res$mcc_bootstrap_pv) || is.na(res$mcc_bootstrap_pv))
  expect_length(res$mcc_bootstrap_ci, 2)
})
