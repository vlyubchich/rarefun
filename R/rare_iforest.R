#' Detect Rare Events Using Isolation Forest
#'
#' This function applies an isolation forest algorithm \insertCite{Liu_etal_2008}{rarefun}
#' in a dataset using the \code{isotree} package. It fits a model, computes anomaly scores,
#' and classifies observations based on a specified threshold.
#'
#' @param x A numeric matrix or data frame with no missing values (unless
#'   \code{missing_action} is set to handle them). Rows are observations, and columns are features.
#' @param ndim Integer, number of dimensions to split at each node (default: 1).
#'   Higher values may improve detection for multivariate anomalies.
#' @param ntrees Integer, number of trees in the forest (default: 500).
#'   More trees generally improve stability but increase computation time.
#' @param missing_action Character, how to handle missing values: 'fail', 'impute', or 'auto' (default: 'fail').
#' @param scoring_metric Character, scoring method for anomalies: 'depth', 'adj_depth', or 'density' (default: 'adj_depth').
#' @param penalize_range Logical, whether to penalize features with smaller ranges (default: TRUE).
#' @param nthreads Integer, number of threads used by \code{isotree}
#'   (default: \code{getOption("rarefun.nthreads", 1L)}). Set, for example,
#'   \code{options(rarefun.nthreads = 4)} to use more threads by default; this
#'   option is also used by \code{\link{rare_residuals}}.
#' @param threshold Numeric, anomaly score threshold for classifying rare events (default: 0.5).
#'   Scores above this value are classified as anomalies. Higher values are more conservative.
#' @param sample_size Integer or fraction, number or proportion of rows to sample for training (default: NULL, uses all rows).
#'   If <= 1, interpreted as a fraction; otherwise as an absolute count.
#' @param ... Additional arguments passed to \code{isotree::isolation.forest}.
#'   If \code{seed} is not supplied here, it is drawn from R's random-number
#'   generator, so \code{set.seed()} makes the results reproducible.
#' @return A list containing:
#'   \itemize{
#'     \item \code{scores}: Numeric vector of anomaly scores for each observation.
#'     \item \code{is_anomaly}: Logical vector indicating whether each observation is an anomaly (score > threshold).
#'     \item \code{model}: The fitted \code{isotree} isolation forest model.
#'   }
#' @examples
#' \donttest{
#' set.seed(123)
#' data <- matrix(rnorm(1000), nrow = 500)
#' data[1:5, ] <- data[1:5, ] + 10  # Add some outliers
#' result <- rare_iforest(data, ntrees = 100, threshold = 0.7)
#' table(result$is_anomaly)
#' plot(data, col = ifelse(result$is_anomaly, "red", "blue"), pch = 19)
#'
#' result <- rare_iforest(iris[, 1:4], threshold = 0.5)
#' table(result$is_anomaly)
#'
#' result <- rare_iforest(swiss, threshold = 0.5)
#' table(result$is_anomaly)
#' }
#' @references
#' \insertAllCited{}
#'
#' @family anomaly detection
#' @seealso \code{\link{rare_dbscan}}, \code{\link{rare_residuals}}
#' @importFrom isotree isolation.forest predict.isolation_forest
#' @export
#'
rare_iforest <- function(x,
                         ndim = 1,
                         ntrees = 500,
                         missing_action = "fail",
                         scoring_metric = "adj_depth",
                         penalize_range = TRUE,
                         nthreads = getOption("rarefun.nthreads", 1L),
                         threshold = 0.5,
                         sample_size = NULL,
                         ...) {
    # Input validation
    if (!is.matrix(x) && !is.data.frame(x)) {
        stop("`x` must be a matrix or data frame.")
    }
    if (missing_action == "fail" && any(is.na(x))) {
        stop("`x` contains missing values, and `missing_action` is set to 'fail'.")
    }
    .check_prob(threshold, "threshold")
    nthreads <- .check_count(nthreads, "nthreads")
    extra_args <- list(...)
    if (is.null(extra_args$seed)) {
        extra_args$seed <- sample.int(.Machine$integer.max, 1L)
    }

    # Handle sample_size for subsampling
    if (!is.null(sample_size)) {
        if (sample_size <= 1) {
            sample_size <- round(sample_size * nrow(x))
        }
        if (sample_size < 1 || sample_size > nrow(x)) {
            stop("`sample_size` must be a positive integer or fraction between 0 and 1.")
        }
        sample_idx <- sample(seq_len(nrow(x)), size = sample_size)
        x_sample <- x[sample_idx, , drop = FALSE]
    } else {
        x_sample <- x
    }

    # Fit isolation forest model
    model <- do.call(isotree::isolation.forest, c(list(
        x_sample,
        ndim = ndim,
        ntrees = ntrees,
        missing_action = missing_action,
        scoring_metric = scoring_metric,
        penalize_range = penalize_range,
        nthreads = nthreads
    ), extra_args))

    # Predict anomaly scores
    scores <- predict(model, x)

    # Classify anomalies based on threshold
    is_anomaly <- scores > threshold

    # Return results
    return(list(
        scores = scores,
        is_anomaly = is_anomaly,
        model = model
    ))
}
