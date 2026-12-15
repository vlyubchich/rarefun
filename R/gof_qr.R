# Internal unchecked math kernels shared across gof_qr(), pinball_loss(), and
# permutation_test_qr(). Callers are responsible for validating inputs.

# Calculate the mean check loss for arbitrary model predictions
.pinball_loss_core <- function(obs, pred, tau, na.rm = FALSE) {
    u <- obs - pred
    if (is.matrix(u)) {
        tau_vec <- rep(tau, each = nrow(u))
        colMeans(u * (tau_vec - (u < 0)), na.rm = na.rm)
    } else {
        mean(u * (tau - (u < 0)), na.rm = na.rm)
    }
}

# Calculate the mean check loss for a baseline model that predicts the observed quantile
# (denominator for R1 in Eq. 10 of Haupt et al. 2011). The type 1 sample quantile
# (inverse of the empirical distribution function) minimizes the check loss among
# constant predictions, so the baseline is the best constant model.
.baseline_pinball_loss <- function(obs, tau) {
    q_obs <- stats::quantile(obs, probs = tau, names = FALSE, type = 1)
    pred0 <- matrix(
        q_obs,
        nrow = length(obs),
        ncol = length(tau),
        byrow = TRUE
    )
    .pinball_loss_core(obs, pred0, tau)
}

# Calculate the goodness-of-fit measures for quantile regression
.gof_qr_core <- function(obs, pred, tau, baseline_loss = NULL) {
    atwe <- .pinball_loss_core(obs, pred, tau)
    if (is.null(baseline_loss)) {
        baseline_loss <- .baseline_pinball_loss(obs, tau)
    }
    r1 <- 1 - atwe / baseline_loss
    rbind(R1 = r1, ATWE = atwe)
}


#' Goodness-of-fit Measures for Quantile Regression
#'
#' Calculate goodness-of-fit measures for quantile regression as given in
#' \insertCite{Haupt_etal_2011;textual}{rarefun}. Specifically, for a given quantile \eqn{v}, let
#' \eqn{p_v(u) = (v - I_{u<0})u}, where \eqn{I} is an indicator function with
#' outputs \eqn{\{0,1\}}; and let \eqn{y_i} be the observed values,
#' \eqn{\hat{y}_i(v)} fitted values for the sample of size \eqn{n} (\eqn{i = 1,\dots,n}),
#' and \eqn{y_v} be the observed \eqn{v}-quantile (the type 1 sample quantile, see
#' \code{\link[stats]{quantile}}, which minimizes \eqn{\sum_i p_v(y_i - c)} over constants
#' \eqn{c}). Then, \eqn{R^1}--an analogue of
#' \eqn{R^2}--is defined as
#' \deqn{R^1(v) = 1 - \frac{\sum_{i=1}^n p_v(y_i - \hat{y}_i(v))}{\sum_{i=1}^n p_v(y_i - y_v)},}{R^1(v) = 1 - sum(p_v(y_i - y_hat_i(v))) / sum(p_v(y_i - y_v)),}
#' and average \eqn{v}-weighted absolute error (ATWE) is
#' \deqn{ATWE(v) = n^{-1}\sum_{i=1}^n p_v(y_i - \hat{y}_i(v)).}{ATWE(v) = mean(p_v(y_i - y_hat_i(v))).}
#' Higher \eqn{R^1} and lower ATWE are preferred.
#' ATWE is the mean pinball (check) loss, the same quantity returned by
#' \code{\link{pinball_loss}} and reported as \code{pinball_loss} by
#' \code{\link{permutation_test_qr}}.
#'
#' @param obs A numeric vector or a column matrix of observed values.
#' @param pred A numeric vector or a matrix of predicted quantiles. Columns
#'   represent different quantiles.
#' @param tau Numeric vector of quantile probabilities strictly between 0 and 1
#'   for which the predictions were made (default: NULL). If \code{pred} is a
#'   vector, \code{length(tau)} must be 1; if \code{pred} is a matrix,
#'   \code{length(tau)} must be \code{ncol(pred)}. If NULL, the probabilities
#'   are guessed from \code{colnames(pred)} assuming \code{pred} are predictions
#'   from \code{\link[ranger]{ranger}} or \code{\link[quantreg]{rq}}.
#'
#' @return A matrix with rows for \code{R1} and \code{ATWE}, with one column per
#'   quantile (matching the number of columns in \code{pred}).
#'
#' @details
#' This function computes two goodness-of-fit measures for quantile regression models.
#' \code{R1} is analogous to the coefficient of determination (\eqn{R^2}) used in
#' ordinary least squares regression, while \code{ATWE} measures the average prediction
#' error weighted by the quantile. Both measures are computed using the check function
#' \eqn{p_v(u)} which asymmetrically penalizes over- and under-prediction based on the
#' target quantile \eqn{v}.
#'
#' Because the baseline is the best constant prediction for the evaluated data,
#' in-sample \eqn{R^1} is non-negative for models fitted by minimizing the check
#' loss with an intercept (such as \code{\link[quantreg]{rq}});
#' out of sample (e.g., on a test set), \eqn{R^1} can be negative when the model
#' predicts worse than the test-set quantile.
#'
#' @family quantile regression
#' @seealso \code{\link{partial_qrf}} for partial dependence with quantile random forests,
#'   \code{\link{pinball_loss}} for the loss function used by \code{ATWE}, and
#'   \code{\link{permutation_test_qr}} for permutation tests of the goodness-of-fit measures
#'   in quantile regression.
#'
#' @references
#' \insertAllCited{}
#'
#' @keywords goodness-of-fit quantile
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("ranger", quietly = TRUE) &&
#'     requireNamespace("quantreg", quietly = TRUE)) {
#' # Example: Quantile regression goodness-of-fit on swiss data
#' # Select 30% of data for testing
#' n <- nrow(swiss)
#' testindex <- sample(1:n, 0.3 * n, replace = FALSE)
#' # Desired quantile probabilities
#' qs <- c(0.025, 0.5, 0.975)
#'
#' # Example 1: Quantile random forest
#' # Fit a model on the training set
#' qrf <- ranger::ranger(Examination ~ ., data = swiss[-testindex, ], quantreg = TRUE)
#' # Predict on the testing set
#' pred_qrf <- predict(qrf, swiss[testindex, ], type = "quantiles", quantiles = qs)$predictions
#' # Get goodness-of-fit summary on the testing set
#' gof_qr(swiss[testindex, "Examination"], pred_qrf)
#'
#' # Example 2: Quantile regression
#' # Fit a model on the training set
#' qrm <- quantreg::rq(Examination ~ ., data = swiss[-testindex, ], tau = qs)
#' # Predict on the testing set
#' pred_qrm <- predict(qrm, newdata = swiss[testindex, ])
#' # Get goodness-of-fit summary on the testing set
#' gof_qr(swiss[testindex, "Examination"], pred_qrm)
#' }
#' }
gof_qr <- function(obs, pred, tau = NULL) {
    if (is.matrix(obs)) {
        if (ncol(obs) != 1L) {
            stop("'obs' must be a numeric vector or a single-column matrix.")
        }
        obs <- as.numeric(obs)
    }
    if (!is.numeric(obs) || length(obs) == 0L || any(!is.finite(obs))) {
        stop("'obs' must be a non-empty numeric vector or single-column matrix of finite values.")
    }

    if (is.null(dim(pred))) {
        pred <- matrix(pred, ncol = 1L)
    } else {
        pred <- as.matrix(pred)
    }
    if (!is.numeric(pred)) {
        stop("'pred' must be a numeric vector or matrix.")
    }
    if (length(obs) != nrow(pred)) {
        stop("Length of 'obs' must match the number of rows in 'pred'.")
    }

    if (is.null(tau)) {
        cn <- colnames(pred)
        if (is.null(cn)) {
            stop("'tau' is NULL and 'pred' has no column names to infer probabilities from.")
        }
        parts <- strsplit(cn, "[= ]+")
        tau <- suppressWarnings(
            vapply(parts, function(x) as.numeric(x[length(x)]), numeric(1))
        )
        if (anyNA(tau)) {
            stop("Could not parse numeric probabilities from colnames(pred). Supply 'tau' explicitly.")
        }
    }

    if (!is.numeric(tau) || length(tau) != ncol(pred)) {
        stop("Number of columns in 'pred' must match length(tau). Try setting 'tau = NULL'.")
    }
    .check_tau(tau)

    # R1 (Eq. 10) and ATWE (Eq. 11) in Haupt et al. (2011)
    out <- .gof_qr_core(obs, pred, tau)
    colnames(out) <- .quantile_names(tau)
    return(out)
}