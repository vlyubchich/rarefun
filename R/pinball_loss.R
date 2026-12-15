#' Pinball Loss for Quantile Predictions
#'
#' Calculate the mean pinball (check) loss for predictions at a quantile.
#' For residuals \eqn{x = actual - predicted}, the loss is \eqn{\tau x}
#' when \eqn{x \geq 0} and \eqn{(\tau - 1)x} otherwise.
#' This is the average \eqn{\tau}-weighted error (ATWE) of Eq. 11, calculated
#' using the check function defined in Eq. 2 of
#' \insertCite{Haupt_etal_2011;textual}{rarefun}.
#'
#' @param actual Numeric vector of observed values.
#' @param predicted Numeric scalar or vector of predictions. A scalar is
#'   recycled; otherwise it must have the same length as \code{actual}.
#' @param tau A single quantile between 0 and 1, inclusive.
#' @param na.rm Remove missing residuals before calculating the mean? Defaults
#'   to \code{FALSE}.
#'
#' @return A numeric scalar containing the mean pinball loss.
#'
#' @seealso \link{gof_qr} for quantile-regression goodness-of-fit measures.
#'
#' @references
#' \insertAllCited{}
#'
#' @keywords goodness-of-fit quantile
#'
#' @export
#'
#' @examples
#' pinball_loss(actual = c(1, 2, 3), predicted = 2.2, tau = 0.5)

pinball_loss <- function(actual, predicted, tau, na.rm = FALSE) {
    if (!is.numeric(actual) || !is.numeric(predicted)) {
        stop("'actual' and 'predicted' must be numeric.")
    }
    if (length(actual) == 0L ||
        !(length(predicted) == 1L || length(actual) == length(predicted))) {
        stop("'predicted' must be scalar or have the same non-zero length as 'actual'.")
    }
    if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) ||
        tau < 0 || tau > 1) {
        stop("'tau' must be a single finite value between 0 and 1.")
    }
    if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm)) {
        stop("'na.rm' must be TRUE or FALSE.")
    }

    residual <- actual - predicted
    mean((tau - (residual < 0)) * residual, na.rm = na.rm)
}
