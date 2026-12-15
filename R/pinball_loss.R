#' Pinball Loss for Quantile Predictions
#'
#' Calculate the mean pinball (check) loss for predictions at a quantile level.
#' For residuals \eqn{u = obs - pred}, the loss is \eqn{\tau u}
#' when \eqn{u \geq 0} and \eqn{(\tau - 1)u} otherwise.
#' This is the average \eqn{\tau}-weighted error (ATWE) of Eq. 11, calculated
#' using the check function defined in Eq. 2 of
#' \insertCite{Haupt_etal_2011;textual}{rarefun}.
#'
#' @param obs Numeric vector of observed values.
#' @param pred Numeric scalar or vector of predictions. A scalar is
#'   recycled; otherwise it must have the same length as \code{obs}.
#' @param tau A single quantile probability between 0 and 1, inclusive.
#' @param na.rm Remove missing residuals before calculating the mean? Defaults
#'   to \code{FALSE}.
#'
#' @return A numeric scalar containing the mean pinball loss.
#'
#' @details
#' The mean pinball loss is the ATWE row of \code{\link{gof_qr}} and the
#' \code{pinball_loss} statistic of \code{\link{permutation_test_qr}}. Unlike
#' those functions, \code{pinball_loss} accepts \code{tau = 0} and \code{tau = 1}.
#'
#' @family quantile regression
#' @seealso \code{\link{gof_qr}} for quantile-regression goodness-of-fit measures,
#'   and \code{\link{permutation_test_qr}} for permutation tests of the
#'   goodness-of-fit measures in quantile regression.
#'
#' @references
#' \insertAllCited{}
#'
#' @keywords goodness-of-fit quantile
#'
#' @export
#'
#' @examples
#' pinball_loss(obs = c(1, 2, 3), pred = 2.2, tau = 0.5)
pinball_loss <- function(obs, pred, tau, na.rm = FALSE) {
    if (!is.numeric(obs) || !is.numeric(pred)) {
        stop("'obs' and 'pred' must be numeric.")
    }
    if (length(obs) == 0L ||
        !(length(pred) == 1L || length(obs) == length(pred))) {
        stop("'pred' must be scalar or have the same non-zero length as 'obs'.")
    }
    .check_tau(tau, open = FALSE, single = TRUE)
    .check_flag(na.rm, "na.rm")

    .pinball_loss_core(
        obs = as.numeric(obs),
        pred = as.numeric(pred),
        tau = tau,
        na.rm = na.rm
    )
}