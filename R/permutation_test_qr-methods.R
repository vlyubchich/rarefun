#' Methods for Permutation Tests of Quantile Regression
#'
#' Print, summarize, and plot the results of \code{\link{permutation_test_qr}}.
#'
#' @param x,object An object of class \code{"permutation_test_qr"}.
#' @param digits Number of significant digits to print.
#' @param which Statistic to plot: \code{"R1"} (default) or \code{"pinball_loss"}.
#' @param breaks Passed to \code{\link[graphics]{hist}}.
#' @param ... Further arguments passed to or from other methods. For
#'   \code{plot()}, passed to \code{\link[graphics]{hist}}.
#'
#' @return \code{print()} returns \code{x} invisibly. \code{summary()} returns a
#'   data frame with one row per quantile and columns \code{tau},
#'   \code{observed_R1}, \code{p_value_R1}, \code{observed_pinball_loss}, and
#'   \code{p_value_pinball_loss}. \code{plot()} draws one histogram of the
#'   permutation distribution per quantile, with a vertical line at the observed
#'   statistic, and returns \code{x} invisibly.
#'
#' @family quantile regression
#' @name permutation_test_qr-methods
#'
#' @examples
#' toy_data <- data.frame(y = c(1, 2, 4, 5, 7, 8), x = 1:6)
#' toy_fit <- function(data) stats::lm(y ~ x, data = data)
#' toy_predict <- function(model, data, tau) {
#'   matrix(predict(model, newdata = data), nrow = nrow(data), ncol = length(tau))
#' }
#' res <- permutation_test_qr(toy_data, response_col = "y", tau = c(0.25, 0.75),
#'                            fit_fn = toy_fit, predict_fn = toy_predict,
#'                            MC = 99, seed = 1)
#' res
#' summary(res)
#' plot(res)
NULL

#' @rdname permutation_test_qr-methods
#' @export
summary.permutation_test_qr <- function(object, ...) {
    data.frame(
        tau = object$tau,
        observed_R1 = unname(object$observed_R1),
        p_value_R1 = unname(object$p_value_R1),
        observed_pinball_loss = unname(object$observed_pinball_loss),
        p_value_pinball_loss = unname(object$p_value_pinball_loss)
    )
}

#' @rdname permutation_test_qr-methods
#' @export
print.permutation_test_qr <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
    cat("\nPermutation test for quantile regression goodness of fit\n\n")
    perm_type <- if (is.null(x$group_col)) {
        "global"
    } else {
        paste0("within groups of '", x$group_col, "'")
    }
    cat("Permutations: ", x$MC, " (", perm_type, ")\n", sep = "")
    cat("H1: R1 greater / pinball loss smaller than under random permutation\n\n")
    tab <- summary(x)
    print(format(tab, digits = digits), row.names = FALSE)
    cat("\nP-values are not adjusted for multiple quantiles.\n")
    invisible(x)
}

#' @rdname permutation_test_qr-methods
#' @importFrom graphics abline hist par
#' @export
plot.permutation_test_qr <- function(x, which = c("R1", "pinball_loss"),
                                     breaks = 30, ...) {
    which <- match.arg(which)
    perm <- if (which == "R1") x$permutation_R1 else x$permutation_pinball_loss
    obs <- if (which == "R1") x$observed_R1 else x$observed_pinball_loss
    pv <- if (which == "R1") x$p_value_R1 else x$p_value_pinball_loss
    xlab <- if (which == "R1") expression(R^1) else "Pinball loss (ATWE)"

    n_tau <- length(x$tau)
    old_par <- par(mfrow = c(1L, n_tau))
    on.exit(par(old_par), add = TRUE)
    for (j in seq_len(n_tau)) {
        xlim <- range(perm[, j], obs[j])
        hist(perm[, j], breaks = breaks, xlim = xlim, xlab = xlab, las = 1,
             main = paste0("tau = ", x$tau[j], "\np = ", format(pv[j], digits = 3)),
             ...)
        abline(v = obs[j], col = "red", lwd = 2)
    }
    invisible(x)
}
