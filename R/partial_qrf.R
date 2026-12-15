#' Partial Dependence for Quantile Regression and Quantile Random Forests
#'
#' Get a data frame for partial dependence plots from a quantile random forest
#' fitted with \code{\link[ranger]{ranger}} (\code{quantreg = TRUE}) or from a
#' linear quantile regression fitted with \code{\link[quantreg]{rq}}.
#' The plots can be obtained using plotting functions from other packages.
#'
#' @param object a fitted model: either a \code{\link[ranger]{ranger}} quantile
#'   random forest (class \code{"ranger"}, fitted with \code{quantreg = TRUE}) or a
#'   quantile regression from \code{\link[quantreg]{rq}} (class \code{"rq"} for a
#'   single \code{tau} or \code{"rqs"} for several).
#' @param pred.var character string giving the names of the predictor variables of
#'   interest (see \code{\link[pdp]{partial}}).
#' @param Q a numeric vector of probabilities for which the partial dependence is
#'   desired (default: \code{c(0.05, 0.5, 0.95)}). Values should be between 0 and 1.
#'   For \code{ranger} models, any probabilities can be requested. For \code{rq}
#'   models, the probabilities must be among those used to fit the model
#'   (\code{object$tau}); if \code{Q} is not specified, all fitted \code{tau}
#'   are used.
#' @param ... other arguments passed to \code{\link[pdp]{partial}}, such as
#'   \code{train} (the training data, recommended when the data used for
#'   fitting are not available in the environment where the model was fitted)
#'   or \code{grid.resolution}.
#'
#' @return A \code{data.frame} with the following columns:
#' the predictor variables supplied in \code{pred.var},
#' response variable (the name is extracted from the model formula or call),
#' and, if \code{length(Q) > 1}, one more column named \code{"Quantile"}.
#' \code{Quantile} is a factor with labels such as \code{"q0_05"} and levels
#' ordered by increasing probability, for an appropriate order of labels in plots.
#'
#' @details
#' Partial dependence \insertCite{Friedman_2001}{rarefun} shows the
#' average predicted quantile as a function of the selected predictor(s), with
#' the remaining predictors held at their observed values. For a linear
#' quantile regression without interactions or nonlinear terms, the partial
#' dependence is a straight line with slope equal to the estimated coefficient;
#' the comparison is most informative for models with splines or interactions,
#' and for quantile random forests \insertCite{Meinshausen_2006}{rarefun}.
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso \code{\link[pdp]{partial}}, \code{\link[ranger]{ranger}},
#'   \code{\link[quantreg]{rq}}, \code{\link{gof_qr}}
#'
#' @keywords quantile forest partial
#'
#' @family quantile regression
#' @importFrom stats predict formula
#'
#' @export
#'
#' @examples
#' \donttest{
#' if (requireNamespace("pdp", quietly = TRUE) &&
#'     requireNamespace("ranger", quietly = TRUE) &&
#'     requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'
#'   # fit a quantile random forest
#'   qrf <- ranger::ranger(Examination ~ ., data = swiss, quantreg = TRUE, num.trees = 10)
#'
#'   # 1) a plot for one quantile
#'   partial_qrf(qrf, pred.var = "Agriculture", Q = 0.5) |>
#'       ggplot(aes(Agriculture, Examination)) +
#'           geom_line()
#'
#'   # 2) a plot for several quantiles
#'   partial_qrf(qrf, pred.var = "Agriculture") |>
#'      ggplot(aes(Agriculture, Examination, color = Quantile)) +
#'          geom_line()
#'
#'   # 3) a plot for one quantile for 2 predictors (use small grid.resolution to save time)
#'   df <- partial_qrf(qrf, pred.var = c("Agriculture", "Catholic"), Q = 0.5,
#'       grid.resolution = 5)
#'   ggplot(df, aes(Agriculture, Catholic)) +
#'       geom_tile(aes(fill = Examination)) +
#'       labs(fill = "Median\nexamination")
#' }
#'
#' if (requireNamespace("pdp", quietly = TRUE) &&
#'     requireNamespace("quantreg", quietly = TRUE) &&
#'     requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(ggplot2)
#'
#'   # 4) linear quantile regression with a spline term
#'   qrm <- quantreg::rq(Examination ~ splines::bs(Agriculture, df = 3) + Catholic,
#'                       data = swiss, tau = c(0.1, 0.5, 0.9))
#'   partial_qrf(qrm, pred.var = "Agriculture", train = swiss) |>
#'       ggplot(aes(Agriculture, Examination, color = Quantile)) +
#'           geom_line()
#' }
#' }
#'
partial_qrf <- function(object, pred.var
                        ,Q = c(0.05, 0.5, 0.95)
                        ,...)
{
    .require_suggested("pdp", "partial_qrf")
    if (inherits(object, "ranger")) {
        if (is.null(object$forest) || is.null(object$random.node.values)) {
            stop("'object' must be a ranger model fitted with 'quantreg = TRUE' (and 'write.forest = TRUE').")
        }
        if (!is.numeric(Q) || length(Q) == 0L || any(!is.finite(Q)) || any(Q < 0 | Q > 1)) {
            stop("'Q' must contain finite values between 0 and 1.")
        }
        Q <- sort(unique(Q))
        qpredict <- function(object, newdata) {
            predict(object, newdata, type = "quantiles", quantiles = Q)$predictions
        }
        response <- .ranger_response_name(object)
    } else if (inherits(object, c("rq", "rqs"))) {
        tau_fit <- object$tau
        if (missing(Q)) {
            Q <- tau_fit
        }
        if (!is.numeric(Q) || length(Q) == 0L || any(!is.finite(Q))) {
            stop("'Q' must contain finite values between 0 and 1.")
        }
        Q <- sort(unique(Q))
        tau_index <- vapply(Q, function(q) {
            idx <- which(abs(tau_fit - q) < sqrt(.Machine$double.eps))
            if (length(idx) == 0L) NA_integer_ else idx[1L]
        }, integer(1))
        if (anyNA(tau_index)) {
            stop("For 'rq' models, 'Q' must be a subset of the fitted tau (",
                 paste(tau_fit, collapse = ", "),
                 "). Refit the model with the needed 'tau' or leave 'Q' unspecified.")
        }
        qpredict <- function(object, newdata) {
            pred <- as.matrix(predict(object, newdata = newdata))
            pred[, tau_index, drop = FALSE]
        }
        response <- .formula_response_name(object)
    } else {
        stop("'object' must be a 'ranger' quantile random forest or a 'quantreg::rq' model.")
    }

    qq <- gsub("\\.", "_", paste0("q", Q))
    predfun <- function(object, newdata) {
        tmp <- colMeans(as.matrix(qpredict(object, newdata)))
        names(tmp) <- qq
        tmp
    }
    pdpout <- pdp::partial(object
                           ,pred.var = pred.var
                           ,pred.fun = predfun
                           ,...)
    if (!is.null(response)) {
        colnames(pdpout)[length(pred.var) + 1] <- response
    }
    if (length(Q) > 1) {
        colnames(pdpout)[ncol(pdpout)] <- "Quantile"
        pdpout$Quantile <- factor(pdpout$Quantile, levels = qq)
    }
    return(pdpout)
}

# Response name for a ranger model, or NULL if it cannot be determined
.ranger_response_name <- function(object) {
    if (!is.null(object$dependent.variable.name) &&
        nzchar(object$dependent.variable.name)) {
        return(object$dependent.variable.name)
    }
    if (!is.null(object$call)) {
        response <- as.character(object$call)
        if (length(response) >= 2L) {
            return(base::strsplit(response[2], "\\ ")[[1]][1])
        }
    }
    NULL
}

# Response name (deparsed left-hand side) for a formula-based model
.formula_response_name <- function(object) {
    f <- tryCatch(stats::formula(object), error = function(e) NULL)
    if (is.null(f) || length(f) < 3L) {
        return(NULL)
    }
    paste(deparse(f[[2L]]), collapse = "")
}
