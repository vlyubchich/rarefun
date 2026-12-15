#' Permutation Test for Quantile Regression Goodness of Fit
#'
#' Test the quantile-regression goodness-of-fit statistics by permuting the
#' response, refitting the model, and evaluating each refit on the permuted
#' data. Responses are shuffled globally unless \code{group_col} is supplied,
#' in which case they are shuffled separately within each group. The test
#' returns an upper-tail p-value for \code{R1} and a lower-tail p-value for
#' pinball loss (ATWE).
#'
#' @param data A non-empty data frame used for fitting and prediction.
#' @param model Fitted model used to obtain predictions for the observed data.
#'   If both \code{model} and \code{observed_predictions} are \code{NULL}
#'   (default), the model is fitted as \code{fit_fn(data)}.
#' @param response_col Name of the numeric response column in \code{data}.
#' @param tau Unique numeric quantile probabilities strictly between 0 and 1.
#' @param fit_fn Function that fits a model from a data frame; called as
#'   \code{fit_fn(permuted_data)} for each permutation.
#' @param predict_fn Function that returns predictions; called as
#'   \code{predict_fn(model, data, tau)}. It must return a numeric vector (for
#'   a single quantile) or a matrix with one row per row of \code{data} and one
#'   column per element of \code{tau}.
#' @param group_col Optional name of a grouping column. If \code{NULL},
#'   responses are permuted globally.
#' @param observed_predictions Optional predictions for the observed data. If
#'   \code{NULL}, they are obtained using \code{predict_fn} and \code{model}.
#'   When supplied directly, they must be in-sample predictions on \code{data},
#'   computed in the same manner as \code{predict_fn} evaluates each permuted
#'   fit. Supplying out-of-sample (e.g., cross-validated) predictions while the
#'   permuted fits are evaluated in sample would make the observed statistics
#'   look worse than the null distribution and invalidate the test.
#' @param MC Number of Monte Carlo permutations. Defaults to 999.
#' @param seed Optional random seed. When supplied, the result is reproducible
#'   and the caller's existing R random-number state is restored on exit.
#' @param parallel Logical. If \code{TRUE}, the permutations are evaluated with
#'   \code{\link[future.apply]{future_lapply}} using the parallel backend set by
#'   the user with \code{future::plan()} (e.g., \code{future::plan("multisession",
#'   workers = 4)}). Requires the package \code{future.apply}. Defaults to
#'   \code{FALSE}.
#'
#' @return An object of class \code{"permutation_test_qr"}: a list containing
#'   observed statistics, permutation distributions, and Monte Carlo p-values
#'   for \code{R1} and pinball loss (\code{observed_R1}, \code{permutation_R1},
#'   \code{p_value_R1}, \code{observed_pinball_loss},
#'   \code{permutation_pinball_loss}, \code{p_value_pinball_loss}), and the
#'   settings \code{tau}, \code{MC}, and \code{group_col}. Statistics and
#'   p-values are named by quantile; permutation distributions have one row per
#'   replicate and one column per quantile. Use \code{print()},
#'   \code{summary()}, and \code{plot()} to inspect the results
#'   (see \code{\link{print.permutation_test_qr}}).
#'
#' @details
#' Each permutation refits the model and scores it on the same permuted rows,
#' so the observed and permuted statistics include the same in-sample
#' optimism. Because permuting the response leaves its empirical quantiles
#' unchanged, the null-model baseline pinball loss used in \code{R1} is computed
#' once prior to the permutation loop. As a consequence, \code{R1} is a
#' decreasing function of the pinball loss across permutations, and the two
#' p-values coincide; both are reported because \code{R1} is unitless while
#' the pinball loss (ATWE, see \code{\link{gof_qr}}) is in the units of the
#' response.
#'
#' The Monte Carlo p-values use the plus-one correction with a small numerical
#' tolerance for floating-point ties. Larger \code{R1} values are considered more
#' extreme; smaller pinball-loss values are considered more extreme. A separate
#' p-value is returned for each quantile; no adjustment for multiple testing is
#' applied.
#'
#' \strong{Reproducibility and parallel computing.} Each permutation uses its
#' own L'Ecuyer-CMRG random-number stream derived from \code{seed} (or from the
#' current random-number state if \code{seed = NULL}). Both the permutation and
#' any randomness inside \code{fit_fn} (e.g., in random forests) use that
#' stream, so results are identical for sequential and parallel evaluation and
#' for any number of workers. With \code{parallel = TRUE}, \code{fit_fn} and
#' \code{predict_fn} are evaluated on the workers; refer to functions from other
#' packages with \code{pkg::fun} so that the workers can find them. To avoid
#' oversubscribing cores, set multithreaded models (e.g., \code{ranger}) to use
#' one thread when running permutations in parallel.
#'
#' @family quantile regression
#' @seealso \code{\link{gof_qr}}, \code{\link{pinball_loss}}
#'
#' @export
#'
#' @examples
#' toy_data <- data.frame(y = c(1, 2, 4, 5, 7, 8))
#' toy_fit <- function(data) mean(data$y)
#' toy_predict <- function(model, data, tau) {
#'   matrix(model, nrow = nrow(data), ncol = length(tau))
#' }
#' permutation_test_qr(
#'   data = toy_data,
#'   response_col = "y",
#'   tau = 0.5,
#'   fit_fn = toy_fit,
#'   predict_fn = toy_predict,
#'   MC = 19,
#'   seed = 1
#' )
#'
#' \donttest{
#' if (requireNamespace("quantreg", quietly = TRUE)) {
#'   fit_rq <- function(data) {
#'     quantreg::rq(Examination ~ Education, data = data, tau = c(0.25, 0.75))
#'   }
#'   predict_rq <- function(model, data, tau) predict(model, newdata = data)
#'   res <- permutation_test_qr(swiss, response_col = "Examination",
#'                              tau = c(0.25, 0.75), fit_fn = fit_rq,
#'                              predict_fn = predict_rq, MC = 199, seed = 1)
#'   res
#'   summary(res)
#'   plot(res)
#' }
#' }
permutation_test_qr <- function(data,
                                model = NULL,
                                response_col,
                                tau,
                                fit_fn,
                                predict_fn,
                                group_col = NULL,
                                observed_predictions = NULL,
                                MC = 999,
                                seed = NULL,
                                parallel = FALSE) {
    if (!is.data.frame(data) || nrow(data) == 0L) {
        stop("'data' must be a non-empty data frame.")
    }
    if (!is.character(response_col) || length(response_col) != 1L ||
        is.na(response_col) || !nzchar(response_col)) {
        stop("'response_col' must be a single column name.")
    }
    if (!response_col %in% names(data)) {
        stop("'data' must contain the response_col.")
    }
    if (!is.null(group_col) &&
        (!is.character(group_col) || length(group_col) != 1L ||
         is.na(group_col) || !nzchar(group_col) || !group_col %in% names(data))) {
        stop("'group_col' must be NULL or the name of a column in 'data'.")
    }
    if (!is.null(group_col) && identical(group_col, response_col)) {
        stop("'group_col' must differ from 'response_col'.")
    }
    response <- data[[response_col]]
    if (!is.numeric(response) || any(!is.finite(response))) {
        stop("The response column must contain only finite numeric values.")
    }
    if (!is.null(group_col) && anyNA(data[[group_col]])) {
        stop("The grouping column must not contain missing values.")
    }
    .check_tau(tau, unique = TRUE)
    MC <- .check_count(MC, "MC")
    if (!is.function(fit_fn) || !is.function(predict_fn)) {
        stop("'fit_fn' and 'predict_fn' must be functions.")
    }
    .check_seed(seed)
    .check_flag(parallel, "parallel")
    if (parallel) {
        .require_suggested("future.apply", "permutation_test_qr")
    }

    rows_by_group <- if (is.null(group_col)) {
        list(seq_len(nrow(data)))
    } else {
        split(seq_len(nrow(data)), data[[group_col]], drop = TRUE)
    }
    rows_by_group <- rows_by_group[lengths(rows_by_group) > 1L]
    if (length(rows_by_group) == 0L) {
        stop("At least one permutation group must contain two or more rows.")
    }

    # Baseline pinball loss is invariant under permutation of 'response'
    baseline_loss <- .baseline_pinball_loss(response, tau)
    if (any(!is.finite(baseline_loss)) || any(baseline_loss <= 0)) {
        stop("Response has zero baseline pinball loss (constant response); 'R1' is undefined.")
    }

    quantile_names <- .quantile_names(tau)
    n_obs <- length(response)
    n_tau <- length(tau)

    get_statistics <- function(actual, predictions) {
        if (!is.numeric(predictions) ||
            !(is.null(dim(predictions)) || is.matrix(predictions))) {
            stop("'predict_fn' must return a numeric vector or matrix.")
        }
        if (is.null(dim(predictions))) {
            predictions <- matrix(predictions, ncol = 1L)
        }
        if (nrow(predictions) != n_obs || ncol(predictions) != n_tau) {
            stop("Predictions must have one row per data row and one column per quantile.")
        }
        if (any(!is.finite(predictions))) {
            stop("Predictions must contain only finite numeric values.")
        }
        .gof_qr_core(actual, predictions, tau, baseline_loss = baseline_loss)
    }

    # Random-number handling: restore the caller's state if 'seed' is supplied;
    # otherwise advance it by one draw. The observed fit (if needed) and each
    # permutation run in independent L'Ecuyer-CMRG streams.
    if (!is.null(seed)) {
        restore_caller <- .save_rng_state()
        on.exit(restore_caller(), add = TRUE)
        set.seed(seed)
    }
    stream_seed <- sample.int(.Machine$integer.max, 1L)
    restore_after_streams <- .save_rng_state()
    on.exit(restore_after_streams(), add = TRUE, after = FALSE)
    streams <- .rng_streams(MC + 1L, stream_seed)
    observed_stream <- streams[[1L]]
    streams <- streams[-1L]

    if (is.null(observed_predictions)) {
        assign(".Random.seed", observed_stream, envir = globalenv())
        if (is.null(model)) {
            model <- fit_fn(data)
        }
        observed_predictions <- predict_fn(model, data, tau)
    }
    observed_metrics <- get_statistics(response, observed_predictions)
    observed_R1 <- stats::setNames(as.numeric(observed_metrics["R1", ]), quantile_names)
    observed_pinball_loss <- stats::setNames(
        as.numeric(observed_metrics["ATWE", ]), quantile_names
    )

    one_permutation <- function(i) {
        perm_y <- response
        for (row_indices in rows_by_group) {
            perm_y[row_indices] <- response[row_indices][sample.int(length(row_indices))]
        }
        permuted_data <- data
        permuted_data[[response_col]] <- perm_y
        permutation_model <- fit_fn(permuted_data)
        permutation_predictions <- predict_fn(permutation_model, permuted_data, tau)
        get_statistics(perm_y, permutation_predictions)
    }

    if (parallel) {
        metrics_list <- future.apply::future_lapply(
            seq_len(MC), one_permutation, future.seed = streams
        )
    } else {
        metrics_list <- lapply(seq_len(MC), function(i) {
            assign(".Random.seed", streams[[i]], envir = globalenv())
            one_permutation(i)
        })
    }

    permutation_R1 <- matrix(
        vapply(metrics_list, function(m) m["R1", ], numeric(n_tau)),
        nrow = MC, ncol = n_tau, byrow = TRUE,
        dimnames = list(NULL, quantile_names)
    )
    permutation_pinball_loss <- matrix(
        vapply(metrics_list, function(m) m["ATWE", ], numeric(n_tau)),
        nrow = MC, ncol = n_tau, byrow = TRUE,
        dimnames = list(NULL, quantile_names)
    )

    tol_r1 <- sqrt(.Machine$double.eps) * pmax(1, abs(observed_R1))
    tol_loss <- sqrt(.Machine$double.eps) * pmax(baseline_loss, abs(observed_pinball_loss))

    obs_r1_mat <- rep(observed_R1 - tol_r1, each = MC)
    obs_loss_mat <- rep(observed_pinball_loss + tol_loss, each = MC)

    p_value_R1 <- (1 + colSums(permutation_R1 >= obs_r1_mat)) / (MC + 1)
    p_value_pinball_loss <- (1 + colSums(permutation_pinball_loss <= obs_loss_mat)) / (MC + 1)
    names(p_value_R1) <- quantile_names
    names(p_value_pinball_loss) <- quantile_names

    structure(
        list(
            observed_R1 = observed_R1,
            permutation_R1 = permutation_R1,
            p_value_R1 = p_value_R1,
            observed_pinball_loss = observed_pinball_loss,
            permutation_pinball_loss = permutation_pinball_loss,
            p_value_pinball_loss = p_value_pinball_loss,
            tau = tau,
            MC = MC,
            group_col = group_col
        ),
        class = "permutation_test_qr"
    )
}

# Save the current random-number generator kind and state; return a function
# that restores them.
.save_rng_state <- function() {
    old_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
    function() {
        do.call(RNGkind, as.list(old_kind))
        if (had_seed) {
            assign(".Random.seed", old_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
    }
}

# Generate n independent L'Ecuyer-CMRG random-number streams from an integer seed.
# Changes the RNG kind; callers must restore the state (see .save_rng_state()).
.rng_streams <- function(n, seed) {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(seed)
    s <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    out <- vector("list", n)
    for (i in seq_len(n)) {
        out[[i]] <- s
        s <- parallel::nextRNGStream(s)
    }
    out
}
