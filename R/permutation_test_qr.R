#' Permutation Test for Quantile Regression Goodness of Fit
#'
#' Test the quantile-regression goodness-of-fit statistics by permuting the
#' response, refitting the model, and evaluating each refit on the permuted
#' data. Responses are shuffled globally unless \code{group_col} is supplied,
#' in which case they are shuffled separately within each group. The test
#' returns an upper-tail p-value for \code{R1} and a lower-tail p-value for
#' pinball loss.
#'
#' @param data A non-empty data frame used for fitting and prediction.
#' @param model Fitted model used to obtain predictions for the observed data.
#'   May be \code{NULL} when \code{observed_predictions} is supplied.
#' @param response_col Name of the numeric response column in \code{data}.
#' @param tau Unique numeric quantile probabilities strictly between 0 and 1.
#' @param fit_fn Function that fits a model from a data frame; called as
#'   \code{fit_fn(permuted_data)} for each permutation.
#' @param predict_fn Function that returns predictions; called as
#'   \code{predict_fn(model, data, tau)}.
#' @param group_col Optional name of a grouping column. If \code{NULL},
#'   responses are permuted globally.
#' @param observed_predictions Optional predictions for the observed data. If
#'   \code{NULL}, they are obtained using \code{predict_fn} and \code{model}.
#'   When supplied directly, ensure they are evaluated on \code{data} in the
#'   same manner as \code{predict_fn} evaluates each permuted fit.
#' @param MC Number of Monte Carlo permutations. Defaults to 999.
#' @param seed Optional random seed. When supplied, the caller's existing R
#'   random-number state is restored on exit.
#'
#' @return A list containing observed statistics, permutation distributions,
#'   and Monte Carlo p-values for \code{R1} and pinball loss. Statistics and
#'   p-values are named by quantile; permutation distributions have one row per
#'   replicate and one column per quantile.
#'
#' @details
#' Each permutation refits the model and scores it on the same permuted rows.
#' Because permuting the response leaves its empirical quantiles unchanged, the
#' null-model baseline pinball loss used in \code{R1} is computed once prior to
#' the permutation loop. The Monte Carlo p-values use the plus-one correction
#' with a small numerical tolerance for floating-point ties. Larger \code{R1}
#' values are considered more extreme; smaller pinball-loss values are
#' considered more extreme. A separate p-value is returned for each quantile;
#' no adjustment for multiple testing is applied.
#'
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
#'   model = toy_fit(toy_data),
#'   response_col = "y",
#'   tau = 0.5,
#'   fit_fn = toy_fit,
#'   predict_fn = toy_predict,
#'   MC = 19,
#'   seed = 1
#' )
permutation_test_qr <- function(data,
                                model = NULL,
                                response_col,
                                tau,
                                fit_fn,
                                predict_fn,
                                group_col = NULL,
                                observed_predictions = NULL,
                                MC = 999,
                                seed = NULL) {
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
    if (!is.numeric(tau) || length(tau) == 0L ||
        any(!is.finite(tau)) || any(tau <= 0 | tau >= 1) ||
        anyDuplicated(tau)) {
        stop("'tau' must contain unique finite values strictly between 0 and 1.")
    }
    if (!is.numeric(MC) || length(MC) != 1L || !is.finite(MC) ||
        MC < 1 || MC %% 1 != 0 || MC > .Machine$integer.max) {
        stop("'MC' must be a positive integer.")
    }
    MC <- as.integer(MC)
    if (!is.function(fit_fn) || !is.function(predict_fn)) {
        stop("'fit_fn' and 'predict_fn' must be functions.")
    }
    if (is.null(observed_predictions) && is.null(model)) {
        stop("Supply 'model' or provide 'observed_predictions'.")
    }
    if (!is.null(seed) &&
        (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
         seed < 0 || seed %% 1 != 0 || seed > .Machine$integer.max)) {
        stop("'seed' must be NULL or a non-negative integer.")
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

    quantile_names <- paste0("quantile= ", tau)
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

    if (is.null(observed_predictions)) {
        observed_predictions <- predict_fn(model, data, tau)
    }
    observed_metrics <- get_statistics(response, observed_predictions)
    observed_R1 <- stats::setNames(as.numeric(observed_metrics["R1", ]), quantile_names)
    observed_pinball_loss <- stats::setNames(
        as.numeric(observed_metrics["ATWE", ]), quantile_names
    )

    if (!is.null(seed)) {
        had_random_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_random_seed) {
            old_random_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        }
        on.exit({
            if (had_random_seed) {
                assign(".Random.seed", old_random_seed, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(seed)
    }

    permutation_R1 <- matrix(
        NA_real_, nrow = MC, ncol = n_tau,
        dimnames = list(NULL, quantile_names)
    )
    permutation_pinball_loss <- permutation_R1
    permuted_data <- data

    for (i in seq_len(MC)) {
        perm_y <- response
        for (row_indices in rows_by_group) {
            perm_y[row_indices] <- response[row_indices][sample.int(length(row_indices))]
        }
        permuted_data[[response_col]] <- perm_y

        permutation_model <- fit_fn(permuted_data)
        permutation_predictions <- predict_fn(
            permutation_model, permuted_data, tau
        )
        metrics <- get_statistics(perm_y, permutation_predictions)
        permutation_R1[i, ] <- metrics["R1", ]
        permutation_pinball_loss[i, ] <- metrics["ATWE", ]
    }

    tol_r1 <- sqrt(.Machine$double.eps) * pmax(1, abs(observed_R1))
    tol_loss <- sqrt(.Machine$double.eps) * pmax(baseline_loss, abs(observed_pinball_loss))

    obs_r1_mat <- rep(observed_R1 - tol_r1, each = MC)
    obs_loss_mat <- rep(observed_pinball_loss + tol_loss, each = MC)

    p_value_R1 <- (1 + colSums(permutation_R1 >= obs_r1_mat)) / (MC + 1)
    p_value_pinball_loss <- (1 + colSums(permutation_pinball_loss <= obs_loss_mat)) / (MC + 1)
    names(p_value_R1) <- quantile_names
    names(p_value_pinball_loss) <- quantile_names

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
    )
}
