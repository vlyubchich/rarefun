# Internal input validators shared across exported functions.
# Each returns its (possibly coerced) input invisibly or stops with a consistent message.

# Quantile probabilities. If open = TRUE, values must be strictly between 0 and 1;
# otherwise 0 and 1 are allowed. If single = TRUE, exactly one value is required.
.check_tau <- function(tau, name = "tau", open = TRUE, unique = FALSE, single = FALSE) {
    ok <- is.numeric(tau) && length(tau) > 0L && all(is.finite(tau))
    if (ok) {
        ok <- if (open) all(tau > 0 & tau < 1) else all(tau >= 0 & tau <= 1)
    }
    if (ok && single) ok <- length(tau) == 1L
    if (ok && unique) ok <- !anyDuplicated(tau)
    if (!ok) {
        range_txt <- if (open) "strictly between 0 and 1" else "between 0 and 1"
        what <- if (single) "a single finite value" else
            if (unique) "unique finite values" else "finite values"
        stop(sprintf("'%s' must contain %s %s.", name, what, range_txt), call. = FALSE)
    }
    invisible(tau)
}

# A single whole number >= min (e.g., number of permutations or bootstrap replicates).
.check_count <- function(x, name, min = 1) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min ||
        x %% 1 != 0 || x > .Machine$integer.max) {
        what <- if (min >= 1) "a positive integer" else "a single non-negative integer"
        stop(sprintf("'%s' must be %s.", name, what), call. = FALSE)
    }
    invisible(as.integer(x))
}

# NULL or a single non-negative whole number.
.check_seed <- function(seed, name = "seed") {
    if (!is.null(seed) &&
        (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
         seed < 0 || seed %% 1 != 0 || seed > .Machine$integer.max)) {
        stop(sprintf("'%s' must be NULL or a non-negative integer.", name), call. = FALSE)
    }
    invisible(seed)
}

# A single TRUE or FALSE.
.check_flag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
        stop(sprintf("'%s' must be TRUE or FALSE.", name), call. = FALSE)
    }
    invisible(x)
}

# A single probability. If open = TRUE, strictly between 0 and 1.
.check_prob <- function(x, name, open = FALSE) {
    ok <- is.numeric(x) && length(x) == 1L && is.finite(x)
    if (ok) ok <- if (open) x > 0 && x < 1 else x >= 0 && x <= 1
    if (!ok) {
        range_txt <- if (open) "strictly between 0 and 1" else "between 0 and 1"
        stop(sprintf("'%s' must be a single number %s.", name, range_txt), call. = FALSE)
    }
    invisible(x)
}

# Column labels for statistics by quantile, shared by gof_qr() and permutation_test_qr().
.quantile_names <- function(tau) {
    paste0("quantile= ", tau)
}

# Fail with an informative message if a suggested package is missing.
.require_suggested <- function(pkg, fun) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        stop(sprintf("Package '%s' is required for %s(). Install it with install.packages('%s').",
                     pkg, fun, pkg), call. = FALSE)
    }
    invisible(TRUE)
}
