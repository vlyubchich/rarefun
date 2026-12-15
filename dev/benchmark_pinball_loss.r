# Benchmark: Legacy pinball_loss() & gof_qr() vs. Refactored Implementations
# Run from the package root in Positron after `devtools::load_all()` (or source
# your R/gof_qr.R and R/permutation_test_qr.R files directly).

library(microbenchmark)

# 1. Legacy reference implementations (from your snippet)
legacy_pinball_loss <- function(actual, predicted, tau) {
    x <- actual - predicted
    out <- mean(ifelse(x >= 0, tau * x, (tau - 1) * x), na.rm = TRUE)
    return(out)
}

legacy_gof_qr <- function(obs, pred, quantiles = NULL) {
    pred <- cbind(pred)
    if (is.null(quantiles)) {
        quantiles <- colnames(pred)
        quantiles <- sapply(base::strsplit(quantiles, "[= ]+"), function(x) x[2])
        quantiles <- as.numeric(quantiles)
    }
    if (!is.null(quantiles) && (length(quantiles) != ncol(pred))) {
        stop("number of columns in 'pred' should match length(quantiles). Try setting 'quantiles = NULL'")
    }
    pv <- function(v, u) {
        (v - (u < 0)) * u
    }
    out <- sapply(1:ncol(pred), function(i) {
        e <- obs - pred[, i]
        R1 <- 1 - sum(pv(quantiles[i], e)) / sum(
            pv(quantiles[i], obs - stats::quantile(obs, probs = quantiles[i]))
        )
        ATWE <- mean(pv(quantiles[i], e))
        c(R1 = R1, ATWE = ATWE)
    })
    colnames(out) <- paste0("quantile= ", quantiles)
    out
}

# 2. Simulate data (single quantile and multi-quantile matrix)
set.seed(123)
n <- 1000
tau_vec <- c(0.1, 0.5, 0.9)
obs <- rnorm(n)
pred_1q <- rnorm(n)
pred_3q <- matrix(rnorm(n * length(tau_vec)), nrow = n, ncol = length(tau_vec))

# Verify numerical agreement before timing
stopifnot(isTRUE(all.equal(
    legacy_pinball_loss(obs, pred_1q, 0.5),
    pinball_loss(obs = obs, pred = pred_1q, tau = 0.5, na.rm = TRUE)
)))
stopifnot(isTRUE(all.equal(
    legacy_gof_qr(obs, pred_1q, quantiles = 0.5),
    gof_qr(obs = obs, pred = pred_1q, tau = 0.5)
)))
stopifnot(isTRUE(all.equal(
    legacy_gof_qr(obs, pred_3q, quantiles = tau_vec),
    gof_qr(obs = obs, pred = pred_3q, tau = tau_vec)
)))

# 3. Compare pinball loss variants (1 quantile)
cat("\n--- Pinball loss (n = 1000, 1 quantile) ---\n")
print(microbenchmark(
    legacy_ifelse = legacy_pinball_loss(obs, pred_1q, 0.5),
    new_core = .pinball_loss_core(obs, pred_1q, tau = 0.5, na.rm = TRUE),
    new_pinball_loss = pinball_loss(obs = obs, pred = pred_1q, tau = 0.5, na.rm = TRUE),
    times = 2000L
))

# 4. Compare gof_qr (3 quantiles: avoids 3x stats::quantile() & sapply overhead)
cat("\n--- gof_qr (n = 1000, 3 quantiles) ---\n")
print(microbenchmark(
    legacy_gof_qr = legacy_gof_qr(obs, pred_3q, quantiles = tau_vec),
    new_gof_qr = gof_qr(obs = obs, pred = pred_3q, tau = tau_vec),
    new_gof_qr_core = .gof_qr_core(obs, pred_3q, tau = tau_vec),
    times = 1000L
))

# 5. Compare scoring inside a 999-iteration permutation loop (precomputed baseline)
cat("\n--- 999 replicates of scoring 3 quantiles (precomputed baseline vs full gof_qr) ---\n")
baseline_3q <- .baseline_pinball_loss(obs, tau_vec)
print(microbenchmark(
    full_gof_qr_999 = for (i in seq_len(999L)) {
        gof_qr(obs = obs, pred = pred_3q, tau = tau_vec)
    },
    precomputed_core_999 = for (i in seq_len(999L)) {
        .gof_qr_core(obs, pred_3q, tau = tau_vec, baseline_loss = baseline_3q)
    },
    times = 50L
))