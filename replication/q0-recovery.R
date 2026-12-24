# Rscript replication/q0-recovery.R [replicates] [participants] [trials]
# The estimates of c and beta help diagnose tradeoffs with q0.
library(RLHMMDDM)
args <- commandArgs(trailingOnly = TRUE)
setting <- function(i, default) if (length(args) >= i) as.integer(args[i]) else default
B <- setting(1, 10L)
n <- setting(2, 60L)
J <- setting(3, 80L)
stopifnot(B >= 1, n >= 2, J >= 2)
design <- expand.grid(replicate = seq_len(B), q0 = c(.5, 1.5, 2.5))
run_one <- function(k) {
  set.seed(1800L + k)
  truth <- design$q0[k]
  panel <- simulate_rlhmmddm(n, J, q0 = truth, X = rep(0:1, length.out = n))
  fit <- tryCatch(fit_rlhmmddm(panel, estimate_q0 = TRUE, q0 = 2,
                               maxit = 300L, n_starts = 3L), error = identity)
  ok <- !inherits(fit, "error") && fit$converged
  status <- if (inherits(fit, "error")) conditionMessage(fit) else fit$status
  values <- if (ok) coef(fit)[c("q0", "c", "beta")] else rep(NA_real_, 3L)
  data.frame(design[k, ], status = status, estimate = unname(values[1]),
             drift_scale = unname(values[2]), learning_rate = unname(values[3]))
}
results <- do.call(rbind, lapply(seq_len(nrow(design)), run_one))
print(with(results, table(q0, status)))
good <- subset(results, status == "converged")
if (nrow(good)) {
  good$error <- good$estimate - good$q0
  print(aggregate(error ~ q0, good, function(x)
    c(usable = length(x), bias = mean(x), rmse = sqrt(mean(x^2)))))
  print(aggregate(cbind(drift_scale, learning_rate) ~ q0, good, mean))
}
if (nrow(good) < nrow(results)) message("Summaries exclude unsuccessful fits.")
