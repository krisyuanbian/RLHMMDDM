# Run with Rscript benchmarks/sensitivity.R [workers]. Use 1 or 2 workers.
# Each simulation compares forecasts on the same 16 held-out participants.
library(RLHMMDDM)
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else 1L
stopifnot(workers %in% 1:2)
if (.Platform$OS.type == "windows") workers <- 1L

one_panel <- function(seed, b) {
  set.seed(seed)
  d <- simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
    parameters = c(pi1 = .8, beta = .14, c = 1.7, b = b, tau = .1,
                   alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
  rows <- function(i) lapply(d[c("S_mat", "A_mat", "R_mat", "T_mat")],
                              function(x) x[i, , drop = FALSE])
  train <- rows(17:80)
  test <- rows(1:16)
  hmm <- fit_rlhmm(train)
  ddm <- fit_rlhmmddm(train)
  if (!hmm$converged || !ddm$converged)
    stop("Fit failed at seed ", seed, ", b = ", b, " (", hmm$status, ", ", ddm$status, ")")
  score <- function(fit, history) {
    s <- predictive_diagnostics(fit, test, history = history)$summary
    stopifnot(s$n == 1280)
    c(loss = s$log_loss, accuracy = 100 * s$accuracy)
  }
  # Prior engagement uses previous choices for hmm and previous choices and RTs for ddm.
  brier <- function(fit) mean((predict(fit, test, type = "prior") - d$U_mat[1:16, ])^2)
  data.frame(seed, b, t(c(hmm = score(hmm, "choice"), ddm = score(ddm, "choice"),
                            joint = score(ddm, "joint"),
                            hmm.brier = brier(hmm), joint.brier = brier(ddm))),
             hmm.flags = paste(diagnostics(hmm)$flags, collapse = ", "),
             ddm.flags = paste(diagnostics(ddm)$flags, collapse = ", "))
}

design <- expand.grid(seed = 20261229:20261248, b = c(.80, .50))
panels <- parallel::mclapply(seq_len(nrow(design)), function(i)
  one_panel(design$seed[i], design$b[i]), mc.cores = workers, mc.set.seed = FALSE)
stopifnot(all(vapply(panels, is.data.frame, logical(1))))
results <- do.call(rbind, panels)
print(results, row.names = FALSE)

# Differences are paired within each seed. Accuracy is in percentage points.
# ddm uses choice history. joint uses earlier RTs with the same fitted model.
summarize <- function(x) {
  metrics <- x[, 3:10]
  for (score in c("loss", "accuracy", "brier")) {
    z <- metrics[endsWith(names(metrics), paste0(".", score))]
    metrics[[paste0("joint-hmm.", score)]] <- z[[ncol(z)]] - z[[1]]
    if (ncol(z) == 3) {
      metrics[[paste0("ddm-hmm.", score)]] <- z[[2]] - z[[1]]
      metrics[[paste0("joint-ddm.", score)]] <- z[[3]] - z[[2]]
    }
  }
  data.frame(b = x$b[1], n = nrow(x), metric = names(metrics),
             mean = colMeans(metrics), mcse = vapply(metrics, sd, 0) / sqrt(nrow(x)),
             row.names = NULL)
}
summary_table <- do.call(rbind, lapply(split(results, results$b), summarize))
print(summary_table, row.names = FALSE, digits = 6)

# Optional second argument gives a new directory for the detailed results.
if (length(args) > 1L) {
  if (!dir.create(args[2L], recursive = TRUE))
    stop("Supply a new output directory.")
  write.csv(results, file.path(args[2L], "panels.csv"), row.names = FALSE)
  write.csv(summary_table, file.path(args[2L], "summary.csv"), row.names = FALSE)
}
