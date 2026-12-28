# Run from the repository root with RLHMMDDM installed.
# An optional argument gives the RDS destination for calibration.R.
library(RLHMMDDM)
simulate_task <- function(b) {
  set.seed(20261228)
  simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
    parameters = c(pi1 = .8, beta = .14, c = 1.7, b = b, tau = .1,
                   alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
}
families <- c("RL", "RL-lapse", "RL-HMM",
              "RL-DDM", "RL-lapse-DDM", "RL-HMM-DDM")
compare_task <- function(panel, folds = 5L) {
  full <- cv_rl(panel, families, folds = folds, seed = 1235,
                history = "joint", on_failure = "stop")
  choice <- cv_rl(panel, "RL-HMM-DDM", folds = full$folds,
                  history = "choice", on_failure = "stop")
  stopifnot(identical(choice$folds, full$folds),
            all(full$summary$n == 6400L), choice$summary$n == 6400L,
            all(full$fits$status == "converged"),
            all(choice$fits$status == "converged"))
  print(full$summary)
  print(choice$summary)
  flags <- rbind(full$fits, choice$fits)
  if (any(nzchar(flags$flags))) print(flags[nzchar(flags$flags), ])
  list(full = full, choice = choice)
}
cat("Starting fraction 0.80\n")
main <- compare_task(simulate_task(.80))
cat("Starting fraction 0.50\n")
centered <- compare_task(simulate_task(.50), main$full$folds)
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) saveRDS(list(main = main, centered = centered), args[1L])
