# Optional five-fold comparison at each starting fraction with the same held-out people.
# Run from this folder with RLHMMDDM 0.2.0 on the library path.
library(RLHMMDDM)
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[1L] else "cv-results"
stopifnot(dir.create(out))
folds <- 5L
for (b in c(.80,.50)) {
  set.seed(20261228)
  panel <- simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
    parameters = c(pi1 = .8, beta = .14, c = 1.7, b = b, tau = .1,
                   alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
  if (b == .80) stimuli <- panel$S_mat else stopifnot(identical(stimuli,panel$S_mat))
  print(b)
  fit <- cv_rl(panel,c("RL-HMM","RL-HMM-DDM"),folds=folds,seed=1235,
               history="joint",on_failure="stop")
  if (length(folds)>1L) stopifnot(identical(folds,fit$folds))
  folds <- fit$folds
  stopifnot(all(fit$fits$status=="converged"),all(fit$summary$n==6400))
  print(fit$summary)
  print(fit$fits[nzchar(fit$fits$flags),])
  saveRDS(fit,file.path(out,sprintf("cv-%.2f.rds",b)))
}
