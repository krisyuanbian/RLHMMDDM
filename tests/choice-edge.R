library(RLHMMDDM)

# Only singular and false convergence may be reconsidered after a small
# finite score. A depleted iteration budget never passes this check.
accepted <- getFromNamespace(".choice_converged", "RLHMMDDM")
for (code in c(7, 8, 9, 10)) {
  opt <- list(convergence = 1L, message = sprintf("exit (%d)", code), objective = 100)
  stopifnot(accepted(opt, 1e-5) == (code %in% c(7, 8)),
            !accepted(opt, .01), !accepted(opt, Inf))
  opt$objective <- Inf
  stopifnot(!accepted(opt, 1e-5))
}

# The switching model can approach the ordinary policy when lapses
# vanish. In these panels its likelihood previously hit a numerical wall.
for (s in c(1008, 1019, 1026, 1027, 1029)) {
  set.seed(s)
  d <- simulate_rl(30, 60, "RL")
  f <- fit_rlhmm(d)
  p <- coef(f)[["pi1"]]
  stopifnot(f$converged, p > 0, p < 1, is.finite(f$starts$max_gradient),
            f$loglik >= fit_rl(d)$loglik - 1e-3,
            abs(sum(f$subject_loglik) - f$loglik) < 1e-8)
}
limited <- fit_rlhmm(d, maxit = 1L)
stopifnot(!limited$converged, limited$starts$max_gradient > 1e-3)

# The stay logit determines the initial distribution, including when
# a supplied start would round that probability to exactly one.
tied <- fit_rlhmm(d, initial_state = "stay", start = c(zeta10 = 100))
for (p in list(tied$initial, coef(tied)))
  stopifnot(p[["pi1"]] < 1, p[["pi1"]] == plogis(p[["zeta10"]]))

# Recreate one previously discarded participant bootstrap draw directly.
set.seed(8003)
d <- simulate_rl(30, 60, "RL-HMM",
  parameters = c(rho = 2, pi1 = .97, zeta00 = 0, zeta10 = 3.5))
set.seed(1)
for (i in seq_len(17L)) idx <- sample.int(30, 30, replace = TRUE)
draw <- lapply(d[c("A_mat", "S_mat", "R_mat")], function(m) m[idx, ])
fit <- fit_rlhmm(draw)
stopifnot(fit$converged, mean(fit$engaged) > .99,
          "state occupancy below 1%" %in% diagnostics(fit)$flags)
