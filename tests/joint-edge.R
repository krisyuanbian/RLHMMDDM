library(RLHMMDDM)

# First training fold of the no-lapse example. A warm start near the ridge
# keeps this check quick while the lapse transition logit still drifts.
set.seed(5005)
panel <- simulate_rl(30, 50, "RL-DDM")
train <- lapply(panel[c("A_mat", "R_mat", "T_mat", "S_mat")],
                function(x) x[-c(11,22,23,25,26,29), , drop = FALSE])
p <- c(pi1 = .999, zeta00 = 6.23, zeta10 = 6.105, alpha0 = .94,
       alpha1 = 1.574, b = .6092, c = 1.951, tau = .09667, beta = .04112)
short <- fit_rlhmmddm(train, start = p, maxit = 2L)
fit <- fit_rlhmmddm(train, start = p)
stopifnot(!short$converged, !short$boundary_convergence,
          fit$controls$maxit == 2000L, fit$converged, fit$boundary_convergence,
          mean(fit$engaged) > .99, fit$iterations >= 3L,
          "state occupancy below 2%" %in% diagnostics(fit)$flags)
ll <- tail(fit$history$logLik, 4)
stopifnot(all(diff(ll) >= 0), all(diff(ll) <= 1e-8 * (1 + abs(ll[-1]))),
          abs(fit$loglik - sum(fit$subject_loglik)) < 1e-9)

# Neither extreme rates at one design point nor small likelihood decreases
# qualify. An appreciable shift in the occupied state also rules it out.
boundary <- getFromNamespace(".boundary_step", "RLHMMDDM")
x <- matrix(c(0,1), 2, 1)
a <- c(p, zeta01 = 50, zeta11 = -50)
check <- function(g, gain, b = a)
  boundary(x, a, b, list(g1 = g, loglik = 200), gain, 1e-4)
stopifnot(check(.999, 0), !check(.5, 0), !check(.999, -1e-9),
          !check(.999, .01), !check(.999, 0, replace(a, "c", 2)),
          !check(.999, 0, replace(a, "zeta10", 5)))

# A minority state with 1.5% occupancy can have a drifting boundary.
# The majority state and all transition probabilities must still stabilize.
stopifnot(check(.985, 0, replace(a, "alpha0", 1.3)),
          !check(.985, 0, replace(a, "alpha1", 1.3)),
          check(.015, 0, replace(a, "alpha1", 1.3)),
          !check(.015, 0, replace(a, "alpha0", 1.3)),
          !check(.02, 0), !check(.98, 0),
          !check(.985, 0, replace(a, "zeta00", 1)),
          !check(.985, 0, replace(a, "tau", .12)))

# Participant contributions use the final fitted values and trial order.
set.seed(981)
d <- simulate_rl(8, 14, "RL-DDM")
for (estimate in c(FALSE, TRUE)) {
  m <- fit_rlddm(d, estimate_q0 = estimate)
  par <- coef(m)
  drift <- par[["c"]] * predict(m, d, "q")$contrast
  log_density <- WienR::dWDM(c(d$T_mat), c(d$A_mat)+1, par[["alpha1"]],
      c(drift), par[["b"]], par[["tau"]], precision = 1e-30)$logvalue
  expected <- rowSums(matrix(log_density, m$n, m$J))
  stopifnot(length(m$subject_loglik) == m$n,
            max(abs(m$subject_loglik - expected)) < 1e-9,
            abs(sum(m$subject_loglik) - m$loglik) < 1e-9)
}
