library(RLHMMDDM)
internal <- function(x) getFromNamespace(x, "RLHMMDDM")
set.seed(4012)
e <- .8
panel <- simulate_rlhmmddm(16, 25, X = NULL,
  parameters = c(pi1 = e, zeta00 = qlogis(e), zeta10 = qlogis(e)))
d <- internal(".trials")(panel)
p <- c(lapse = .24, alpha0 = 1.2, alpha1 = 1.5, b = .47,
       c = 1.8, tau = .05, beta = .15)

# The direct marginal likelihood and the HMM with identical transition
# rows must agree for every participant, including at the first trial.
for (free in c(FALSE, TRUE)) {
  theta <- if (free) c(p, q0 = 1.7) else p
  prob <- 1 - theta[["lapse"]]
  hmm <- c(pi1 = prob, zeta00 = qlogis(prob), zeta10 = qlogis(prob), theta[-1L])
  post <- rlhmm_posterior(panel, hmm)
  mix <- internal(".lapse_ddm_terms")(d, theta, 2)
  stopifnot(max(abs(post$subject_loglik - mix$subject_loglik)) < 1e-10,
            max(abs(as.vector(post$engaged) - mix$g1)) < 1e-10)

  # Compare the analytic score with derivatives of the marginal objective.
  loss <- internal(".lapse_ddm_loss")(d, 2)
  x <- c(lapse = qlogis(theta[["lapse"]]), internal(".encode")(theta, d$minrt))
  score <- loss$gr(x)
  fd <- vapply(seq_along(x), function(i) {
    step <- numeric(length(x))
    step[i] <- 1e-5
    (loss$fn(x + step) - loss$fn(x - step)) / 2e-5
  }, numeric(1))
  stopifnot(abs(loss$fn(x) + mix$loglik) < 1e-10,
            max(abs(score - fd) / (1 + abs(fd))) < 1e-5)
}
m <- fit_rlddm(panel, lapse = TRUE)
m_num <- fit_rlddm(panel, lapse = TRUE, engine = "numeric")
m_free <- fit_rlddm(panel, lapse = TRUE, estimate_q0 = TRUE)
stopifnot(m$converged, m_num$converged, m_free$converged,
          m$model == "RL-lapse-DDM", is.null(m$engaged), m$df == 7L,
          m_free$df == 8L, m_free$q0 > 0,
          abs(m$loglik - m_num$loglik) < 1e-4,
          abs(sum(m$subject_loglik) - m$loglik) < 1e-10,
          m_free$loglik >= m$loglik - 1e-5)
short <- fit_rlddm(panel, lapse = TRUE, maxit = 2L)
stopifnot(!short$converged, !diagnostics(short)$converged)
for (v in c(-1, 0, 1, 1.5)) {
  bad <- try(fit_rlddm(panel, lapse = TRUE, start = c(lapse = v)), silent = TRUE)
  stopifnot(inherits(bad, "try-error"))
}

# Prior weights for forecasts are constant, irrespective of the RT history.
p <- coef(m)
q <- predict(m, panel, "q")$contrast
e <- 1 - p[["lapse"]]
z <- internal(".moments")(p[["alpha1"]], p[["c"]] * as.vector(q), p[["b"]])
choice <- e * z$choice + (1-e) / 2
rt <- p[["tau"]] + e * z$dt + (1-e) * p[["alpha0"]]^2 / 4
stopifnot(max(abs(predict(m, panel, "choice") - choice)) < 1e-12,
          max(abs(predict(m, panel, "rt") - rt)) < 1e-12)
res <- bootstrap_rlhmmddm(m, panel, B = 2L, seed = 83, start = "fitted")
stopifnot(res$successful == 2L, "lapse" %in% colnames(res$coefficients))
