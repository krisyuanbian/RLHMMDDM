library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(14L, 20L)
fit <- fit_rlhmmddm(d, maxit = 300L)
stopifnot(fit$converged, identical(fit$initial[["beta"]], .03),
          identical(diagnostics(fit), fit$diagnostics),
          any(grepl("RL-HMM-DDM", capture.output(print(fit)))))
m <- rlhmm_metrics(fit, d)
same <- function(x, y) stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8)))
same(m$participant$engagement, rowMeans(fit$smoothed_log_odds))
same(m$engagement_rate, colMeans(fit$engaged))
stopifnot(all(m$state == (fit$engaged >= .5)))
for (i in seq_len(nrow(d$T_mat))) {
  for (k in 0:1) {
    rt <- d$T_mat[i, m$state[i,] == k]
    avg <- if (k) m$participant$rt_engaged[i] else m$participant$rt_lapsed[i]
    if (length(rt)) same(avg,mean(rt)) else stopifnot(is.na(avg))
  }
}
# First-trial choice probability given RT, calculated for both possible actions.
p <- coef(fit)
v <- p[["c"]] * fit$q0 * (2*d$S_mat[,1] - 1)
dens <- function(boundary) WienR::dWDM(d$T_mat[,1], rep(boundary, length(v)),
    a = p[["alpha1"]], v = v, w = p[["b"]], t0 = p[["tau"]], precision = 1e-30)$value
upper <- dens(2L)
lower <- dens(1L)
same(m$p_action1_engaged[,1], upper / (upper + lower))
same(m$p_observed, ifelse(d$A_mat == 1L, m$p_action1, 1 - m$p_action1))
stopifnot(all(m$p_action1[m$state == 0] == .5),
          all(m$action == (m$p_action1 >= .5)),
          all(m$eq8_indicator == (m$p_observed >= .5)))
# A one-trial participant must have one empty state.
one <- lapply(d[1:4], function(x) x[,1,drop = FALSE])
one$X <- d$X
person <- rlhmm_metrics(fit, one)$participant
stopifnot(all(xor(is.na(person$rt_engaged), is.na(person$rt_lapsed))))

set.seed(21)
u <- fit_rlddm(d, start = c(beta = .06), maxit = 300L)
stopifnot(u$converged, u$initial[["beta"]] == .06, u$controls$maxit == 300L)
rng <- .Random.seed
b <- suppressWarnings(bootstrap_rlhmmddm(u, d, B = 4, seed = 72,
               start = "fitted", interval = "normal", level = .9))
stopifnot(identical(rng, .Random.seed), b$successful >= 2)
same(b$summary$upper, b$summary$estimate + qnorm(.95) * b$summary$se)
same(b$summary$lower, b$summary$estimate - qnorm(.95) * b$summary$se)
o <- suppressWarnings(bootstrap_rlhmmddm(u, d, B = 4, seed = 72, start = "original"))
stopifnot(identical(o$indices, b$indices), o$successful >= 2L)
for (run in list(o,b)) {
  j <- which(run$valid)[1L]
  draw <- lapply(d[1:4], function(x) x[run$indices[j,],,drop = FALSE])
  start <- if (run$start == "fitted") coef(u) else u$initial
  check <- fit_rlddm(draw, start = start, maxit = 300L)
  same(run$coefficients[j,], coef(check))
}

# Exercise rejected steps and failed starts deterministically in local copies.
# No package bindings are changed.
em <- getFromNamespace(".run_em", "RLHMMDDM")
step <- getFromNamespace(".estep", "RLHMMDDM")
panel <- getFromNamespace(".trials", "RLHMMDDM")(d)
reject <- local({
  count <- 0L
  function(...) {
    z <- step(...)
    count <<- count + 1L
    if (count == 2L) z$loglik <- z$loglik - 1e8
    z
  }
})
environment(em) <- list2env(list(.estep = reject), parent = environment(em))
rejected <- em(panel, p, 2, 2L, 1e-4, 3L, 1L, "analytic", FALSE)
stopifnot(rejected$status == "likelihood decrease rejected", rejected$iterations == 0,
          identical(coef(rejected), p), nrow(rejected$history) == 1L)
trial_fit <- fit_rlhmmddm
attempt <- getFromNamespace(".run_em", "RLHMMDDM")
retry <- local({
  count <- 0L
  function(...) {
    count <<- count + 1L
    if (count == 1L) stop("test failure")
    attempt(...)
  }
})
environment(trial_fit) <- list2env(list(.run_em = retry), parent = environment(trial_fit))
result <- trial_fit(d, n_starts = 2, maxit = 1)
stopifnot(result$selected_start == 2L, result$starts$status[1L] == "test failure",
          is.na(result$starts$logLik[1L]), is.finite(result$starts$logLik[2L]))
