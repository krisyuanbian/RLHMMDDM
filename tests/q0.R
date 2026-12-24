library(RLHMMDDM)
get_internal <- function(name) getFromNamespace(name, "RLHMMDDM")
fails <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
same <- function(x, y, tol = 1e-7)
  stopifnot(length(x) == length(y), max(abs(x - y)) < tol)

# Test the pre-trial contrast for one participant by hand.
simple <- list(T_mat = matrix(rep(.5, 4), 1), S_mat = matrix(c(0,0,1,0), 1),
               A_mat = matrix(c(0,1,1,0), 1), R_mat = matrix(c(1,0,0,1), 1))
d0 <- get_internal(".trials")(simple)
l <- get_internal(".learn")(d0, 2, .2, TRUE, TRUE)
same(l$z, c(-2, -1.8, 2, -1.8))
same(l$dz0, c(-1, -.8, 1, -.8))
same(l$dz, c(0, 1, 0, 1))

set.seed(852)
d <- simulate_rlhmmddm(16L, 24L, q0 = 1.5, X = rep(0:1, 8))
d$S_mat[1L, 1:2] <- 0
d$R_mat[1L, 1L] <- 1
fixed <- fit_rlhmmddm(d, maxit = 3L)
explicit <- fit_rlhmmddm(d, q0 = 2, estimate_q0 = FALSE, maxit = 3L)
same(coef(fixed), coef(explicit))
stopifnot(!"q0" %in% names(coef(fixed)), fixed$q0 == 2, fixed$df == 11L)
zero <- fit_rlddm(d, q0 = 0, maxit = 3L)
stopifnot(zero$q0 == 0, zero$df == 5L)
fails(fit_rlhmmddm(d, estimate_q0 = 1))
fails(fit_rlddm(d, q0 = 0, estimate_q0 = TRUE))
fails(fit_rlhmmddm(d, start = c(q0 = -1), estimate_q0 = TRUE))
blank <- d
blank$R_mat[,] <- 0
blank$R_mat[, ncol(blank$R_mat)] <- 1
fails(fit_rlhmmddm(blank, estimate_q0 = TRUE))
fails(fit_rlddm(blank, estimate_q0 = TRUE))
for (engine in c("analytic", "numeric")) {
  m <- fit_rlhmmddm(d, q0 = 1.2, maxit = 3L, estimate_q0 = TRUE,
                     engine = engine, n_starts = 2L)
  one <- fit_rlddm(d, q0 = 1.2, maxit = 6L, estimate_q0 = TRUE, engine = engine)
  stopifnot(m$df == 12L, one$df == 6L, m$q0 > 0, one$q0 > 0,
            m$q0 == coef(m)[["q0"]], one$q0 == coef(one)[["q0"]],
            m$q0 == m$starts$fitted_q0[m$selected_start])
  post <- rlhmm_posterior(d, coef(m))
  same(m$engaged, post$engaged)
  same(m$loglik, post$loglik)
  p <- coef(m)
  same(rlhmm_posterior(d, p, q0 = 1)$loglik,
       rlhmm_posterior(d, p[names(p) != "q0"], q0 = 1)$loglik)
  for (obj in list(m, one)) {
    same(summary(obj)$BIC, BIC(obj))
    q <- predict(obj, d, type = "q")
    same(q$contrast[, 1], (2*d$S_mat[, 1] - 1) * obj$q0)
    same(as.vector(q$contrast), get_internal(".learn")(get_internal(".trials")(d),
         obj$q0, coef(obj)[["beta"]])$z)
  }
}
set.seed(117)
u <- simulate_rlhmmddm(16L, 8L, X = d$X, parameters = p)
set.seed(117)
v <- simulate_rlhmmddm(16L, 8L, X = d$X,
  parameters = p[names(p) != "q0"], q0 = m$q0)
stopifnot(identical(u, v))

# Only the log(q0) coordinate changes, so the cache must refresh even
# though the learning rate stays fixed. Test both objective functions.
panel <- get_internal(".trials")(d)
p0 <- c(get_internal(".init"), q0 = 1.35)
e <- get_internal(".estep")(panel, p0, 2, 1L)
for (switching in c(FALSE, TRUE)) {
  p <- if (switching) p0 else p0[c("alpha1","b","c","tau","beta","q0")]
  w <- if (switching) e$g1 else rep(1, length(panel$T))
  obj <- get_internal(".ddm_loss")(panel, 2, 1L, w, if (switching) e$g0 else NULL, TRUE)
  x <- get_internal(".encode")(p, panel$minrt)
  score <- obj$gr(x)
  fd <- vapply(seq_along(x), function(i) {
    step <- numeric(length(x))
    step[i] <- 1e-5
    (obj$fn(x + step) - obj$fn(x - step)) / 2e-5
  }, numeric(1))
  stopifnot(max(abs(score - fd)/(1 + abs(fd))) < 1e-5)
}

# Use full fits for inference. Short optimizer runs above test API behavior
# and must not determine whether the bootstrap and comparison tests run.
set.seed(918)
sample_panel <- simulate_rlhmmddm(
  32L, 50L, q0 = 1.4, X = NULL,
  parameters = c(pi1 = 1, zeta10 = 40, beta = .18, c = 1.5, b = .52)
)
fixed_fit <- fit_rlddm(sample_panel, maxit = 300L)
free_fit <- fit_rlddm(sample_panel, estimate_q0 = TRUE, maxit = 300L)
stopifnot(fixed_fit$converged, free_fit$converged)
cmp <- compare_models(fixed = fixed_fit, estimated = free_fit)
stopifnot(identical(cmp$fit, c("fixed", "estimated")),
          identical(cmp$estimate_q0, c(FALSE, TRUE)),
          cmp$df[2] == cmp$df[1] + 1L)
same(cmp$BIC, c(BIC(fixed_fit), BIC(free_fit)))
same(cmp$AIC, c(AIC(fixed_fit), AIC(free_fit)))
same(cmp$q0, c(2, free_fit$q0))

boot <- suppressWarnings(bootstrap_rlhmmddm(
  free_fit, sample_panel, B = 3L, seed = 217, maxit = 300L
))
stopifnot("q0" %in% rownames(boot$summary),
          boot$summary["q0", "estimate"] == free_fit$q0,
          boot$successful >= 2L,
          !any(boot$status == "covariate variation lost"))
for (j in which(boot$valid)) {
  draw <- get_internal(".resample")(sample_panel, boot$indices[j, ])
  refit <- fit_rlddm(draw, q0 = free_fit$q0, estimate_q0 = TRUE,
                     maxit = 300L, engine = free_fit$engine)
  stopifnot(refit$converged)
  same(boot$coefficients[j, ], coef(refit))
}
same(boot$summary["q0", "se"], sd(boot$coefficients[boot$valid, "q0"]))
