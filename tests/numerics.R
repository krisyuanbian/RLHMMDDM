library(RLHMMDDM)
internal <- function(name) getFromNamespace(name, "RLHMMDDM")

# The image and spectral first-passage expansions agree at this point
# despite a drift factor which makes the event extremely unlikely.
series <- function(t, a, v, w, images) {
  u <- t/a^2
  if (images) {
    y <- w + 2*(-10:10)
    base <- sum(y*exp(-y^2/(2*u))) / sqrt(2*pi*u^3)
  } else {
    k <- 1:30
    base <- pi*sum(k*sin(k*pi*w)*exp(-k^2*pi^2*u/2))
  }
  log(base) - 2*log(a) - v*a*w - v^2*t/2
}
a <- 2.9369
w <- .86398
t <- 1.0105
tau <- .11
for (v in c(5.6608, 15, 42)) {
  expected <- series(t, a, v, w, TRUE)
  spectral <- series(t, a, v, w, FALSE)
  # Reflect both action and drift for the upper boundary.
  for (action in 0:1) {
    m <- function(z) matrix(z, 1, 1)
    data <- list(T_mat=m(t+tau), A_mat=m(action), S_mat=m(1-action), R_mat=m(0))
    d <- internal(".trials")(data)
    b <- if (action == 0) w else 1-w
    drift <- if (action == 0) v else -v
    got <- internal(".wiener")(d, a, drift, b, tau, 1L)
    stopifnot(abs(got-expected) < 1e-10, abs(got-spectral) < 1e-10)
    # Check the analytic score even when exp(log density) underflows.
    p <- c(alpha1=a, b=b, c=v/2, tau=tau, beta=.2)
    obj <- internal(".ddm_loss")(d, 2, 1L, 1)
    x <- internal(".encode")(p, d$minrt)
    approx <- vapply(seq_along(x), function(i) {
      dx <- numeric(length(x))
      dx[i] <- 1e-5
      (obj$fn(x+dx) - obj$fn(x-dx))/2e-5
    }, 0)
    stopifnot(abs(obj$fn(x)+expected) < 1e-10,
              max(abs(obj$gr(x)-approx)/(1+abs(approx))) < 1e-6)
  }
}

# Exact two-state smoothing with posterior odds beyond the floating
# point range. The score must remain finite without clipping.
set.seed(3)
d <- simulate_rlhmmddm(10, 60, X = NULL,
  parameters = c(zeta00=-4, zeta10=4, alpha0=.6, alpha1=2.5, c=3))
fit <- fit_rlhmmddm(d, X=NULL, maxit=2, start=c(zeta00=-4,zeta10=4))
post <- rlhmm_posterior(d, coef(fit), fit$q0)
stopifnot(all(fit$engaged >= 0 & fit$engaged <= 1),
          all(is.finite(rowMeans(fit$smoothed_log_odds))),
          identical(fit$smoothed_log_odds, predict(fit, type="smoothed_log_odds")),
          identical(post$smoothed_log_odds, predict(fit, d, "smoothed_log_odds")),
          max(abs(plogis(post$smoothed_log_odds)-post$engaged)) < 1e-14)
p <- coef(fit)
p["pi1"] <- .5
extreme <- internal(".smooth")(internal(".trials")(d), p,
                 rep(c(-1000,0),300), rep(c(0,-1000),300))
stopifnot(all(abs(extreme$smoothed_log_odds)>900),
          all(is.finite(extreme$smoothed_log_odds)),
          all(extreme$g1 >= 0 & extreme$g1 <= 1),
          all(abs(extreme$g0 + extreme$g1 - 1) < 1e-14),
          max(abs(rowSums(extreme$counts)-59)) < 1e-10)

fast <- d
fast$T_mat[2,5] <- p[["tau"]]
for (type in c("q", "transition"))
  stopifnot(identical(predict(fit, d, type), predict(fit, fast, type)))
for (type in c("choice", "prior", "rt", "filtered", "engaged", "smoothed_log_odds")) {
  msg <- tryCatch(predict(fit, fast, type), error = conditionMessage)
  stopifnot(is.character(msg), grepl("participant 2.*trial 5", msg))
}
fast <- d
fast$T_mat[1,60] <- p[["tau"]]
for (type in c("choice", "prior", "rt"))
  stopifnot(identical(predict(fit, d, type), predict(fit, fast, type)))
one <- fit_rlddm(d, maxit=3)
fast$T_mat[2,5] <- .5*coef(one)[["tau"]]
for (type in c("choice", "rt", "q"))
  stopifnot(identical(predict(one, d, type), predict(one, fast, type)))
