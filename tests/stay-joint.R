library(RLHMMDDM)
same <- function(x, y) stopifnot(length(x) == length(y), max(abs(x-y)) < 1e-9)

# Enumerate the four state paths for each two-trial sequence. Each person
# sees each stimulus once, so the value differences are exactly +/-2.
d <- list(T_mat = cbind(c(.3,.54,.4,.5), c(.42,.4,.6,.28)),
          S_mat = cbind(c(0,1,1,0), c(1,0,0,1)),
          A_mat = cbind(c(0,1,0,1), c(1,1,0,0)),
          R_mat = matrix(0, 4, 2))
p <- c(pi1 = .2, zeta00 = qlogis(.25), zeta10 = qlogis(.7),
       alpha0 = 1, alpha1 = 1.4, b = .55, c = 1.2, tau = .09)
rt <- c(d$T_mat)
a <- c(d$A_mat) + 1
v <- 2.4*(2*c(d$S_mat)-1)
f0 <- matrix(WienR::dWDM(rt, a, 1, 0, .5, .09, precision = 1e-20)$value, 4)
f1 <- matrix(WienR::dWDM(rt, a, 1.4, v, .55, .09, precision = 1e-20)$value, 4)
mass <- cbind(.3*.75*f0[,1]*f0[,2], .3*.25*f0[,1]*f1[,2],
              .7*.30*f1[,1]*f0[,2], .7*.70*f1[,1]*f1[,2])
w <- mass / rowSums(mass)
first <- sum(w[,3:4])
expected <- (first + sum(w[,4])) / (nrow(w) + first)
for (engine in c("analytic", "numeric")) {
  fit <- fit_rlhmmddm(d, start = p, maxit = 1L, initial_state = "stay", engine = engine)
  same(fit$initial[["pi1"]], .7)
  same(fit$history$logLik[1], sum(log(rowSums(mass))))
  same(coef(fit)[["pi1"]], expected)
  same(plogis(coef(fit)[["zeta10"]]), expected)
  same(plogis(coef(fit)[["zeta00"]]), sum(w[,2])/sum(w[,1:2]))
  same(rowSums(fit$transitions), rep(1, 4))
  same(fit$loglik, rlhmm_posterior(d, coef(fit))$loglik)
  stopifnot(fit$iterations == 1L, attr(logLik(fit), "df") == 8L,
            summary(fit)$initial_state == "stay")
}

# Free initial engagement remains the default and older fits still print.
free <- fit_rlhmmddm(d, start = p, maxit = 1L)
stopifnot(free$df == 9L, identical(free, fit_rlhmmddm(
  d, start = p, maxit = 1L, initial_state = "estimate")))
free$initial_state <- NULL
stopifnot(summary(free)$initial_state == "estimate", length(capture.output(print(free))) > 0L)
stopifnot(inherits(try(fit_rlhmmddm(d, X = 1:4, initial_state = "stay"),
                       silent = TRUE), "try-error"))

set.seed(485)
panel <- simulate_rlhmmddm(8L, 12L, X = NULL)
panel$S_mat[1,1:2] <- 1
panel$R_mat[1,1] <- 1
m <- fit_rlhmmddm(panel, initial_state = "stay", estimate_q0 = TRUE,
                  n_starts = 2L, maxit = 4L)
same(coef(m)[["pi1"]], plogis(coef(m)[["zeta10"]]))
same(m$loglik, rlhmm_posterior(panel, coef(m))$loglik)
stopifnot(m$df == 9L, all(is.finite(m$starts$logLik)),
          all(diff(m$history$logLik) >= -1e-7))
