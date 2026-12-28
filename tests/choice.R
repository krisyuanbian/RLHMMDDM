library(RLHMMDDM)
getfun <- function(name) getFromNamespace(name, "RLHMMDDM")
same <- function(x, y, tol = 1e-8)
  stopifnot(length(x) == length(y), max(abs(x - y)) < tol)
fails <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))

# Enumerate all hidden sequences. One stimulus, learning rate 1/2,
# q0 = 2 and actions (0,1,0) give pre-choice differences -2,-1,-0.5.
toy <- list(A_mat = matrix(c(0,1,0),1), R_mat = matrix(c(0,1,1),1),
            S_mat = matrix(c(0,0,0),1))
e <- getfun(".choice_estep")
d <- getfun(".trials")(toy, rt = FALSE)
p <- c(beta = .5, rho = 1.5)
prob <- plogis(p[["rho"]] * c(2,-1,.5))
same(e(d,p,2)$loglik, sum(log(prob)))
same(e(d,c(p,lapse=.2),2)$loglik, sum(log(.8*prob + .1)))
tr <- rbind(c(.7,.3), c(.15,.85))
par <- c(p, pi1 = .6, zeta00 = qlogis(.3), zeta10 = qlogis(.85))
states <- as.matrix(expand.grid(0:1, 0:1, 0:1))
weight <- apply(states, 1L, function(s) {
  c(.4,.6)[s[1]+1] * tr[s[1]+1,s[2]+1] * tr[s[2]+1,s[3]+1] *
    prod(ifelse(s == 1, prob, .5))
})
h <- e(d,par,2)
same(h$loglik, log(sum(weight)))
same(h$g1, colSums(states * weight) / sum(weight))
# Equal transition rows and initial distribution recover independent lapses.
equal <- c(p, pi1 = .8, zeta00 = qlogis(.8), zeta10 = qlogis(.8))
same(e(d,equal,2)$loglik, e(d,c(p,lapse=.2),2)$loglik)

# Check the observed score, including both learning derivatives and
# participant-level or trial-varying transition predictors.
set.seed(152)
z <- simulate_rlhmmddm(18L, 24L, X = NULL)
z$T_mat <- NULL
x <- cbind(group = rep(0:1, 9L), age = rep(1:3, each = 6L))
for (design in list(NULL, x, array(runif(18*23*2), c(18,23,2)))) {
  z$X <- design
  d <- getfun(".trials")(z, rt = FALSE)
  obj <- getfun(".choice_loss")(d, 2)
  for (mode in c("RL", "RL-lapse", "RL-HMM")) {
    p <- c(getfun(".choice_defaults")(ncol(d$X), mode=="RL-HMM", mode=="RL-lapse"),
           q0 = 1.4)
    if (!ncol(d$X)) p <- p[!names(p) %in% c("zeta01","zeta11")]
    slopes <- grepl("^zeta", names(p))
  if (any(slopes)) p[slopes] <- seq(-1, 1, length.out = sum(slopes))
    a <- getfun(".choice_transform")(p)
    score <- obj$gr(a)
    fd <- vapply(seq_along(a), function(i) {
      dx <- numeric(length(a))
      dx[i] <- 1e-5
      (obj$fn(a + dx) - obj$fn(a - dx)) / 2e-5
    }, 0)
    stopifnot(max(abs(score - fd)/(1 + abs(fd))) < 1e-5)
  }
}
z$X <- NULL
f <- fit_rl(z)
u <- fit_rl(z, lapse = TRUE, n_starts = 2L)
h <- fit_rlhmm(z, n_starts = 2L)
stopifnot(f$df == 2L, u$df == 3L, h$df == 5L, nrow(h$starts) == 2L,
          all(is.finite(h$engaged)), is.null(u$engaged))
for (m in list(f,u,h)) {
  same(m$loglik, sum(m$subject_loglik))
  same(m$loglik, m$starts$logLik[m$selected_start])
  pred <- predict(m, z, "choice")
  same(m$subject_loglik, rowSums(log(ifelse(z$A_mat == 1, pred, 1 - pred))))
  same(m$loglik, e(getfun(".trials")(z, rt = FALSE), coef(m), m$q0)$loglik)
}
z$T_mat <- matrix(NA_real_, 18, 24)
same(coef(f), coef(fit_rl(z)))
same(coef(h), coef(fit_rlhmm(z, n_starts = 2L)))
z$X <- x
v <- fit_rlhmm(z, estimate_q0 = TRUE, maxit = 20)
stopifnot(v$df == 10L, v$q0 == coef(v)[["q0"]], v$q0 > 0)
same(v$loglik, e(getfun(".trials")(z, rt = FALSE), coef(v), 2)$loglik)
fails(fit_rl(z, start = c(rho = 0)))
fails(fit_rl(z, start = c(beta = 1)))
fails(fit_rl(z, lapse = TRUE, start = c(lapse = -1)))
fails(fit_rl(z, lapse = 1))
fails(fit_rlhmm(z, start = c(pi1 = 2)))
fails(fit_rlhmm(z, X = NULL, start = c(zeta01 = 1)))
z$R_mat[,] <- 0
fails(fit_rl(z, estimate_q0 = TRUE))

# A large initial gradient should not send sensitivity to the flat
# near-zero limit on the first step. The optimum beats a fair coin.
set.seed(2026)
ref <- simulate_rlhmmddm(24L, 24L, X = NULL,
    parameters = c(pi1=1, zeta10=8, alpha1=1, b=.5, c=1.2, beta=.23))
set.seed(82)
tr <- getfun(".resample")(ref, which(sample(rep_len(1:3, 24L)) != 1L))
check <- fit_rl(tr)
stopifnot(check$converged, check$loglik > -length(tr$A_mat)*log(2) + 10)
