library(RLHMMDDM)
same <- function(x, y)
  stopifnot(length(x) == length(y), max(abs(x - y)) < 1e-10)

# Li et al. (2024) set initial engagement equal to the probability of
# staying engaged. Check the full forward recursion in probability space.
set.seed(904)
d <- simulate_rl(20L, 30L, model = "RL-HMM",
    parameters = c(pi1 = .9, zeta00 = qlogis(.18), zeta10 = qlogis(.9),
                   rho = 2, beta = .15))
fit <- fit_rlhmm(d, X = NULL, initial_state = "stay")
p <- coef(fit)
stopifnot(fit$converged, all(is.finite(p)), fit$df == 4L)
enter <- plogis(p[["zeta00"]])
stay <- plogis(p[["zeta10"]])
same(p[["pi1"]], stay)

prior <- filtered <- choice <- matrix(0, nrow(d$A_mat), ncol(d$A_mat))
for (i in seq_len(nrow(choice))) {
  q <- diag(fit$q0, 2L)
  w <- stay
  for (j in seq_len(ncol(choice))) {
    s <- d$S_mat[i,j] + 1L
    a <- d$A_mat[i,j] + 1L
    softmax <- plogis(p[["rho"]] * diff(q[,s]))
    prior[i,j] <- w
    choice[i,j] <- w * softmax + (1 - w) / 2
    mass <- if (a == 2L) w * softmax else w * (1 - softmax)
    filtered[i,j] <- mass / (mass + (1 - w) / 2)
    w <- filtered[i,j] * stay + (1 - filtered[i,j]) * enter
    q[a,s] <- q[a,s] + p[["beta"]] * (d$R_mat[i,j] - q[a,s])
  }
}
log_prob <- function(pr) rowSums(log(ifelse(d$A_mat == 1, pr, 1 - pr)))
same(predict(fit, d, "prior"), prior)
same(predict(fit, d, "choice"), choice)
same(fit$filtered, filtered)
same(fit$subject_loglik, log_prob(choice))

# With both transition rows and the initial distribution identical,
# forecasts recover static lapses even after a run of surprising choices.
static <- fit_rl(d, lapse = TRUE)
stopifnot(static$converged, fit$loglik > static$loglik, stay > enter)
nested <- fit
e <- 1 - coef(static)[["lapse"]]
nested$coefficients[c("beta", "rho")] <- coef(static)[c("beta", "rho")]
nested$coefficients[c("zeta00", "zeta10")] <- qlogis(e)
nested$coefficients["pi1"] <- e
pred <- predict(nested, d, "choice")
same(predict(nested, d, "prior"), matrix(e, nrow(pred), ncol(pred)))
same(pred, predict(static, d, "choice"))
same(log_prob(pred), static$subject_loglik)
