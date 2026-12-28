library(RLHMMDDM)
fun <- function(nm) getFromNamespace(nm, "RLHMMDDM")
same <- function(x,y) stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance=1e-8)))

set.seed(245)
d <- simulate_rl(24, 40, "RL-HMM", parameters = c(zeta10 = 2.1,
    pi1 = plogis(2.1), rho = 3.5, zeta00 = -1.9))

# Varying the stay logit also changes the first-trial likelihood.
panel <- fun(".trials")(d, rt = FALSE)
obj <- fun(".choice_loss")(panel, 2, initial_state = "stay")
x <- c(beta = qlogis(.14), rho = log(2.7), zeta00 = -.8, zeta10 = .9, q0 = log(1.5))
score <- obj$gr(x)
fd <- vapply(seq_along(x), function(k) {
  step <- numeric(length(x))
  step[k] <- 1e-5
  (obj$fn(x + step) - obj$fn(x - step)) / 2e-5
}, 0)
stopifnot(length(score) == length(x), max(abs(score-fd)/(1+abs(fd))) < 1e-6)

free <- fit_rlhmm(d)
fit <- fit_rlhmm(d, initial_state = "stay")
stopifnot(identical(free, fit_rlhmm(d, initial_state = "estimate")),
          free$df == fit$df + 1L, fit$df == 4L, fit$converged,
          summary(fit)$initial_state == "stay",
          abs(AIC(fit) - (8 - 2*fit$loglik)) < 1e-8)
m <- fit_rlhmm(d, initial_state = "stay", n_starts = 2, estimate_q0 = TRUE,
               start = c(pi1 = .35, zeta10 = 1.4))
same(m$initial[["pi1"]], plogis(1.4))
same(coef(m)[["pi1"]], plogis(coef(m)[["zeta10"]]))
stopifnot(m$df == 5L, all(is.finite(m$starts$logLik)))
fails <- function(x) inherits(try(x, silent = TRUE), "try-error")
stopifnot(fails(fit_rlhmm(d, initial_state = "stationary")),
          fails(fit_rlhmm(d, X = 1:24, initial_state = "stay")),
          fails(fit_rlhmm(d, X = array(1:24, c(24,39,1)), initial_state = "stay")))
same(coef(fit), coef(fit_rlhmm(d, X = array(1, c(24,39,1)), initial_state = "stay")))

# Participant resamples preserve the model restriction.
draws <- bootstrap_rlhmmddm(fit, d, B = 3, seed = 901, start = "fitted")
stopifnot(draws$successful == 3L)
same(draws$coefficients[,"pi1"], plogis(draws$coefficients[,"zeta10"]))

# Cross-validation must apply the restriction to each training fold.
v <- cv_rl(d, list(tied = list(model = "RL-HMM", initial_state = "stay")), folds = 3L)
hold <- which(v$folds == 2L)
rows <- function(i) lapply(d[c("A_mat", "S_mat", "R_mat")], function(x) x[i,,drop = FALSE])
manual <- fit_rlhmm(rows(-hold), initial_state = "stay")
prob <- predict(manual, rows(hold), "choice")
held <- subset(v$predictions, fold == 2L)
same(held$p_action1, prob[cbind(match(held$participant, hold), held$trial)])
