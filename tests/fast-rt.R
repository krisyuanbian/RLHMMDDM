library(RLHMMDDM)
set.seed(4012)
d <- simulate_rlhmmddm(16, 25, X = NULL)
fit <- fit_rlhmmddm(d, maxit = 300L)
stopifnot(fit$converged)
tau <- coef(fit)[["tau"]]
evaluate <- function(test, warn) {
  messages <- character()
  out <- withCallingHandlers(
    predictive_diagnostics(fit, test, history = "joint"),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(length(messages) == as.integer(warn),
            all(grepl("below_support", messages, fixed = TRUE)))
  out
}
same <- function(x, y) stopifnot(length(x) == length(y), max(abs(x-y)) < 1e-10)
clean <- evaluate(d, FALSE)
fast <- d
fast$T_mat[2,1] <- tau
mixed <- evaluate(fast, TRUE)
a <- mixed$predictions
b <- predictive_diagnostics(fit, fast)$predictions
stopifnot(identical(which(a$below_support), 2L),
          mixed$summary$below_support == 1L, a$rt[2] == tau,
          all(is.finite(a$p_action1)), all(is.finite(a$mean_rt)))
same(mixed$summary$rt_mae, mean(abs(a$mean_rt - a$rt)))
# Other participants keep joint filtering. The affected person uses the
# choice alone at trial one, then incorporates trial two's valid RT.
other <- a$participant != 2
same(a$p_action1[other], clean$predictions$p_action1[other])
same(a$mean_rt[other], clean$predictions$mean_rt[other])
first <- !other & a$trial <= 2
same(a$p_action1[first], b$p_action1[first])
same(a$mean_rt[first], b$mean_rt[first])
stopifnot(any(abs(a$p_action1[!other] - b$p_action1[!other]) > 1e-6))
# Likelihood evaluation and direct prediction retain strict support checks.
stopifnot(inherits(try(predict(fit, fast, "prior"), silent = TRUE), "try-error"),
          inherits(try(rlhmm_posterior(fast, coef(fit)), silent = TRUE), "try-error"))

# An unsupported last response never enters the next-state filter.
last <- d
last$T_mat[3,25] <- tau/2
end <- evaluate(last, FALSE)
same(end$predictions$p_action1, clean$predictions$p_action1)
same(end$predictions$mean_rt, clean$predictions$mean_rt)
stopifnot(end$summary$below_support == 1L)

# If every update uses the choice alone, both histories must agree.
fast$T_mat[] <- tau/2
all_fast <- evaluate(fast, TRUE)
stopifnot(all_fast$summary$below_support == length(fast$T_mat))
same(all_fast$predictions$p_action1, b$p_action1)
same(all_fast$predictions$mean_rt, b$mean_rt)

# The original row number differs from the participant's row within a fold.
set.seed(4001)
panel <- simulate_rl(30L, 40L, "RL-HMM-DDM")
panel$T_mat[9L,8L] <- .06
messages <- character()
cv <- withCallingHandlers(cv_rl(panel, "RL-HMM-DDM", folds = 2L, history = "joint"),
  warning = function(w) {
    messages <<- c(messages,conditionMessage(w))
    invokeRestart("muffleWarning")
  })
bad <- subset(cv$predictions, below_support)
stopifnot(all(cv$fits$status == "converged"), nrow(bad)==1L,
          bad$participant==9L, bad$trial==8L, bad$rt==.06,
          cv$summary$below_support==1L, length(messages)==1L,
          grepl("participant 9, trial 8", messages, fixed = TRUE))
