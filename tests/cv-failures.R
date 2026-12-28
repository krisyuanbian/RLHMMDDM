library(RLHMMDDM)
set.seed(1)
d <- simulate_rl(12, 20, "RL-HMM")
d$X <- rep(1, 12)
same <- function(a,b) stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9)))
same(coef(fit_rlhmm(d,initial_state = "stay")),
     coef(fit_rlhmm(d,X = NULL,initial_state = "stay")))
cv <- cv_rl(d, "RL-HMM", folds = 3L)
stopifnot(all(cv$fits$status == "converged"), cv$summary$n == 240L)
d$X <- NULL
same(cv$predictions, cv_rl(d,"RL-HMM",folds = cv$folds)$predictions)

# Loss of variation in one training set cannot silently remove a
# predictor. Preserve the complete comparator and the successful folds.
set.seed(904)
d <- simulate_rl(20, 30, "RL-HMM", parameters = c(
    pi1 = .9, zeta00 = qlogis(.18), zeta10 = qlogis(.9), rho = 2, beta = .15))
d$X <- c(1, rep(0,19))
id <- rep_len(1:4,20)
warn <- character()
cv <- withCallingHandlers(cv_rl(d,c("RL","RL-HMM"),folds=id), warning=function(w) {
  warn <<- c(warn,conditionMessage(w))
  invokeRestart("muffleWarning")
})
stopifnot(length(warn) == 1L, grepl("fold 1", warn, fixed=TRUE),
          identical(cv$incomplete,"RL-HMM"), nrow(cv$fits)==8L,
          identical(cv$summary$model,"RL"), cv$summary$n==600L,
          all(cv$predictions$model=="RL"), all(cv$calibration$model=="RL"),
          all(cv$partial_predictions$model=="RL-HMM"),
          nrow(cv$partial_predictions)==450L,
          !any(cv$partial_predictions$fold==1L))
same(cv$summary, cv_rl(d,"RL",folds=id)$summary)

# A genuinely unfinished fit remains ineligible, even with partial returns.
set.seed(82)
d <- simulate_rlhmmddm(24L,24L,X=NULL)
bad <- list(unfinished = list(model="RL-HMM-DDM",maxit=1L,tol=1e-12))
z <- suppressWarnings(cv_rl(d,bad,folds=2L))
stopifnot(all(z$fits$status == "failed"), all(grepl("did not converge",z$fits$flags)),
          !nrow(z$summary), !nrow(z$predictions), !nrow(z$partial_predictions),
          inherits(try(plot(z),silent=TRUE),"try-error"))
mixed <- suppressWarnings(cv_rl(d,c(bad,list(base=list(model="RL"))),folds=z$folds))
stopifnot(identical(mixed$summary$model,"base"), nrow(mixed$fits)==4L,
          sum(mixed$fits$status=="failed")==2L)
d$X <- rep(1,24)
same(coef(fit_rlhmmddm(d,maxit=2,initial_state="stay")),
     coef(fit_rlhmmddm(d,maxit=2,X=NULL,initial_state="stay")))
