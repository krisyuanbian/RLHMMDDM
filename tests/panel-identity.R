library(RLHMMDDM)
fails <- function(x) inherits(try(x, silent = TRUE), "try-error")
# The same panel may have different transition designs and numeric storage.
set.seed(904)
d <- simulate_rl(20, 30, "RL-HMM", parameters = c(
  pi1 = .9, zeta00 = qlogis(.18), zeta10 = qlogis(.9), rho = 2, beta = .15))
a <- fit_rl(d)
d2 <- d
storage.mode(d2$A_mat) <- "integer"
storage.mode(d2$S_mat) <- "integer"
storage.mode(d2$R_mat) <- "integer"
d2$T_mat <- matrix(NA_real_,20,30)
d2$X <- rep(0:1,10)
b <- fit_rlhmm(d2)
stopifnot(a$converged,b$converged,nrow(compare_models(a,b)) == 2L,
          nrow(AIC(a,b)) == 2L, nrow(BIC(a,b)) == 2L)
for (field in c("S_mat","A_mat","R_mat")) {
  other <- d
  other[[field]][2,3] <- 1 - d[[field]][2,3]
  m <- fit_rl(other)
  stopifnot(fails(compare_models(a,m)),fails(AIC(a,m)),fails(BIC(a,m)))
}
# Even a last-trial change that leaves the likelihood unchanged matters.
other <- d
other$R_mat[1,30] <- 1-d$R_mat[1,30]
stopifnot(fails(bootstrap_rlhmmddm(a,other,B=2)),fails(AIC(a,fit_rl(other))))
old <- a
old$diagnostics$panel_id <- NULL
stopifnot(is.finite(AIC(old)), fails(compare_models(old,b)))

set.seed(1)
d <- simulate_rl(12,20,"RL-HMM-DDM")
joint <- fit_rlddm(d)
hmm <- fit_rlhmmddm(d)
stopifnot(identical(diagnostics(joint)$panel_id,diagnostics(hmm)$panel_id))
d$T_mat[2,10] <- d$T_mat[2,10] + .01
stopifnot(fails(AIC(joint,fit_rlddm(d))))

# Perfectly predictable choices can give a finite numerical stopping
# point but little information about an upper bound on sensitivity.
d$A_mat <- d$S_mat
d$R_mat[,] <- 1
m <- fit_rl(d, start = c(rho = 45))
stopifnot(any(grepl("large rho", diagnostics(m)$flags)),
          any(grepl("separation", diagnostics(m)$flags)))
