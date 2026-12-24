# Paired full-run comparison against the original function on a small panel.
library(RLHMMDDM)
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Supply the folder containing the three paper scripts.")
ref <- new.env(parent=globalenv())
for(f in c("help_funcs.R","simulation_funcs.R","RL_HMM_DDM_algo.R")){
  target <- file.path(args[1],f)
  if(f=="simulation_funcs.R" && !file.exists(target))
    target <- file.path(args[1],"simulation_funcs(5).R")
  sys.source(target,envir=ref)
}
set.seed(7741)
d <- simulate_rlhmmddm(10L,20L)
initial <- c(pi1=.75,zeta00=-.2,zeta01=-.2,zeta10=1.3,zeta11=1.3,
             alpha0=1.1,alpha1=1.6,b=.7,c=1.8,tau=.05,beta=.03)
arguments <- c(d[c("T_mat","A_mat","S_mat","R_mat","X")],list(q0=2),
               as.list(unname(initial)),list(M_max=100L,cores=1L))
print(system.time(protocol <- capture.output(old <- do.call(ref$EM_RL_HMM_DDM,arguments))))
print(tail(protocol))
print(system.time(num <- fit_rlhmmddm(d,engine="numeric")))
print(system.time(an <- fit_rlhmmddm(d)))
oldpar <- unlist(old[names(initial)])
print(rbind(original=oldpar,numeric=coef(num),analytic=coef(an)))
print(c(original=rlhmm_posterior(d,oldpar)$loglik,
        numeric=num$loglik, analytic=an$loglik))
print(c(num$status,an$status))
print(c(num$iterations,an$iterations))
