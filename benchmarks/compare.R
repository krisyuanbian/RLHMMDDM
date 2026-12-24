# Usage: Rscript benchmarks/compare.R path/to/paper_scripts [path/to/RLDDM]
# Run only against trusted R sources. The original run.R is never executed.
library(RLHMMDDM)
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Supply the folder containing the three original function files.")
ref <- new.env(parent=globalenv())
for (f in c("help_funcs.R","simulation_funcs.R","RL_HMM_DDM_algo.R")) {
  target <- file.path(args[1L],f)
  if (f=="simulation_funcs.R" && !file.exists(target))
    target <- file.path(args[1L],"simulation_funcs(5).R")
  sys.source(target,envir=ref)
}
init <- c(pi1=.75,zeta00=-.2,zeta01=-.2,zeta10=1.3,zeta11=1.3,
          alpha0=1.1,alpha1=1.6,b=.7,c=1.8,tau=.05,beta=.03)
set.seed(1235)
d <- simulate_rlhmmddm(100L,100L)
set.seed(1235)
S <- matrix(0,100,100);for(i in 1:100) S[i,]<-rbinom(100,1,.5)
old <- ref$gen_TA_multi(S,1,1.5,.6,2,.1,.05,-.5,-.5,1,1,2,.8,ref$reward_mechanism)
print(sapply(names(d), function(k)max(abs(d[[k]]-old[[k]]))))
stopifnot(isTRUE(all.equal(old,d)))
origest<-function(d) {
  p0 <- ref$fTA_U0_mat(d$T_mat,d$A_mat,d$S_mat,1.1,.05,1L)
  p1 <- ref$fTA_U1_mat(d$T_mat,d$A_mat,d$S_mat,d$R_mat,diag(2,2),1.6,.7,1.8,.05,.03,1L)
  tr <- ref$update_varphi(-.2,-.2,1.3,1.3,d$X)
  g <- p0; counts <- matrix(0,nrow(g),4L);ll<-0
  for(i in 1:nrow(p0)) {
    e<-cbind(p0[i,],p1[i,]);a<-ref$forward_pass(e,.75,tr[i,,]);b<-ref$backward_pass(e,tr[i,,])
    g[i,]<-ref$update_gamma(a$rho_mat,b$varpi_mat,a$digit_rho,b$digit_varpi)[,2]
    x<-ref$update_xi(a$rho_mat,b$varpi_mat,a$digit_rho,b$digit_varpi,e,tr[i,,])
    counts[i,]<-as.vector(t(apply(x,2:3,sum)))
    ll<-ll + log(sum(a$rho_mat[nrow(e),]))+a$digit_rho[nrow(e)]*log(10)
  }
  list(ll=ll,g=g,counts=counts)
}
newest<-function(d) rlhmm_posterior(d,init)
o<-origest(d);ne<-newest(d)
print(c(loglik=o$ll-ne$loglik,gamma=max(abs(o$g-ne$engaged)),xi=max(abs(o$counts-ne$transitions))))
stopifnot(abs(o$ll-ne$loglik)<1e-7, max(abs(o$g-ne$engaged))<1e-8,
          max(abs(o$counts-ne$transitions))<1e-7)
timing<-function(call,n) {sapply(1:n,function(i){start<-proc.time()[3]; call();unname(proc.time()[3]-start)})}
t1<-timing(function()origest(d),5)
t2<-timing(function()for(k in 1:10)newest(d),5)/10
print(t1);print(t2);print(median(t1)/median(t2))

args1 <- c(d[c("T_mat","A_mat","S_mat","R_mat","X")],list(q0=2),
           as.list(unname(init)),list(M_max=1L,cores=1L))
time_ref <- system.time(invisible(capture.output(
  original <- do.call(ref$EM_RL_HMM_DDM,args1))))
time_num <- system.time(batch <- do.call(EM_RL_HMM_DDM,args1))
time_ana <- system.time(fast <- fit_rlhmmddm(d,maxit=1L))
par0 <- unlist(original[names(init)])
par1 <- unlist(batch[names(init)])
print(rbind(original=par0,numeric=par1,analytic=coef(fast)))
print(c(original=time_ref[3],numeric=time_num[3],analytic=time_ana[3]))
print(c(numeric=max(abs(par0-par1)),analytic=max(abs(par0-coef(fast)))))
stopifnot(max(abs(par0-par1))<1e-4, max(abs(par0-coef(fast)))<1e-3,
          max(abs(batch$gamma[,,2]-rlhmm_posterior(d,par1)$engaged))<1e-10)
for(engine in c("analytic","numeric")){
  print(system.time(out <- fit_rlhmmddm(d,engine=engine)))
  print(out)
  print(tail(out$history))
}
if(length(args)>1L){
  plain <- new.env(parent=globalenv())
  for(f in list.files(file.path(args[2],"R"),pattern="[.]R$",full.names=TRUE))
    sys.source(f,envir=plain)
  set.seed(303)
  dd <- simulate_rlhmmddm(8,15)
  ar <- c(dd[c("T_mat","A_mat","S_mat","R_mat")],
          list(q0=2,alpha0=1.6,b0=.7,c0=1.8,tau0=.05,beta0=.03,cores=1))
  stopifnot(identical(formals(plain$RL_DDM),formals(RL_DDM)))
  print(system.time(old <- do.call(plain$RL_DDM,ar)))
  print(system.time(pkg <- do.call(RL_DDM,ar)))
  print(rbind(old=unlist(old),pkg=unlist(pkg),anal=coef(fit_rlddm(dd))))
  print(max(abs(unlist(old)-unlist(pkg))))
  stopifnot(identical(names(pkg),names(old)),max(abs(unlist(pkg)-unlist(old)))<1e-4)
}
print(sessionInfo())
