# A quick simulation check for all four transition designs.
# Increase B, n and J for a precision study. Nothing is written automatically.
library(RLHMMDDM)
args <- commandArgs(trailingOnly=TRUE)
B <- if(length(args)) as.integer(args[1]) else 4L
n <- if(length(args)>1L) as.integer(args[2]) else 24L
J <- if(length(args)>2L) as.integer(args[3]) else 40L
stopifnot(B>=1,n>=8,J>=3)
check_panel <- function(k,scenario) {
  set.seed(9000L + 10L*k + scenario)
  group <- rep(0:1,length.out=n)
  age <- as.numeric(scale(rnorm(n)))
  z <- array(0,c(n,J-1L,2L),dimnames=list(NULL,NULL,c("group","time")))
  z[,,1L] <- group
  z[,,2L] <- rep(seq(-1,1,length.out=J-1L),each=n)
  X <- switch(scenario,NULL,group,cbind(group=group,age=age),z)
  slopes <- switch(scenario,numeric(),c(zeta01=-.5,zeta11=1),
                    c(zeta01=-.5,zeta11=1,zeta02=.35,zeta12=.30),
                    c(zeta01=-.5,zeta11=1,zeta02=.35,zeta12=.30))
  truth <- c(pi1=.8,zeta00=-.5,zeta10=1,slopes,alpha0=1,alpha1=1.5,
             b=.6,c=2,tau=.1,beta=.05)
  d <- simulate_rlhmmddm(n,J,X=X,parameters=truth)
  m <- tryCatch(fit_rlhmmddm(d,maxit=200L),error=identity)
  ok <- !inherits(m,"error") && m$converged
  status <- if(inherits(m,"error")) conditionMessage(m) else m$status
  brier <- if(ok) mean((m$engaged-d$U_mat)^2) else NA_real_
  data.frame(scenario=c("intercept","vector","matrix","time")[scenario],
    replicate=k,status=status,brier=brier,parameter=names(truth),
    truth=as.numeric(truth),estimate=if(ok) as.numeric(coef(m)[names(truth)]) else NA_real_)
}
results <- do.call(rbind,lapply(seq_len(B),function(k)
  do.call(rbind,lapply(1:4,function(i) check_panel(k,i)))))
panels <- subset(results,parameter=="beta")
print(with(panels,table(scenario,status)))
good <- subset(results,status=="converged")
if (nrow(good)) {
  print(aggregate(brier~scenario,subset(good,parameter=="beta"),mean))
  good$error <- good$estimate-good$truth
  print(aggregate(error~scenario+parameter,good,
                  function(x) c(bias=mean(x),rmse=sqrt(mean(x^2)))))
}
if(any(panels$status!="converged")) message("Inspect all failed fits before interpreting summaries.")

plot_recovery <- function(results, parameter_name="beta") {
  use <- results[results$status=="converged" &
                 results$parameter==parameter_name,,drop=FALSE]
  if (!nrow(use)) stop("No usable estimates for that parameter.")
  boxplot(estimate-truth ~ scenario,data=use,
          ylab=paste(parameter_name,"estimate minus truth"),xlab="Transition design",
          col="#B4DAD6",border="#264A50")
  abline(h=0,lty=2,col="#9B4425")
  invisible(use)
}
if (interactive() && nrow(good)) plot_recovery(results)
