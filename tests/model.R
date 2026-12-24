library(RLHMMDDM)
close_enough <- function(x,y,tol=1e-9) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            max(abs(x-y)) < tol)
}
err <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))

# Tiny exact example. Both actions, repeated stimuli and fractional rewards.
d <- list(T_mat = matrix(c(.35,.53,.48,.62),1),
          A_mat = matrix(c(1,0,0,1),1), S_mat = matrix(c(1,1,0,1),1),
          R_mat = matrix(c(.4,0,1,0),1), X = 1)
p <- c(pi1=.72,zeta00=-.55,zeta01=-.3,zeta10=1.1,zeta11=.7,
       alpha0=1,alpha1=1.4,b=.57,c=1.3,tau=.09,beta=.25)
post <- rlhmm_posterior(d,p)
# Hand-derived Q contrasts. The current reward can affect only later trials.
z <- c(2,1.6,-2,1.6)
eta <- cbind(WienR::dWDM(as.vector(d$T_mat), as.vector(d$A_mat)+1,1,0,.5,.09)$value,
             WienR::dWDM(as.vector(d$T_mat),as.vector(d$A_mat)+1,1.4,z*1.3,.57,.09)$value)
P <- cbind(1-plogis(c(-.85,1.8)),plogis(c(-.85,1.8)))
paths <- as.matrix(expand.grid(rep(list(0:1),4)))
weights <- apply(paths,1,function(u) {
  prod(eta[cbind(1:4,u+1)]) * c(.28,.72)[u[1]+1] *
    prod(P[cbind(u[1:3]+1,u[2:4]+1)])
})
w <- weights/sum(weights)
exact <- colSums(paths*w)
counts <- t(apply(paths,1,function(u) tabulate(1+2*u[1:3]+u[2:4],nbins=4)))
close_enough(post$engaged, matrix(exact,1))
close_enough(post$loglik, log(sum(weights)))
close_enough(post$transitions, matrix(colSums(counts*w),1))
close_enough(post$filtered[1,4],exact[4])
# Two covariates. Compare both static and trial-varying transitions with
# all sixteen latent paths including a direct check of the transition order.
xx <- cbind(group=c(0,1,0,1),age=c(-2,1,2,-1))
md <- lapply(d[1:4],function(m) m[rep(1L,4L),,drop=FALSE])
mp <- c(p,zeta02=.4,zeta12=-.55)
tv <- array(rep(xx,each=1L),c(4L,2L,3L))
tv <- aperm(tv,c(1,3,2))
tv[,2,2] <- tv[,2,2]+1
tv[,3,1] <- 1-tv[,3,1]
for (dynamic in c(FALSE,TRUE)) {
  md$X <- if(dynamic) tv else xx
  ms <- rlhmm_posterior(md,mp)
  for(i in 1:4) {
    mats <- lapply(1:3,function(j) {
      x <- if(dynamic) tv[i,j,] else xx[i,]
      prob <- plogis(c(-.55,1.1)+c(-.3,.7)*x[1]+c(.4,-.55)*x[2])
      cbind(1-prob,prob)
    })
    ww <- apply(paths,1,function(u) {
      c(.28,.72)[1+u[1]]*prod(eta[cbind(1:4,u+1)])*
        prod(vapply(1:3,function(j) mats[[j]][u[j]+1,u[j+1]+1],0))
    })
    close_enough(ms$subject_loglik[i],log(sum(ww)))
    close_enough(ms$engaged[i,],colSums(paths*ww)/sum(ww))
    close_enough(ms$transitions[i,],colSums(counts*ww)/sum(ww))
  }
}
d1 <- lapply(d,function(x) if (is.matrix(x)) x[,1,drop=FALSE] else x)
s1 <- rlhmm_posterior(d1,p)
close_enough(s1$engaged,post$filtered[,1])
stopifnot(sum(s1$transitions)==0)
d2 <- d
d2$R_mat[1,4] <- 1
close_enough(rlhmm_posterior(d2,p)$engaged, post$engaged)
d2$T_mat[1,4] <- .85
close_enough(rlhmm_posterior(d2,p)$filtered[,1:3],post$filtered[,1:3])
stopifnot(all(is.finite(rlhmm_posterior(d,replace(p,"pi1",1))$engaged)))
d2 <- d
d2$A_mat[1,2] <- NA
err(rlhmm_posterior(d2,p))
d2 <- d
d2$R_mat <- matrix(0,4,1)
err(fit_rlhmmddm(d2))
err(rlhmm_posterior(d,replace(p,"tau",.4)))
err(rl_trials(1:2,c(1,2),1:2,1:2,1:2,1:2))
err(rl_trials(c(1,1),c(1,1),c(.5,.6),0:1,0:1,0:1))
err(rl_trials(c(1,1),1:2,c(.5,.6),0:1,0:1,0:1,0:1))
panel <- rl_trials(c("B","A","A","B"),c(2,1,2,1),c(.5,.4,.6,.7),
                   c(0,1,1,0),c(1,1,0,0),c(0,1,0,1),c(1,0,0,1))
close_enough(panel$T_mat,matrix(c(.7,.4,.5,.6),2))
close_enough(panel$X,c(1,0))
smallfit <- fit_rlhmmddm(panel,maxit=1L)
stopifnot(identical(dim(smallfit$engaged),c(2L,2L)))
set.seed(12)
sim <- simulate_rlhmmddm(10,12,X=rep(0:1,5))
fit <- fit_rlhmmddm(sim,maxit=4)
check <- rlhmm_posterior(sim,coef(fit))
close_enough(check$engaged,fit$engaged)
close_enough(check$loglik,as.numeric(logLik(fit)))
stopifnot(all(diff(fit$history$logLik) >= -1e-7),nobs(fit)==120L,
          all(fit$engaged>=0 & fit$engaged<=1+1e-12))
close_enough(rowSums(fit$transitions),rep(11,10))
sim$X <- NULL
fixed <- fit_rlhmmddm(sim,maxit=2)
stopifnot(fixed$df==9L, all(coef(fixed)[c("zeta01","zeta11")]==0))
one <- fit_rlddm(sim,maxit=5)
stopifnot(is.finite(as.numeric(logLik(one))), length(coef(one))==5L)
err(plot_engagement(one))
fit_a <- fit_rlhmmddm(sim,maxit=1,engine="analytic")
fit_n <- fit_rlhmmddm(sim,maxit=1,engine="numeric")
close_enough(as.numeric(logLik(fit_a)),as.numeric(logLik(fit_n)),.05)
