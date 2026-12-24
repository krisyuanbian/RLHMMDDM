library(RLHMMDDM)
internal <- function(x) getFromNamespace(x,"RLHMMDDM")
set.seed(42)
d <- internal(".trials")(simulate_rlhmmddm(6L,12L, X = rep(0:1,3)))
p <- internal(".init")
e <- internal(".estep")(d,p,2,1L)
for (hmm in c(FALSE,TRUE)) {
  v <- if (hmm) p else p[c("alpha1","b","c","tau","beta")]
  g1 <- if (hmm) e$g1 else rep(1,length(d$T))
  obj <- internal(".ddm_loss")(d,2,1L,g1,if(hmm) e$g0 else NULL,TRUE)
  x <- internal(".encode")(v, d$minrt)
  analytic <- obj$gr(x)
  numeric_grad <- vapply(seq_along(x),function(i) {
    delta <- rep(0,length(x))
    delta[i] <- 1e-5
    (obj$fn(x+delta)-obj$fn(x-delta))/2e-5
  },0.0)
  stopifnot(max(abs(analytic-numeric_grad)/(1+abs(numeric_grad)))<1e-5)
}

# Independent checks of the exact hitting probability and the zero-drift limit.
v <- c(-30,-4,-1,-.001,0,.001,1,4,30)
m <- internal(".moments")(1.5,v,.32)
upper <- WienR::pWDM(t=rep(20,9),response=rep(2L,9),a=1.5,v=v,w=.32)$value
stopifnot(max(abs(upper-m$choice))<1e-7,
          abs(m$dt[5]-1.5^2*.32*.68)<1e-10,
          max(abs(m$dt-internal(".moments")(1.5,-v,.68)$dt))<1e-8)
