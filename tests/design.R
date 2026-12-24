library(RLHMMDDM)
same <- function(a,b,tol=1e-7) stopifnot(length(a)==length(b),max(abs(a-b))<tol)
fail <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(2026)
d <- simulate_rlhmmddm(16L,20L)
group <- rep(0:1,8)
x <- cbind(group=group,age=rep(0:3,each=4))
y <- cbind(group=group+20,age=40+8*x[,2])
a <- fit_rlhmmddm(d,X=x,maxit=6L)
b <- fit_rlhmmddm(d,X=y,maxit=6L)
same(a$history$logLik,b$history$logLik)
same(a$engaged,b$engaged)
same(b$engaged,rlhmm_posterior(d,coef(b),X=y)$engaged)
stopifnot(a$df==13L,identical(dim(transition_coef(a)),c(2L,3L)))
fail(rlhmm_posterior(d,coef(b),X=y[,2:1]))
fail(fit_rlhmmddm(d,X=cbind(group,again=group)))
fail(fit_rlhmmddm(d,X=matrix(NA_real_,16,2)))
fail(fit_rlhmmddm(d,X=array(0,c(16,20,2))))
fail(fit_rlhmmddm(d,X=data.frame(group=factor(group))))
fail(fit_rlhmmddm(d,start=list(beta=NULL)))
one <- fit_rlhmmddm(d,X=group,maxit=5L)
shift <- fit_rlhmmddm(d,X=group+20,maxit=5L)
same(one$engaged,shift$engaged)
same(shift$engaged,rlhmm_posterior(d,coef(shift),X=group+20)$engaged)
null <- fit_rlhmmddm(d,X=NULL,maxit=4L)
constant <- fit_rlhmmddm(d,X=rep(80,16),maxit=4L)
same(coef(null),coef(constant))
stopifnot(null$df==9L,ncol(transition_coef(null))==1L)
same(null$engaged,rlhmm_posterior(d,coef(null),X=NULL)$engaged)
same(null$engaged,rlhmm_posterior(d,coef(null)[-c(3,5)],X=NULL)$engaged)
df <- as.data.frame(x)
same(fit_rlhmmddm(d,X=df,maxit=6)$loglik,a$loglik)
design <- model.matrix(~factor(group)+age,df)
rownames(design) <- NULL
same(fit_rlhmmddm(d,X=design,maxit=6)$loglik,a$loglik)
# Long records and shuffled rows with alignment checks.
ii <- rep(1:16,20)
jj <- rep(1:20,each=16)
ix <- sample.int(length(ii))
v <- function(m) as.vector(m)[ix]
long <- rl_trials(ii[ix],jj[ix],v(d$T_mat),v(d$A_mat),v(d$S_mat),
                  v(d$R_mat),x[ii[ix],])
same(fit_rlhmmddm(long,maxit=6)$loglik,a$loglik,1e-5)
long$X <- long$X[16:1,]
fail(fit_rlhmmddm(long,maxit=1))
# Repeat covariates across transition times to recover the fixed design.
tv <- array(0,c(16,19,2),dimnames=list(NULL,NULL,colnames(x)))
for (j in 1:19) tv[,j,] <- x
same(rlhmm_posterior(d,coef(a),X=tv)$engaged,a$engaged)
tv[,,2] <- tv[,,2]+rep(1:19,each=16)
td <- simulate_rlhmmddm(16,20,X=tv,parameters=c(zeta02=.01,zeta12=-.02))
fit <- fit_rlhmmddm(td,maxit=4,n_starts=2)
stopifnot(fit$time_varying,nrow(fit$starts)==2L)
same(fit$engaged,predict(fit,td,type="engaged"))
stopifnot(identical(dim(predict(fit,td,type="transition")),c(16L,19L,2L)))
prior <- predict(fit,td,type="prior")
same(prior[,1],rep(coef(fit)[["pi1"]],16))
tr <- predict(fit,td,type="transition")
same(prior[,2],tr[,1,1]*(1-fit$filtered[,1])+tr[,1,2]*fit$filtered[,1])
td2 <- td
td2$T_mat[,5] <- td2$T_mat[,5]+.1
td2$A_mat[,5] <- 1-td2$A_mat[,5]
for(type in c("prior","choice","rt")) {
  z <- predict(fit,td,type=type)
  same(z[,1:5],predict(fit,td2,type=type)[,1:5])
  stopifnot(all(is.finite(z)),all(z>=0),type=="rt"||all(z<=1))
}
# Boundary roundoff and one-sided differences.
set.seed(1)
edge <- simulate_rlhmmddm(8,10)
for (b in c(.001,.999)) for(engine in c("analytic","numeric")) {
  h <- fit_rlhmmddm(edge,start=c(b=b),engine=engine,maxit=3L)
  stopifnot(is.finite(h$loglik))
}
fail(compare_models(a,b=fit))
bad <- edge
bad$T_mat <- bad$T_mat*1000
flag <- FALSE
invisible(withCallingHandlers(fit_rlhmmddm(bad,maxit=1L),warning=function(w) {
  flag <<- flag || grepl("milliseconds",conditionMessage(w))
  invokeRestart("muffleWarning")
}))
stopifnot(flag)
