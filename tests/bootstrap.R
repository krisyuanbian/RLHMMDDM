library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(14L,20L)
f <- fit_rlhmmddm(d,maxit=300L)
stopifnot(f$converged)
rng <- .Random.seed
bs <- suppressWarnings(bootstrap_rlhmmddm(f,d,B=3,seed=1,keep_states=TRUE))
stopifnot(identical(rng,.Random.seed),bs$successful==sum(bs$valid),
          nrow(bs$indices)==3L,ncol(bs$indices)==14L,bs$successful>=2L,
          all(is.na(bs$coefficients[!bs$valid,,drop=FALSE])),
          max(abs(bs$summary$se-apply(bs$coefficients[bs$valid,,drop=FALSE],2,sd)))<1e-10)
i <- which(bs$valid)[1]
s <- lapply(d,function(x) if(is.matrix(x)) x[bs$indices[i,],,drop=FALSE] else x[bs$indices[i,]])
check <- rlhmm_posterior(s,bs$coefficients[i,])
stopifnot(max(abs(bs$engaged[[i]]-check$engaged))<1e-8)
bad <- suppressWarnings(bootstrap_rlhmmddm(f,d,B=2,seed=1,maxit=2))
stopifnot(!any(bad$valid),all(is.na(bad$summary$se)),all(is.na(bad$coefficients)))
