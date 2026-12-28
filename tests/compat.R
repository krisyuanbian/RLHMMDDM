library(RLHMMDDM)
set.seed(303)
x <- simulate_rlhmmddm(8L, 15L)
a <- x[c("T_mat","A_mat","S_mat","R_mat")]
one <- do.call(RL_DDM, c(a, list(q0 = 2, alpha0 = 1.6, b0 = .7, c0 = 1.8,
                                tau0 = .05, beta0 = .03)))
stopifnot(identical(formals(RL_DDM)$cores, 1L))
stopifnot(identical(names(one),c("alpha","b","c","tau","beta")),
          length(unlist(one)) == 5L, all(is.finite(unlist(one))))
two <- do.call(EM_RL_HMM_DDM, c(a, list(X = x$X, q0 = 2, pi10 = .75,
      zeta000 = -.2, zeta010 = -.2, zeta100 = 1.3, zeta110 = 1.3,
      alpha00 = 1.1, alpha10 = 1.6, b0 = .7, c0 = 1.8,
      tau0 = .05, beta0 = .03, M_max = 1, cores = 1L)))
p <- unlist(two[1:11])
g <- rlhmm_posterior(x, p)$engaged
stopifnot(identical(dim(two$gamma),c(8L,15L,2L)),
          max(abs(g-two$gamma[,,2L])) < 1e-10,
          max(abs(1-g-two$gamma[,,1L])) < 1e-10)
x$X <- NULL
p["zeta01"] <- 1
stopifnot(inherits(try(rlhmm_posterior(x,p),silent=TRUE),"try-error"))
