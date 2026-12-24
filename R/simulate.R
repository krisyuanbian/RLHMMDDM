# Keep the Case I draw order (including the draws before the first trial).
simulate_rlhmmddm <- function(n = 100L, trials = 100L, parameters = NULL,
                              q0 = 2, stimulus = NULL, X = NULL,
                              reward = NULL) {
  n <- .scalar(n,"n",1,integer = TRUE)
  J <- .scalar(trials,"trials",1,integer = TRUE)
  if (is.null(stimulus)) {
    stimulus <- matrix(0,n,J)
    for (i in seq_len(n)) stimulus[i,] <- stats::rbinom(J,1,.5)
  }
  if (!is.numeric(stimulus) || !identical(dim(stimulus),c(n,J)) ||
      !all(stimulus %in% 0:1)) stop("stimulus must be an n by trials matrix of 0 and 1.")
  if (missing(X)) X <- stats::rbinom(n,1,.6)
  design <- .design(X,n,J,rownames(stimulus),colnames(stimulus))
  .check_columns(design$X,attr(parameters,"design",exact=TRUE))
  supplied <- !missing(q0)
  resolved <- .resolve_q0(parameters, q0, supplied)
  parameters <- resolved$p
  q0 <- resolved$q0
  q <- ncol(design$X)
  defaults <- .defaults(.truth,q)
  if (q==1L && !all(design$X %in% c(0,1))) defaults[c("zeta01","zeta11")] <- 0
  p <- .params(parameters,defaults)
  if (!q && any(p[c("zeta01","zeta11")]!=0))
    stop("Supply X when simulating with nonzero slopes.")
  if (is.null(reward)) reward <- function(a,s) {
    if (a != s) 0 else stats::rbinom(1,1,if (a == 0) .30 else .75)
  }
  if (!is.function(reward)) stop("reward must be a function of action and stimulus.")
  p01 <- stats::plogis(.linear(design$X,p,0))
  p11 <- stats::plogis(.linear(design$X,p,1))
  U <- A <- R <- tt <- matrix(0,n,J,dimnames = dimnames(stimulus))
  U[,1] <- stats::rbinom(n,1,p[["pi1"]])
  for (i in seq_len(n)) {
    Q <- diag(q0,2L)
    for (j in seq_len(J)) {
      k <- stimulus[i,j]+1L
      active <- U[i,j] == 1
      z <- Q[2L,k] - Q[1L,k]
      ta <- WienR::rWDM(N = 1L, a = if (active) p[["alpha1"]] else p[["alpha0"]],
                         w = if (active) p[["b"]] else .5,
                         v = if (active) p[["c"]]*z else 0, t0 = p[["tau"]],
                         method = "rs")
      a <- as.numeric(ta$response == "upper")
      r <- .scalar(reward(a,k-1L),"reward",0,1)
      tt[i,j] <- ta$q
      A[i,j] <- a
      R[i,j] <- r
      if (j < J) {
        Q[a+1L,k] <- Q[a+1L,k] + p[["beta"]]*(r-Q[a+1L,k])
        h <- if(design$varying) i+n*(j-1L) else i
        U[i,j+1L] <- stats::rbinom(1,1,if (active) p11[h] else p01[h])
      }
    }
  }
  list(T_mat = tt, S_mat = stimulus, A_mat = A, R_mat = R, U_mat = U, X = X)
}
