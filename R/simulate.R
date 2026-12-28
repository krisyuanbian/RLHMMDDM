# Keep the Case I draw order (including the draws before the first trial).
simulate_rlhmmddm <- function(n = 100L, trials = 100L, parameters = NULL,
                              q0 = 2, stimulus = NULL, X = NULL,
                              reward = NULL) {
  .simulate_panel(n,trials,"RL-HMM-DDM",parameters,q0,stimulus,X,reward,
                  !missing(q0),missing(X))
}

simulate_rl <- function(n = 100L, trials = 100L,
                        model = c("RL","RL-lapse","RL-HMM","RL-DDM",
                                  "RL-lapse-DDM","RL-HMM-DDM"),
                        parameters = NULL, q0 = 2, stimulus = NULL, X = NULL,
                        reward = NULL) {
  .simulate_panel(n,trials,match.arg(model),parameters,q0,stimulus,X,reward,
                  !missing(q0),FALSE)
}

.simulate_panel <- function(n,trials,model,parameters,q0,stimulus,X,reward,
                            supplied,generate_x) {
  rt <- endsWith(model,"-DDM")
  hmm <- model %in% c("RL-HMM","RL-HMM-DDM")
  iid <- model %in% c("RL-lapse","RL-lapse-DDM")
  n <- .scalar(n,"n",1,integer = TRUE)
  J <- .scalar(trials,"trials",1,integer = TRUE)
  if (is.null(stimulus)) {
    stimulus <- matrix(0,n,J)
    for (i in seq_len(n)) stimulus[i,] <- stats::rbinom(J,1,.5)
  }
  if (!is.numeric(stimulus) || !identical(dim(stimulus),c(n,J)) ||
      !all(stimulus %in% 0:1)) stop("stimulus must be an n by trials matrix of 0 and 1.")
  if (generate_x) X <- stats::rbinom(n,1,.6)
  design <- .design(X,n,J,rownames(stimulus),colnames(stimulus))
  .check_columns(design$X,attr(parameters,"design",exact=TRUE))
  resolved <- .resolve_q0(parameters, q0, supplied)
  parameters <- resolved$p
  q0 <- resolved$q0
  q <- ncol(design$X)
  if (!rt) {
    p <- .choice_params(parameters,.choice_defaults(q,hmm,iid))
  } else {
    defaults <- if (hmm) .defaults(.truth,q) else if (iid)
      c(lapse=.15,.truth[.dnames]) else .truth[.dnames[-1L]]
    if (hmm && q==1L && !all(design$X %in% c(0,1))) defaults[c("zeta01","zeta11")] <- 0
    p <- .params(parameters,defaults)
    if (iid) .scalar(p[["lapse"]],"lapse",0,1)
  }
  if (hmm && !q && any(p[c("zeta01","zeta11")]!=0))
    stop("Supply X when simulating with nonzero slopes.")
  if (is.null(reward)) reward <- function(a,s) {
    if (a != s) 0 else stats::rbinom(1,1,if (a == 0) .30 else .75)
  }
  if (!is.function(reward)) stop("reward must be a function of action and stimulus.")
  if (hmm) {
    p01 <- stats::plogis(.linear(design$X,p,0))
    p11 <- stats::plogis(.linear(design$X,p,1))
  }
  U <- A <- R <- tt <- matrix(0,n,J,dimnames = dimnames(stimulus))
  if (hmm) U[,1] <- stats::rbinom(n,1,p[["pi1"]])
  else U[] <- if (iid) stats::rbinom(n*J,1,1-p[["lapse"]]) else 1
  for (i in seq_len(n)) {
    Q <- diag(q0,2L)
    for (j in seq_len(J)) {
      k <- stimulus[i,j]+1L
      active <- U[i,j] == 1
      z <- Q[2L,k] - Q[1L,k]
      if (rt) {
        ta <- WienR::rWDM(N = 1L, a = if (active) p[["alpha1"]] else p[["alpha0"]],
                         w = if (active) p[["b"]] else .5,
                         v = if (active) p[["c"]]*z else 0, t0 = p[["tau"]],
                         method = "rs")
        a <- as.numeric(ta$response == "upper")
        tt[i,j] <- ta$q
      } else {
        prob <- if (active) stats::plogis(p[["rho"]]*z) else .5
        a <- stats::rbinom(1L,1L,prob)
      }
      r <- .scalar(reward(a,k-1L),"reward",0,1)
      A[i,j] <- a
      R[i,j] <- r
      if (j < J) {
        Q[a+1L,k] <- Q[a+1L,k] + p[["beta"]]*(r-Q[a+1L,k])
        h <- if(design$varying) i+n*(j-1L) else i
        if (hmm) U[i,j+1L] <- stats::rbinom(1,1,if (active) p11[h] else p01[h])
      }
    }
  }
  out <- list(T_mat = tt, S_mat = stimulus, A_mat = A, R_mat = R, U_mat = U, X = X)
  if (!rt) out$T_mat <- NULL
  out
}
