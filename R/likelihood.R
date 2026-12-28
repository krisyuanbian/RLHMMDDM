# Update the selected cell only, AFTER evaluating its pre-trial contrast.
# The derivative follows the same learning recursion as Q.
.learn <- function(d, q0, beta, gradient = FALSE, q0_gradient = FALSE) {
  n <- d$n
  Q <- rep(c(q0, 0, 0, q0), each = n)
  z <- matrix(0, n, d$J)
  if (gradient) {
    dq <- numeric(4L*n)
    dz <- z
  }
  if (q0_gradient) {
    initial <- rep(c(1, 0, 0, 1), each = n)
    dz0 <- z
  }
  for (j in seq_len(d$J)) {
    up <- d$hi[,j]
    low <- d$lo[,j]
    z[,j] <- Q[up] - Q[low]
    pos <- d$chosen[,j]
    delta <- d$reward[,j] - Q[pos]
    if (gradient) {
      dz[,j] <- dq[up] - dq[low]
      dq[pos] <- (1 - beta) * dq[pos] + delta
    }
    if (q0_gradient) {
      dz0[,j] <- initial[up] - initial[low]
      initial[pos] <- (1 - beta) * initial[pos]
    }
    Q[pos] <- Q[pos] + beta * delta
  }
  list(z = as.vector(z), dz = if (gradient) as.vector(dz) else NULL,
       dz0 = if (q0_gradient) as.vector(dz0) else NULL)
}

# The signed displacement to the chosen boundary is a * (action - w).
# Factor out the drift exactly so a small drift multiplier cannot loosen
# WienR's absolute error tolerance for the underlying first-passage series.
.wiener0 <- function(d, a, w, tau, cores) {
  f <- WienR::dWDM(t = d$T, response = d$response, a = a, v = 0, w = w,
                   t0 = tau, precision = 1e-30, n.threads = cores)
  if (is.null(f[["logvalue"]])) stop("This version of WienR lacks dWDM()$logvalue.")
  f[["logvalue"]]
}

.drift_term <- function(d, a, v, w, tau) {
  v * (a * (d$response - 1 - w) - .5 * v * (d$T - tau))
}

.wiener <- function(d, a, v, w, tau, cores) {
  .wiener0(d, a, w, tau, cores) + .drift_term(d, a, v, w, tau)
}

.lse <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  out[m == -Inf] <- -Inf
  out
}

# Store normalized filtering probabilities and smooth in log space.
# For fixed covariates keep only participant totals. For time-varying
# predictors also keep the four weights for each individual transition.
.smooth <- function(d, p, l0, l1, filter_only = FALSE) {
  n <- d$n
  J <- d$J
  dim(l0) <- dim(l1) <- c(n, J)
  u <- .linear(d$X,p,0)
  v <- .linear(d$X,p,1)
  tv <- isTRUE(d$varying) && ncol(d$X)>0L
  rows <- seq_len(n)
  l00 <- stats::plogis(-u, log.p = TRUE)
  l01 <- stats::plogis(u, log.p = TRUE)
  l10 <- stats::plogis(-v, log.p = TRUE)
  l11 <- stats::plogis(v, log.p = TRUE)
  a0 <- a1 <- matrix(0, n, J, dimnames = d$labels)
  ll <- numeric(n)
  t0 <- log1p(-p[["pi1"]])
  t1 <- log(p[["pi1"]])
  for (j in seq_len(J)) {
    s0 <- t0 + l0[,j]
    s1 <- t1 + l1[,j]
    norm <- .lse(s0, s1)
    if (any(!is.finite(norm))) stop("Non-finite likelihood at trial ", j, ". Check RT units and parameters.")
    ll <- ll + norm
    a0[,j] <- s0 - norm
    a1[,j] <- s1 - norm
    if (j < J) {
      ii <- if (tv) rows + n*(j-1L) else rows
      t0 <- .lse(a0[,j] + l00[ii], a1[,j] + l10[ii])
      t1 <- .lse(a0[,j] + l01[ii], a1[,j] + l11[ii])
    }
  }
  odds <- a1 - a0
  filtered <- stats::plogis(odds)
  if (filter_only) return(list(filtered = filtered))
  counts <- matrix(0, n, 4L, dimnames = list(rownames(a0), c("00","01","10","11")))
  pair <- if(tv) matrix(0,n*(J-1L),4L) else NULL
  for (j in rev(seq_len(J-1L))) {
    ii <- if (tv) rows + n*(j-1L) else rows
    h <- a1[,j] - a0[,j]
    # Backward conditional probabilities, given the next state. Use
    # normalized log probabilities even when either rounds to 0 or 1.
    next0 <- stats::plogis(-odds[,j+1L], log.p = TRUE)
    next1 <- stats::plogis(odds[,j+1L], log.p = TRUE)
    b0 <- h + (l10[ii] - l00[ii])
    b1 <- h + (l11[ii] - l01[ii])
    x00 <- next0 + stats::plogis(-b0, log.p = TRUE)
    x01 <- next1 + stats::plogis(-b1, log.p = TRUE)
    x10 <- next0 + stats::plogis(b0, log.p = TRUE)
    x11 <- next1 + stats::plogis(b1, log.p = TRUE)
    odds[,j] <- .lse(x10, x11) - .lse(x00, x01)
    mass <- exp(cbind(x00,x01,x10,x11))
    if (tv) pair[ii,] <- mass
    counts <- counts + mass
  }
  list(loglik = sum(ll), subject_loglik = ll,
       g0 = stats::plogis(-odds), g1 = stats::plogis(odds),
       smoothed_log_odds = odds, filtered = filtered, counts = counts, pair = pair)
}

.estep <- function(d, p, q0, cores, history_only = FALSE) {
  z <- .learn(d, .current_q0(p, q0), p[["beta"]])$z
  # Pre-trial predictions use observations only through J - 1. The
  # terminal emission integrates to one under each state.
  if (history_only) {
    keep <- seq_len(d$n * (d$J - 1L))
    d$T <- d$T[keep]
    d$response <- d$response[keep]
    z <- z[keep]
  }
  l0 <- .wiener0(d, p[["alpha0"]], .5, p[["tau"]], cores)
  l1 <- .wiener(d, p[["alpha1"]], p[["c"]] * z, p[["b"]], p[["tau"]], cores)
  if (history_only) {
    l0 <- c(l0, numeric(d$n))
    l1 <- c(l1, numeric(d$n))
  }
  .smooth(d, p, l0, l1, filter_only = history_only)
}

rlhmm_posterior <- function(data, parameters, q0 = 2, cores = 1L, X = data[["X"]]) {
  if (!missing(X)) data$X <- X
  d <- .trials(data)
  .check_columns(d$X,attr(parameters,"design",exact=TRUE))
  supplied <- !missing(q0)
  resolved <- .resolve_q0(parameters, q0, supplied)
  parameters <- resolved$p
  q0 <- resolved$q0
  q <- ncol(d$X)
  if (!q && all(!c("zeta01","zeta11") %in% names(parameters)))
    parameters <- c(parameters, zeta01=0,zeta11=0)
  p <- .params(parameters, .defaults(.init,q), full = TRUE)
  .check_support(d, p[["tau"]])
  if (!q && any(p[c("zeta01","zeta11")]!=0))
    stop("Provide X when scoring with nonzero transition slopes.")
  e <- .estep(d, p, q0, .scalar(cores, "cores", 1, integer = TRUE))
  list(loglik = e$loglik, subject_loglik = e$subject_loglik,
       engaged = e$g1, filtered = e$filtered, transitions = e$counts,
       smoothed_log_odds = e$smoothed_log_odds)
}
