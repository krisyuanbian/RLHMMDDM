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

# One vectorized call per state, using the exported WienR log density.
.wiener <- function(d, a, v, w, tau, cores) {
  f <- WienR::dWDM(t = d$T, response = d$response, a = a, v = v, w = w,
                   t0 = tau, n.threads = cores)
  if (is.null(f[["logvalue"]])) stop("This version of WienR lacks dWDM()$logvalue.")
  f[["logvalue"]]
}

.lse <- function(a, b) {
  m <- pmax(a, b)
  out <- m + log1p(exp(-abs(a - b)))
  out[m == -Inf] <- -Inf
  out
}

# Store log filtering probabilities, normalize each step, and run the
# For fixed covariates keep only participant totals. For time-varying
# predictors also keep the four weights for each individual transition.
.smooth <- function(d, p, l0, l1) {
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
  g0 <- exp(a0)
  g1 <- exp(a1)
  counts <- matrix(0, n, 4L, dimnames = list(rownames(a0), c("00","01","10","11")))
  pair <- if(tv) matrix(0,n*(J-1L),4L) else NULL
  for (j in rev(seq_len(J-1L))) {
    ii <- if (tv) rows + n*(j-1L) else rows
    h <- a1[,j] - a0[,j]
    # P(U_j=1 | U_{j+1}, data through j) by next state.
    x10 <- g0[,j+1L] * stats::plogis(h + (l10[ii] - l00[ii]))
    x11 <- g1[,j+1L] * stats::plogis(h + (l11[ii] - l01[ii]))
    x00 <- g0[,j+1L] * stats::plogis(-h + (l00[ii] - l10[ii]))
    x01 <- g1[,j+1L] * stats::plogis(-h + (l01[ii] - l11[ii]))
    g0[,j] <- x00 + x01
    g1[,j] <- x10 + x11
    if (tv) pair[ii,] <- cbind(x00,x01,x10,x11)
    counts[,1] <- counts[,1] + x00
    counts[,2] <- counts[,2] + x01
    counts[,3] <- counts[,3] + x10
    counts[,4] <- counts[,4] + x11
  }
  list(loglik = sum(ll), subject_loglik = ll, g0 = g0, g1 = g1,
       filtered = exp(a1), counts = counts, pair = pair)
}

.estep <- function(d, p, q0, cores) {
  z <- .learn(d, .current_q0(p, q0), p[["beta"]])$z
  l0 <- .wiener(d, p[["alpha0"]], 0, .5, p[["tau"]], cores)
  l1 <- .wiener(d, p[["alpha1"]], p[["c"]] * z, p[["b"]], p[["tau"]], cores)
  .smooth(d, p, l0, l1)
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
  p <- .params(parameters, .defaults(.init,q), d$minrt, full = TRUE)
  if (!q && any(p[c("zeta01","zeta11")]!=0))
    stop("Provide X when scoring with nonzero transition slopes.")
  e <- .estep(d, p, q0, .scalar(cores, "cores", 1, integer = TRUE))
  list(loglik = e$loglik, subject_loglik = e$subject_loglik,
       engaged = e$g1, filtered = e$filtered, transitions = e$counts)
}
