# A logit for tau on (0, min RT), using the legacy anchors when possible.
.tauscale <- function(m, switching = TRUE) {
  if (!switching) return(c(offset = 0, scale = 1))
  x <- min(.01, m/4) / m
  c(offset = stats::qlogis(x), scale = stats::qlogis(2*x) - stats::qlogis(x))
}
.encode <- function(p, m) {
  a <- .tauscale(m, "alpha0" %in% names(p))
  h <- intersect(c(.dnames, "q0"), names(p))
  x <- p[h]
  bas <- intersect(h, c("alpha0", "alpha1"))
  x[bas] <- log(p[bas])
  if ("q0" %in% h) x["q0"] <- log(p[["q0"]])
  x[c("b","beta")] <- stats::qlogis(p[c("b","beta")])
  x["tau"] <- (stats::qlogis(p[["tau"]] / m) - a[1L]) / a[2L]
  x
}
.decode <- function(x, m) {
  a <- .tauscale(m, "alpha0" %in% names(x))
  bas <- intersect(names(x), c("alpha0","alpha1"))
  x[bas] <- exp(x[bas])
  if ("q0" %in% names(x)) x["q0"] <- exp(x[["q0"]])
  x[c("b","beta")] <- stats::plogis(x[c("b","beta")])
  if (any(!is.finite(x))) return(x)
  if(abs(x[["b"]]-.001) < 1e-15) x[["b"]] <- .001
  if(abs(x[["b"]]-.999) < 1e-15) x[["b"]] <- .999
  for(j in bas){
    if(abs(x[[j]]-.001) < 1e-15) x[[j]] <- .001
    if(abs(x[[j]]-1e5) < 1e-9) x[[j]] <- 1e5
  }
  x["tau"] <- m * stats::plogis(a[1L] + a[2L] * x["tau"])
  x
}

# One weighted logistic regression for each previous state.
.transitions <- function(p, counts, X, inner, analytic) {
  q <- ncol(X)
  for (k in 0:1) {
    cols <- .znames(k,q)
    success <- counts[,2L*k+2L]
    total <- success + counts[,2L*k+1L]
    if (sum(total) <= 0) next
    if (!q) {
      r <- sum(success)/sum(total)
      p[cols] <- stats::qlogis(min(1-1e-12, max(1e-12,r)))
      next
    }
    eta <- function(x) if(q==1L) x[1L]+x[2L]*X[,1L] else
      x[1L]+as.vector(X %*% x[-1L])
    loss <- function(x) {
      v <- eta(x)
      if(any(!is.finite(v))) return(Inf)
      sum(total*(pmax(v,0)+log1p(exp(-abs(v)))) - success*v)
    }
    grad <- function(x) {
      r <- stats::plogis(eta(x))*total - success
      c(sum(r),if(q==1L) sum(r*X[,1L]) else as.vector(crossprod(X,r)))
    }
    y <- stats::optim(p[cols],loss,gr=if(analytic) grad else NULL,
                      control=list(maxit=inner),method="BFGS")
    if (is.finite(y$value) && y$value <= loss(p[cols])) p[cols] <- y$par
  }
  p
}

# Objective and score share their last evaluation. Reuse the learning
# sequence when changes in other coordinates leave both beta and q0 unchanged.
.ddm_loss <- function(d, q0, cores, g1, g0 = NULL, analytic = TRUE) {
  hmm <- !is.null(g0)
  m <- d$minrt
  g1 <- as.vector(g1)
  g0 <- as.vector(g0)
  prev <- last_beta <- last_q0 <- learn <- saved <- NULL
  wsum <- function(g, f) {
    if (all(is.finite(f))) return(sum(g*f))
    used <- g > 0
    sum(g[used]*f[used])
  }
  value <- function(x) {
    if (identical(x, prev)) return(saved$value)
    p <- .decode(x, m)
    a1 <- p[["alpha1"]]
    tau <- p[["tau"]]
    b <- p[["b"]]
    beta <- p[["beta"]]
    if (!all(is.finite(p)) || a1 < .001 || a1 > 1e5 ||
        b < .001 || b > .999 || tau <= 0 || tau >= m || beta <= 0 || beta >= 1 ||
        (hmm && (p[["alpha0"]] < .001 || p[["alpha0"]] > 1e5))) return(Inf)
    free <- "q0" %in% names(p)
    initial <- .current_q0(p, q0)
    if (free && initial <= 0) return(Inf)
    if (!identical(beta, last_beta) || !identical(initial, last_q0)) {
      learn <<- .learn(d, initial, beta, analytic, q0_gradient = free && analytic)
      last_beta <<- beta
      last_q0 <<- initial
    }
    v <- p[["c"]] * learn$z
    if (!all(is.finite(v))) return(Inf)
    base <- .wiener0(d, a1, b, tau, cores)
    l1 <- base + .drift_term(d, a1, v, b, tau)
    l0 <- if (hmm) .wiener0(d, p[["alpha0"]], .5, tau, cores)
    cost <- -wsum(g1,l1)
    if (hmm) cost <- cost - wsum(g0,l0)
    if (!is.finite(cost)) return(Inf)
    prev <<- x
    saved <<- list(value = cost, v = v, p = p, l0 = l0, base = base, q = learn)
    cost
  }
  gradient <- function(x) {
    if (!is.finite(value(x))) stop("Cannot evaluate score at these parameters.")
    state <- saved
    p <- state$p
    tau <- p[["tau"]]
    getgrad <- function(a,v,b,lg,weight) {
      f <- exp(lg)
      if (any(f < .Machine$double.xmin | !is.finite(f))) return(NULL)
      # Differentiate the zero-drift density and the additive drift
      # term separately. Dividing by the full density can underflow.
      z <- WienR::gradWienerPDF(d$T,d$response,a,0,b,tau,0,0,0,
                                precision = 1e-30, n.threads = cores)$deriv
      if (!all(c("da","dw","dt0") %in% names(z))) return(NULL)
      distance <- d$response - 1 - b
      list(a = sum(weight * (z$da/f + v*distance)),
           w = sum(weight * (z$dw/f - v*a)),
           t = sum(weight * (z$dt0/f + .5*v^2)),
           v = weight * (a*distance - v*(d$T - tau)))
    }
    one <- getgrad(p[["alpha1"]],state$v,p[["b"]],state$base,g1)
    zero <- if (hmm) getgrad(p[["alpha0"]],0,.5,state$l0,g0) else list(t = 0)
    if (is.null(one) || is.null(zero) || any(!is.finite(unlist(c(one,zero))))) {
      # Density underflow: take central differences of the log objective.
      return(vapply(seq_along(x), function(i) {
        h <- 1e-5 * max(1,abs(x[i]))
        xp <- xm <- x
        xp[i] <- xp[i] + h
        xm[i] <- xm[i] - h
        u <- value(xp)
        v <- value(xm)
        if (is.finite(u) && is.finite(v)) return((u - v)/(2*h))
        if (is.finite(u)) return((u-state$value)/h)
        if (is.finite(v)) return((state$value-v)/h)
        stop("Numerical gradient unavailable.")
      }, 0.0))
    }
    score <- p
    if (hmm) score["alpha0"] <- zero$a * p[["alpha0"]]
    score["alpha1"] <- one$a * p[["alpha1"]]
    score["b"] <- one$w*p[["b"]]*(1-p[["b"]])
    score["c"] <- sum(one$v * state$q$z)
    score["tau"] <- (zero$t+one$t) * .tauscale(m,hmm)[2L] * tau * (1-tau/m)
    score["beta"] <- sum(one$v * state$q$dz) * p[["c"]] * p[["beta"]] * (1-p[["beta"]])
    if ("q0" %in% names(p))
      score["q0"] <- sum(one$v * state$q$dz0) * p[["c"]] * p[["q0"]]
    -score
  }
  numgr <- function(x) {
    y <- value(x)
    vapply(seq_along(x),function(i) {
      hi <- lo <- x
      h <- .001
      hi[i] <- x[i]+h
      lo[i] <- x[i]-h
      u <- value(hi)
      v <- value(lo)
      if(is.finite(u) && is.finite(v))return((u-v)/(2*h))
      if(is.finite(u))return((u-y)/h)
      if(is.finite(v))return((y-v)/h)
      stop("Unable to evaluate finite differences at this parameter.")
    },0.0)
  }
  list(fn = value, gr = if (analytic) gradient else numgr)
}

.optimize_ddm <- function(d, p, q0, cores, g1, g0, inner, analytic) {
  obj <- .ddm_loss(d,q0,cores,g1,g0,analytic)
  x <- .encode(p,d$minrt)
  if (!is.finite(obj$fn(x))) stop("Invalid initial objective. Check start values and RT units.")
  opt <- stats::optim(x, obj$fn, gr = obj$gr, method = "BFGS",
                      control = list(maxit = inner))
  p[names(x)] <- .decode(opt$par, d$minrt)
  list(p = p, convergence = opt$convergence, objective = opt$value,
       evaluations = opt$counts)
}
