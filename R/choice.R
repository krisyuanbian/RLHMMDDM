# Binary choices only. Learning follows the observed action and reward
# after every trial, irrespective of whether the policy was a fair lapse.
.choice_defaults <- function(q = 0L, hmm = FALSE, lapse = FALSE) {
  p <- c(beta = .1, rho = 2)
  if (lapse) p <- c(p, lapse = .1)
  if (hmm) {
    z <- .defaults(.init, q)
    z <- z[startsWith(names(z), "zeta")]
    z[] <- 0
    z[c("zeta00", "zeta10")] <- c(-1, 1.5)
    p <- c(p, pi1 = .75, z)
  }
  p
}

.choice_params <- function(x, defaults, fitting = FALSE) {
  if (is.list(x)) {
    if (any(lengths(x) != 1L) || !all(vapply(x, is.numeric, logical(1))))
      stop("Each named parameter must be one number.")
    x <- vapply(x, unname, numeric(1))
  }
  if (length(x)) {
    if (!is.numeric(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% names(defaults)) || any(!is.finite(x)))
      stop("Supply finite named parameters with no duplicates or unknown names.")
    defaults[names(x)] <- x
  }
  p <- defaults
  r <- p[intersect(names(p), c("beta", "lapse", "pi1"))]
  if (any(r < 0 | r > 1) || (fitting && any(r == 0 | r == 1)))
    stop("beta, lapse and pi1 must be probabilities, strictly interior for fitting.")
  if (p[["rho"]] <= 0 || ("q0" %in% names(p) && p[["q0"]] <= 0))
    stop("rho and any estimated q0 must be positive.")
  p
}

.choice_emissions <- function(d, p, eta, history_only = FALSE) {
  l1 <- stats::plogis(eta, log.p = TRUE)
  if ("pi1" %in% names(p)) {
    l0 <- rep(-log(2), length(eta))
    if (history_only) {
      last <- (d$J - 1L)*d$n + seq_len(d$n)
      l0[last] <- l1[last] <- 0
    }
    return(.smooth(d, p, l0, l1, filter_only = history_only))
  }
  ll <- l1
  g1 <- 1
  if ("lapse" %in% names(p)) {
    log_engaged <- log1p(-p[["lapse"]]) + l1
    ll <- .lse(log_engaged, log(p[["lapse"]]) - log(2))
    g1 <- exp(log_engaged - ll)
  }
  subject <- rowSums(matrix(ll, d$n))
  list(loglik = sum(subject), subject_loglik = subject, g1 = g1)
}

.choice_estep <- function(d, p, q0, history_only = FALSE) {
  z <- .learn(d, .current_q0(p, q0), p[["beta"]])$z
  .choice_emissions(d, p, (2*d$A - 1) * p[["rho"]] * z, history_only)
}

.choice_transform <- function(p, inverse = FALSE) {
  prob <- intersect(names(p), c("beta", "lapse", "pi1"))
  pos <- intersect(names(p), c("rho", "q0"))
  p[prob] <- if (inverse) stats::plogis(p[prob]) else stats::qlogis(p[prob])
  p[pos] <- if (inverse) exp(p[pos]) else log(p[pos])
  p
}

# Fisher's identity gives the observed-data gradient from smoothed counts.
# Coordinates are logits for probabilities, logs for positive parameters
# and unchanged regression coefficients for the two transition rows.
.choice_loss <- function(d, q0, initial_state = "estimate") {
  tied <- initial_state == "stay"
  last <- value <- grad <- NULL
  sign_a <- 2*d$A - 1
  fn <- function(x) {
    if (identical(x, last)) return(value)
    p <- .choice_transform(x, TRUE)
    if (tied) p <- .stay_initial(p)
    probs <- p[intersect(names(p), c("beta", "lapse", "pi1"))]
    if (any(!is.finite(p)) || any(probs <= 0 | probs >= 1) ||
        p[["rho"]] <= 0 || ("q0" %in% names(p) && p[["q0"]] <= 0)) return(Inf)
    free <- "q0" %in% names(p)
    lr <- p[["beta"]]
    q <- .learn(d, .current_q0(p, q0), lr, TRUE, free)
    eta <- sign_a * p[["rho"]] * q$z
    if (any(!is.finite(eta))) return(Inf)
    e <- .choice_emissions(d, p, eta)
    residual <- as.vector(e$g1) * stats::plogis(-eta)
    dz <- residual * sign_a * p[["rho"]]
    s <- x
    s["beta"] <- sum(dz * q$dz) * lr * (1 - lr)
    s["rho"] <- sum(residual * eta)
    if (free) s["q0"] <- sum(dz * q$dz0) * p[["q0"]]
    if ("lapse" %in% names(p)) s["lapse"] <- sum(1 - e$g1 - p[["lapse"]])
    if ("pi1" %in% names(p)) {
      first <- sum(e$g1[, 1L] - p[["pi1"]])
      mass <- if (d$varying) e$pair else e$counts
      for (k in 0:1) {
        from <- 2L*k + 1L
        prob <- stats::plogis(.linear(d$X, p, k))
        r <- mass[, from + 1L] * (1 - prob) - mass[, from] * prob
        s[.znames(k, ncol(d$X))] <- c(sum(r), crossprod(d$X, r))
      }
      # The first trial and the engaged-to-engaged transition share a logit.
      if (tied) s["zeta10"] <- s["zeta10"] + first else s["pi1"] <- first
    }
    if (!is.finite(e$loglik) || any(!is.finite(s))) return(Inf)
    grad <<- -s
    last <<- x
    value <<- -e$loglik
    value
  }
  gr <- function(x) {
    if (!is.finite(fn(x))) stop("Non-finite choice objective. Check the starting values.")
    grad
  }
  list(fn = fn, gr = gr)
}

# PORT may report singular or false convergence on a nearly flat
# likelihood. Verify the score before accepting either exit. Never
# reinterpret an iteration or evaluation limit as convergence.
.choice_converged <- function(opt, max_gradient) {
  is.finite(opt$objective) && is.finite(max_gradient) &&
    (opt$convergence == 0L ||
     (grepl("[(][78][)]$", opt$message) && max_gradient < 1e-3))
}

.fit_choice <- function(data, start, q0, maxit, n_starts, estimate_q0, hmm, lapse,
                        initial_state = "estimate") {
  d <- .trials(data, hmm = hmm, fitting = TRUE, rt = FALSE)
  q0 <- .scalar(q0, "q0")
  maxit <- .scalar(maxit, "maxit", 1, integer = TRUE)
  n_starts <- .scalar(n_starts, "n_starts", 1, integer = TRUE)
  .check_columns(d$X, attr(start, "design", exact = TRUE))
  .check_initial_state(initial_state, d$X)
  tied <- initial_state == "stay"
  sc <- .scaling(d$X)
  d$X <- sc$X
  sc$X <- NULL
  q <- ncol(d$X)
  if (!q) {
    d$X <- matrix(numeric(), d$n, 0L)
    d$varying <- FALSE
  }
  defaults <- .q0_defaults(.choice_defaults(q, hmm, lapse), d, q0, estimate_q0)
  initial <- .choice_params(start, defaults, fitting = TRUE)
  fixed <- if (hmm && !q) c("zeta01", "zeta11") else character()
  if (any(initial[fixed] != 0)) stop("Nonzero starting slopes require X.")
  # Bound only logits that must convert to interior probabilities. A logit
  # of 30 is within 1e-13 of certainty. The tied first state uses zeta10.
  bound <- 30
  prob <- intersect(c("beta", "lapse", "pi1"), names(initial))
  initial[prob] <- pmin(pmax(initial[prob], stats::plogis(-bound)), stats::plogis(bound))
  if (tied) {
    initial["zeta10"] <- min(bound, max(-bound, initial[["zeta10"]]))
    initial <- .stay_initial(initial)
    fixed <- c(fixed, "pi1")
  }
  free <- setdiff(names(initial), fixed)
  p0 <- .convert(initial, sc, FALSE)
  obj <- .choice_loss(d, q0, initial_state)
  limit <- ifelse(free %in% c(prob, if (tied) "zeta10"), bound, Inf)
  starts <- data.frame(start = seq_len(n_starts), logLik = NA_real_,
                       converged = FALSE, evaluations = NA_integer_, status = "",
                       optimizer_message = "", max_gradient = NA_real_)
  if (estimate_q0) starts$initial_q0 <- starts$fitted_q0 <- NA_real_
  best <- NULL
  for (i in seq_len(n_starts)) {
    p <- p0
    if (i > 1L) {
      u <- ((i - 1) * sqrt(c(2, 3, 5, 7))) %% 1
      p["beta"] <- .01 + .79*u[1L]
      p["rho"] <- p0[["rho"]] * 8^(u[2L] - .5)
      if (hmm) {
        if (tied) p["zeta10"] <- stats::qlogis(.2 + .75*u[3L])
        else p["pi1"] <- .2 + .75*u[3L]
      }
      if (lapse) p["lapse"] <- .01 + .6*u[3L]
      if (estimate_q0) p["q0"] <- p0[["q0"]] * 4^(u[4L] - .5)
    }
    if (estimate_q0) starts$initial_q0[i] <- p[["q0"]]
    # A trust-region step avoids sending a positive sensitivity to nearly
    # zero on the first update when the sample log likelihood is large.
    x <- .choice_transform(p[free])
    x <- pmin(pmax(x, -limit), limit)
    opt <- tryCatch(stats::nlminb(x, obj$fn, obj$gr, lower = -limit, upper = limit,
                      control = list(iter.max = maxit, rel.tol = 1e-10,
                                     eval.max = min(3 * maxit, .Machine$integer.max))),
                    error = identity)
    if (inherits(opt, "error")) {
      starts$status[i] <- conditionMessage(opt)
      next
    }
    p[free] <- .choice_transform(opt$par, TRUE)
    if (tied) p <- .stay_initial(p)
    if (estimate_q0) starts$fitted_q0[i] <- p[["q0"]]
    starts$optimizer_message[i] <- opt$message
    if (is.finite(obj$fn(opt$par))) starts$max_gradient[i] <- max(abs(obj$gr(opt$par)))
    ok <- .choice_converged(opt, starts$max_gradient[i])
    starts$logLik[i] <- -opt$objective
    starts$converged[i] <- ok
    starts$evaluations[i] <- opt$evaluations[[1L]]
    starts$status[i] <- if (ok) "converged" else opt$message
    if (is.null(best) || (ok && !best$converged) ||
        (ok == best$converged && opt$objective < best$value)) {
      best <- list(p = p, value = opt$objective, converged = ok, index = i,
                   counts = opt$evaluations, iterations = opt$iterations)
    }
  }
  if (is.null(best)) stop("All starts failed. ", starts$status[1L], call. = FALSE)
  e <- .choice_estep(d, best$p, q0)
  p <- .convert(best$p, sc, TRUE)
  if (q > 1L) attr(p, "design") <- attr(initial, "design") <- colnames(d$X)
  result <- structure(list(
    coefficients = p, initial = initial, loglik = e$loglik, subject_loglik = e$subject_loglik,
    q0 = .current_q0(p, q0), estimate_q0 = estimate_q0, n = d$n, J = d$J,
    df = length(free), model = if (hmm) "RL-HMM" else if (lapse) "RL-lapse" else "RL",
    engine = "analytic", status = starts$status[best$index], converged = best$converged,
    iterations = best$iterations, evaluations = best$counts,
    selected_start = best$index, starts = starts,
    covariates = if (q) colnames(d$X) else character(), time_varying = d$varying,
    scaling = sc, controls = list(maxit = maxit, n_starts = n_starts)),
    class = "rlhmmddm")
  if (hmm) {
    result$initial_state <- initial_state
    result$engaged <- e$g1
    result$filtered <- e$filtered
    result$smoothed_log_odds <- e$smoothed_log_odds
    result$transitions <- e$counts
  }
  result$diagnostics <- .assess(result, d)
  result
}

fit_rl <- function(data, start = NULL, q0 = 2, maxit = 200L, n_starts = 1L,
                   estimate_q0 = FALSE, lapse = FALSE) {
  if (!is.logical(lapse) || length(lapse) != 1L || is.na(lapse))
    stop("lapse must be TRUE or FALSE.")
  .fit_choice(data, start, q0, maxit, n_starts, estimate_q0, FALSE, lapse)
}

fit_rlhmm <- function(data, start = NULL, q0 = 2, maxit = 200L, n_starts = 1L,
                      estimate_q0 = FALSE, X = data[["X"]],
                      initial_state = c("estimate", "stay")) {
  if (!missing(X)) data$X <- X
  .fit_choice(data, start, q0, maxit, n_starts, estimate_q0, TRUE, FALSE,
              match.arg(initial_state))
}
