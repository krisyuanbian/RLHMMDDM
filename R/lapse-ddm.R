# The decision policy is drawn independently at each trial. Learning from
# the observed action and reward still proceeds after every response.
.lapse_ddm_terms <- function(d, p, q0, cores = 1L) {
  z <- .learn(d, .current_q0(p, q0), p[["beta"]])$z
  v <- p[["c"]] * z
  if (any(!is.finite(v))) return(list(loglik = -Inf))
  l0 <- log(p[["lapse"]]) +
    .wiener0(d, p[["alpha0"]], .5, p[["tau"]], cores)
  l1 <- log1p(-p[["lapse"]]) +
    .wiener(d, p[["alpha1"]], v, p[["b"]], p[["tau"]], cores)
  lp <- .lse(l0, l1)
  if (any(!is.finite(lp))) return(list(loglik = -Inf))
  ll <- rowSums(matrix(lp, d$n, d$J, dimnames = d$labels))
  list(loglik = sum(ll), subject_loglik = ll,
       g0 = stats::plogis(l0 - l1), g1 = stats::plogis(l1 - l0))
}

# Direct maximum likelihood. The marginal score equals the conditional
# mean of the complete-data score at the current parameters. Recompute
# these probabilities at each point, including within a line search.
.lapse_ddm_loss <- function(d, q0, cores = 1L, analytic = TRUE) {
  last <- terms <- NULL
  decode <- function(x)
    c(lapse = stats::plogis(x[["lapse"]]), .decode(x[-1L], d$minrt))
  value <- function(x) {
    if (identical(x, last)) return(-terms$loglik)
    p <- decode(x)
    if (any(!is.finite(p)) || p[["lapse"]] <= 0 || p[["lapse"]] >= 1 ||
        p[["beta"]] <= 0 || p[["beta"]] >= 1 ||
        p[["b"]] < .001 || p[["b"]] > .999 ||
        p[["tau"]] <= 0 || p[["tau"]] >= d$minrt ||
        any(p[c("alpha0", "alpha1")] < .001 | p[c("alpha0", "alpha1")] > 1e5) ||
        ("q0" %in% names(p) && p[["q0"]] <= 0)) return(Inf)
    terms <<- .lapse_ddm_terms(d, p, q0, cores)
    last <<- x
    -terms$loglik
  }
  gradient <- function(x) {
    if (!is.finite(value(x))) stop("Cannot evaluate the independent lapse score.")
    ddm <- .ddm_loss(d, q0, cores, terms$g1, terms$g0, analytic)
    c(lapse = sum(stats::plogis(x[["lapse"]]) - terms$g0), ddm$gr(x[-1L]))
  }
  list(fn = value, gr = gradient, decode = decode)
}

.fit_lapse_ddm <- function(data, start, q0, maxit, cores, engine, estimate_q0) {
  d <- .trials(data, hmm = FALSE, fitting = TRUE)
  maxit <- .scalar(maxit, "maxit", 2, integer = TRUE)
  cores <- .scalar(cores, "cores", 1, integer = TRUE)
  q0 <- .scalar(q0, "q0")
  defaults <- .q0_defaults(c(lapse = .15, .init[.dnames]), d, q0, estimate_q0)
  defaults["tau"] <- min(defaults[["tau"]], d$minrt / 2)
  initial <- .params(start, defaults, d$minrt, fitting = TRUE)
  if (initial[["lapse"]] <= 0 || initial[["lapse"]] >= 1)
    stop("Supply a lapse probability strictly between 0 and 1.", call. = FALSE)
  obj <- .lapse_ddm_loss(d, q0, cores, engine == "analytic")
  x <- c(lapse = stats::qlogis(initial[["lapse"]]), .encode(initial, d$minrt))
  if (!is.finite(obj$fn(x))) stop("Invalid initial objective. Check start values and RT units.")
  opt <- stats::optim(x, obj$fn, gr = obj$gr, method = "BFGS",
                      control = list(maxit = maxit, reltol = 1e-10))
  p <- obj$decode(opt$par)
  ll <- .lapse_ddm_terms(d, p, q0, cores)
  ok <- opt$convergence == 0L && is.finite(ll$loglik)
  fit <- structure(list(coefficients = p, initial = initial, loglik = ll$loglik,
                        subject_loglik = ll$subject_loglik,
                        q0 = .current_q0(p, q0), estimate_q0 = estimate_q0,
                        n = d$n, J = d$J, df = length(p), model = "RL-lapse-DDM",
                        engine = engine, controls = list(maxit = maxit),
                        status = if (ok) "converged" else "optimizer stopped",
                        converged = ok, evaluations = opt$counts), class = "rlhmmddm")
  fit$diagnostics <- .assess(fit, d)
  fit
}
