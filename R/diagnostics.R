.uses_rt <- function(fit) "tau" %in% names(fit$coefficients)

# Compare observed records in their original order. Numeric storage and
# labels are incidental. Models can use different transition predictors.
.panel_id <- function(d) {
  # 'lo' encodes the participant index and the presented stimulus.
  inputs <- list(d$n, d$J, as.double(d$A), as.double(d$lo),
                 as.double(d$reward) + 0, as.double(d$T))
  digest::digest(inputs, algo = "xxhash64", serializeVersion = 2L)
}

# Flags describe heuristics. Keep the numerical stopping criterion separate.
.assess <- function(fit,d) {
  p <- fit$coefficients
  flags <- character()
  if (!fit$converged) flags <- fit$status
  rt <- .uses_rt(fit)
  if (isTRUE(fit$boundary_convergence))
    flags <- c(flags, "flat likelihood near a boundary, state parameters may be weakly identified")
  if (!rt) {
    margin <- (2*d$A - 1) * .learn(d,fit$q0,p[["beta"]])$z
    if (all(margin >= 0) && any(margin > 0))
      flags <- c(flags, "separation, rho may have no finite maximum")
    if (p[["rho"]] >= 30)
      flags <- c(flags, "large rho, check sensitivity to the reward scale and separation")
  }
  if (rt && stats::median(d$T)>50) flags <- c(flags,"check RT units")
  bounds <- c(if("pi1" %in% names(p) && (p[["pi1"]]<=.00101 || p[["pi1"]]>=.99899)) "pi1",
              if (p[["beta"]]<1e-4 || p[["beta"]]>.9999) "beta",
              if ("lapse" %in% names(p) && (p[["lapse"]] < .01 || p[["lapse"]] > .99)) "lapse",
              if (!rt && p[["rho"]] < 1e-5) "rho",
              if (rt && (p[["b"]]<=.00101 || p[["b"]]>=.99899)) "b",
              if (rt && (p[["tau"]]/d$minrt>.9999 || p[["tau"]]/d$minrt<1e-6)) "tau")
  if (isTRUE(fit$estimate_q0)) {
    if (fit$q0 < 1e-6) bounds <- c(bounds, "q0")
    if (abs(p[[if (rt) "c" else "rho"]]) < 1e-5 || p[["beta"]] < 1e-4)
      flags <- c(flags, "little information on q0 at near-zero sensitivity or learning rate")
  }
  a <- p[intersect(names(p),c("alpha0","alpha1"))]
  bounds <- c(bounds,names(a)[a<=.00101 | a>=99999])
  if (length(bounds)) flags <- c(flags,paste("near boundary",paste(bounds,collapse=", ")))
  out <- list(converged=fit$converged, panel_id=.panel_id(d), min_rt=d$minrt,
              tau_margin=if (rt) d$minrt-p[["tau"]] else NA_real_,
              near_boundary=bounds)
  if (!is.null(fit$engaged)) {
    g <- mean(fit$engaged)
    out$occupancy <- c(lapse=1-g,engaged=g)
    out$expected_transitions <- colSums(fit$transitions)
    cutoff <- if (rt) .joint_occupancy_cutoff else .01
    if (min(out$occupancy) < cutoff)
      flags <- c(flags, sprintf("state occupancy below %g%%", 100*cutoff))
    scaled <- .convert(p,fit$scaling,FALSE)
    rates <- stats::plogis(c(.linear(d$X,scaled,0),.linear(d$X,scaled,1)))
    out$transition_range <- range(rates)
    if (any(rates<1e-6 | rates>1-1e-6)) flags <- c(flags,"near-deterministic transition")
    if (!is.null(fit$history)) out$max_decrease <- max(c(0,-diff(fit$history$logLik)))
  }
  if (!is.null(fit$starts)) {
    if (any(!fit$starts$converged) && nrow(fit$starts)>1L)
      flags <- c(flags,"some starts did not converge")
    ll <- fit$starts$logLik[fit$starts$converged]
    if (length(ll)>1 && diff(range(ll))>.01) flags <- c(flags,"different solutions across starts")
    if (any(fit$starts$logLik > fit$loglik+.01,na.rm=TRUE))
      flags <- c(flags,"unfinished start has a higher likelihood")
  }
  out$flags <- flags
  out
}

diagnostics <- function(fit) {
  if (!inherits(fit,"rlhmmddm")) stop("Expected an RLHMMDDM fit.")
  fit$diagnostics
}

# Protect direct calls to stats::AIC and stats::BIC as well as compare_models.
.check_outcomes <- function(fits) {
  if (!all(vapply(fits, inherits, logical(1), "rlhmmddm")) ||
      length(unique(vapply(fits, .uses_rt, logical(1)))) > 1L)
    stop("AIC and BIC require the same outcomes. Compare held-out choices with cv_rl().")
  if (length(fits) > 1L) {
    ids <- vapply(fits, function(f) {
      id <- f$diagnostics$panel_id
      if (is.null(id)) stop("Refit older models to verify that their trial records match.")
      id
    }, "")
    if (length(unique(ids)) > 1L)
      stop("Models must use the same trial records in the same order.")
  }
}

AIC.rlhmmddm <- function(object, ..., k = 2) {
  .check_outcomes(list(object, ...))
  NextMethod()
}

BIC.rlhmmddm <- function(object, ...) {
  .check_outcomes(list(object, ...))
  NextMethod()
}

compare_models <- function(...) {
  fits <- list(...)
  if(length(fits)<2L || !all(vapply(fits,inherits,logical(1),"rlhmmddm")))
    stop("Supply at least two fitted models on the same observations.")
  .check_outcomes(fits)
  if(!all(vapply(fits,function(f) f$converged,logical(1))))
    stop("Resolve unfinished fits before model comparison.")
  ll <- vapply(fits,function(f) f$loglik,0)
  df <- vapply(fits,function(f) f$df,0)
  aic <- 2*(df-ll)
  bic <- log(nobs(fits[[1L]]))*df - 2*ll
  labels <- names(fits)
  if (is.null(labels)) labels <- rep("", length(fits))
  labels[!nzchar(labels)] <- paste0("fit", seq_along(fits))[!nzchar(labels)]
  data.frame(model=vapply(fits,function(f) f$model,""), df=df, logLik=ll,
             AIC=aic, delta_AIC=aic-min(aic), BIC=bic, delta_BIC=bic-min(bic),
             q0=vapply(fits,function(f) f$q0,0),
             estimate_q0=vapply(fits,function(f) isTRUE(f$estimate_q0),logical(1)),
             fit=labels, row.names=NULL)
}
