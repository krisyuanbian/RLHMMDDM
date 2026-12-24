# Flags describe heuristics. Keep the numerical stopping criterion separate.
.assess <- function(fit,d) {
  p <- fit$coefficients
  flags <- character()
  if (!fit$converged) flags <- fit$status
  if (stats::median(d$T)>50) flags <- c(flags,"check RT units")
  bounds <- c(if("pi1" %in% names(p) && (p[["pi1"]]<=.00101 || p[["pi1"]]>=.99899)) "pi1",
              if (p[["beta"]]<1e-4 || p[["beta"]]>.9999) "beta",
              if (p[["b"]]<=.00101 || p[["b"]]>=.99899) "b",
              if (p[["tau"]]/d$minrt>.9999 || p[["tau"]]/d$minrt<1e-6) "tau")
  if (isTRUE(fit$estimate_q0)) {
    if (fit$q0 < 1e-6) bounds <- c(bounds, "q0")
    if (abs(p[["c"]]) < 1e-5 || p[["beta"]] < 1e-4)
      flags <- c(flags, "little information on q0 at near-zero drift scaling or learning rate")
  }
  a <- p[intersect(names(p),c("alpha0","alpha1"))]
  bounds <- c(bounds,names(a)[a<=.00101 | a>=99999])
  if (length(bounds)) flags <- c(flags,paste("near boundary",paste(bounds,collapse=", ")))
  out <- list(converged=fit$converged, min_rt=d$minrt, tau_margin=d$minrt-p[["tau"]],
              near_boundary=bounds)
  if (!is.null(fit$engaged)) {
    g <- mean(fit$engaged)
    out$occupancy <- c(lapse=1-g,engaged=g)
    out$expected_transitions <- colSums(fit$transitions)
    if (min(out$occupancy)<.01) flags <- c(flags,"state occupancy below 1%")
    scaled <- .convert(p,fit$scaling,FALSE)
    rates <- stats::plogis(c(.linear(d$X,scaled,0),.linear(d$X,scaled,1)))
    out$transition_range <- range(rates)
    if (any(rates<1e-6 | rates>1-1e-6)) flags <- c(flags,"near-deterministic transition")
    out$max_decrease <- max(c(0,-diff(fit$history$logLik)))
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

compare_models <- function(...) {
  fits <- list(...)
  if(length(fits)<2L || !all(vapply(fits,inherits,logical(1),"rlhmmddm")))
    stop("Supply at least two fitted models on the same observations.")
  if(length(unique(vapply(fits,function(f) paste(f$n,f$J),"")))>1L)
    stop("Models must use the same participants and trials.")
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
