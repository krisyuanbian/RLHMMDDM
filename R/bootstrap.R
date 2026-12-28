# Draw complete participant histories. The participant index is the sampling unit.
.resample <- function(data,i) {
  keep <- intersect(c("T_mat","A_mat","S_mat","R_mat"), names(data))
  out <- lapply(data[keep],function(x) x[i,,drop=FALSE])
  X <- data[["X"]]
  if (is.data.frame(X)) X <- .design(X,nrow(data$A_mat),ncol(data$A_mat))$X
  if (!is.null(X)) out$X <- switch(as.character(length(dim(X))),
    "0"=X[i],"2"=X[i,,drop=FALSE],"3"=X[i,,,drop=FALSE],stop("Invalid X."))
  out
}

bootstrap_rlhmmddm <- function(fit, data, B = 100L, level = .95,
                               seed = NULL, maxit = NULL, cores = 1L,
                               keep_states = FALSE, trace = FALSE,
                               start = c("default", "fitted", "original"),
                               workers = 1L, interval = c("percentile", "normal")) {
  start <- match.arg(start)
  interval <- match.arg(interval)
  if (!inherits(fit,"rlhmmddm") || !fit$converged)
    stop("Supply a converged fit.")
  if (!length(fit$covariates)) data$X <- NULL
  if (!.uses_rt(fit)) data$T_mat <- NULL
  d <- .score_panel(fit,data)
  n <- d$n
  if(n!=fit$n || d$J!=fit$J || n<2L) stop("Use the original panel with at least two participants.")
  if (!is.null(fit$diagnostics$panel_id) &&
      !identical(.panel_id(d), fit$diagnostics$panel_id))
    stop("Use the original participant trial records in the same order.")
  hmm <- !is.null(fit$engaged)
  choice <- !.uses_rt(fit)
  iid <- "lapse" %in% names(coef(fit))
  if (choice || iid) {
    chk <- if (choice) .choice_estep(d, coef(fit), fit$q0) else
      .lapse_ddm_terms(d, coef(fit), fit$q0)
    if (!is.finite(chk$loglik) || max(abs(chk$subject_loglik - fit$subject_loglik)) > 1e-6)
      stop("Trial records or X differ from those used to fit the model.")
  } else if(hmm) {
    checked <- rlhmm_posterior(data,coef(fit),fit$q0)
    if (max(abs(checked$engaged-fit$engaged))>1e-6 ||
        max(abs(checked$subject_loglik-fit$subject_loglik))>1e-6)
      stop("Trial records or X differ from those used to fit the model.")
  } else {
    p <- coef(fit)
    v <- p[["c"]]*.learn(d,fit$q0,p[["beta"]])$z
    ll <- sum(.wiener(d,p[["alpha1"]],v,p[["b"]],p[["tau"]],1L))
    if(abs(ll-fit$loglik)>1e-6) stop("Supply the original trial records.")
  }
  B <- .scalar(B,"B",1,integer=TRUE)
  if (is.null(maxit)) maxit <- max(200L,fit$controls$maxit)
  maxit <- .scalar(maxit,"maxit",2,integer=TRUE)
  level <- .scalar(level,"level",.Machine$double.eps,1-.Machine$double.eps)
  cores <- .scalar(cores,"cores",1,integer=TRUE)
  workers <- min(B, .scalar(workers, "workers", 1, integer = TRUE))
  if (workers > 1L && cores > 1L)
    stop("Use cores = 1 when parallelizing bootstrap draws.")
  if (start == "original" && is.null(fit$initial))
    stop("The original start is unavailable. Refit with this version first.")
  if (!is.null(seed)) {
    seed <- .scalar(seed,"seed",0,integer=TRUE)
    present <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(present) old <- get(".Random.seed",envir=.GlobalEnv)
    on.exit(if(present) assign(".Random.seed",old,envir=.GlobalEnv) else
      rm(list=".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  estimate <- coef(fit)
  if (hmm && !length(fit$covariates))
    estimate <- estimate[!names(estimate) %in% c("zeta01","zeta11")]
  draws <- matrix(NA_real_,B,length(estimate),dimnames=list(NULL,names(estimate)))
  index <- matrix(NA_integer_,B,n)
  status <- flags <- character(B)
  states <- if(keep_states && hmm) vector("list",B) else NULL
  # Draw whole rows in the same order regardless of worker count.
  for (b in seq_len(B)) index[b,] <- sample.int(n, n, replace = TRUE)
  args <- list(q0 = fit$q0, maxit = maxit, engine = fit$engine, cores = cores,
               estimate_q0 = isTRUE(fit$estimate_q0),
               start = switch(start, default = NULL, fitted = coef(fit),
                              original = fit$initial))
  if (choice) {
    args$cores <- args$engine <- NULL
    args$n_starts <- fit$controls$n_starts
  }
  if (iid) args$lapse <- TRUE
  if (hmm && !is.null(fit$initial_state)) args$initial_state <- fit$initial_state
  if (hmm && !choice) {
    args$inner <- fit$controls$inner
    args$tol <- fit$controls$tol
    args$n_starts <- fit$controls$n_starts
  }
  if (workers > 1L) {
    data <- data[intersect(c("T_mat", "A_mat", "S_mat", "R_mat", "X"), names(data))]
    cluster <- tryCatch(parallel::makePSOCKcluster(workers), error = function(e) {
      warning("Cannot start workers. Running serially. ", conditionMessage(e))
      NULL
    })
    if (is.null(cluster)) {
      workers <- 1L
    } else {
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      # Resolve .libPaths on the worker so it updates that session's search path.
      parallel::clusterCall(cluster, do.call, ".libPaths", list(.libPaths()))
      results <- parallel::parLapply(cluster, seq_len(B), .bootstrap_draw,
        index = index, data = data, args = args, hmm = hmm, df = fit$df,
        keep = !is.null(states))
    }
  }
  for (b in seq_len(B)) {
    r <- if (workers == 1L)
      .bootstrap_draw(b, index, data, args, hmm, fit$df, !is.null(states))
    else results[[b]]
    status[b] <- r$status
    flags[b] <- r$flags
    if (!is.null(r$coefficients)) {
      draws[b,] <- r$coefficients[names(estimate)]
      if (!is.null(states)) states[[b]] <- r$engaged
    }
    if (trace) message("Draw ",b," of ",B,"   ",status[b])
  }
  valid <- status=="converged" & stats::complete.cases(draws)
  ok <- sum(valid)
  report <- data.frame(estimate=as.numeric(estimate),se=NA_real_,lower=NA_real_,
                       upper=NA_real_,row.names=names(estimate))
  if (ok>=2L) {
    used <- draws[valid,,drop=FALSE]
    report$se <- apply(used,2L,stats::sd)
    if (interval == "normal") {
      margin <- stats::qnorm((1 - level) / 2, lower.tail = FALSE) * report$se
      report$lower <- report$estimate - margin
      report$upper <- report$estimate + margin
    } else {
      ci <- apply(used,2L,stats::quantile,probs=c((1-level)/2,(1+level)/2),names=FALSE)
      report$lower <- ci[1L,]
      report$upper <- ci[2L,]
    }
  }
  if(ok<B || ok<2L) warning(ok," of ",B," usable resamples. Inspect status before inference.",call.=FALSE)
  list(summary=report,level=level,successful=ok,requested=B,status=status,flags=flags,
       valid=valid,coefficients=draws,indices=index,engaged=states,seed=seed,
       start=start,interval=interval,workers=workers)
}

# Workers receive only the refit settings and trial data, never the parent fit.
.bootstrap_draw <- function(b, index, data, args, hmm, df, keep) {
  tryCatch({
    args$data <- .resample(data, index[b,])
    fitter <- if (is.null(args$engine)) {
      if (hmm) fit_rlhmm else fit_rl
    } else if (hmm) fit_rlhmmddm else fit_rlddm
    r <- do.call(fitter, args)
    if (r$df != df) return(list(status = "covariate variation lost", flags = ""))
    list(status = r$status, flags = paste(r$diagnostics$flags, collapse = ", "),
         coefficients = if (r$converged) coef(r),
         engaged = if (r$converged && keep) r$engaged)
  }, error = function(e) list(status = conditionMessage(e), flags = ""))
}
