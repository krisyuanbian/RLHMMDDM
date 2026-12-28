# Keep multiple starts deterministic and retain the outcome of each attempt.
fit_rlhmmddm <- function(data, start = NULL, q0 = 2, maxit = 2000L,
                         tol = 1e-4, inner = 5L, cores = 1L,
                         engine = c("analytic", "numeric"), trace = FALSE,
                         X = data[["X"]], n_starts = 1L, estimate_q0 = FALSE,
                         initial_state = c("estimate", "stay")) {
  if (!missing(X)) data$X <- X
  engine <- match.arg(engine)
  initial_state <- match.arg(initial_state)
  stay <- initial_state == "stay"
  maxit <- .scalar(maxit,"maxit",1,integer=TRUE)
  inner <- .scalar(inner,"inner",2,integer=TRUE)
  tol <- .scalar(tol,"tol",.Machine$double.eps)
  cores <- .scalar(cores,"cores",1,integer=TRUE)
  q0 <- .scalar(q0,"q0")
  n_starts <- .scalar(n_starts,"n_starts",1,integer=TRUE)
  d <- .trials(data,fitting=TRUE)
  .check_initial_state(initial_state, d$X)
  .check_columns(d$X,attr(start,"design",exact=TRUE))
  sc <- .scaling(d$X)
  q <- ncol(sc$X)
  initial <- .q0_defaults(.defaults(.init,q), d, q0, estimate_q0)
  initial["tau"] <- min(initial[["tau"]],d$minrt/2)
  if (!ncol(d$X) && any(unlist(start)[c("zeta01","zeta11")]!=0,na.rm=TRUE))
    stop("Nonzero starting slopes require X.")
  # Default starts are in scaled units. User-supplied values use original units.
  if(length(start)) {
    raw <- .params(start,.convert(initial,sc,TRUE),d$minrt,fitting=TRUE)
    initial <- .convert(raw,sc,FALSE)
  }
  if (stay) initial <- .stay_initial(initial)
  d$X <- sc$X
  if (!q) {
    d$X <- matrix(numeric(),d$n,0L)
    d$varying <- FALSE
  }
  sc$X <- NULL
  start_log <- data.frame(start=seq_len(n_starts),logLik=NA_real_,converged=FALSE,
                    iterations=NA_integer_,status=rep("",n_starts))
  if (estimate_q0) {
    start_log$initial_q0 <- rep(NA_real_, n_starts)
    start_log$fitted_q0 <- rep(NA_real_, n_starts)
  }
  best <- NULL
  for (s in seq_len(n_starts)) {
    p <- initial
    if (s>1L) {
      # Irrational increments spread the starts without changing the RNG.
      u <- ((s-1L)*sqrt(c(2,3,5,7,11,13))) %% 1
      p[c("pi1","b","beta","alpha0","alpha1","c")] <-
        c(.25+.70*u[1],.35+.30*u[2],.01+.79*u[3],
          initial["alpha0"]*(.7+.6*u[4]),initial["alpha1"]*(.7+.6*u[5]),
          (if(initial["c"]==0) 1 else initial["c"])*(.6+.8*u[6]))
      if (stay) {
        p["zeta10"] <- stats::qlogis(p[["pi1"]])
        p <- .stay_initial(p)
      }
    }
    if (estimate_q0) {
      if (s > 1L) p["q0"] <- initial[["q0"]] * 4^(u[1L] - .5)
      start_log$initial_q0[s] <- p[["q0"]]
    }
    result <- tryCatch(.run_em(d,p,q0,maxit,tol,inner,cores,engine,trace,stay),error=identity)
    if (inherits(result,"error")) {
      start_log$status[s] <- conditionMessage(result)
      next
    }
    if (estimate_q0) start_log$fitted_q0[s] <- result$q0
    start_log[s,2:5] <- list(result$loglik,result$converged,result$iterations,result$status)
    if (is.null(best) || (result$converged && !best$converged) ||
        (result$converged==best$converged && result$loglik>best$loglik)) {
      best <- result
      best$selected_start <- s
    }
  }
  if (is.null(best)) stop("All starts failed. ",start_log$status[1L],call.=FALSE)
  best$starts <- start_log
  best$initial_state <- initial_state
  best$initial <- .convert(initial,sc,TRUE)
  best$coefficients <- .convert(best$coefficients,sc,TRUE)
  best$covariates <- if(q) colnames(d$X) else character()
  if (q > 1L) {
    attr(best$coefficients,"design") <- best$covariates
    attr(best$initial,"design") <- best$covariates
  }
  best$time_varying <- d$varying
  best$scaling <- sc
  best$controls <- list(maxit=maxit,inner=inner,tol=tol,n_starts=n_starts)
  best$diagnostics <- .assess(best,d)
  best
}

.joint_occupancy_cutoff <- .02

# At nearly zero occupancy a state-specific parameter or transition logit
# can keep drifting after the likelihood and the predictions stabilize.
# A single extreme predictor must not trigger this rule on an interior fit.
.boundary_step <- function(X, before, after, e, gain, tol) {
  if (gain < 0 || gain > min(tol, 1e-4)^2 * (1 + abs(e$loglik))) return(FALSE)
  engagement <- mean(e$g1)
  if (min(engagement, 1 - engagement) >= .joint_occupancy_cutoff) return(FALSE)
  active <- if (engagement < .5) c("pi1", "tau", "alpha0") else
    c("pi1", "tau", "alpha1", "b", "c", "beta", if ("q0" %in% names(after)) "q0")
  if (any(abs(after[active] - before[active]) >= tol)) return(FALSE)
  for (k in 0:1) {
    old <- stats::plogis(.linear(X, before, k))
    new <- stats::plogis(.linear(X, after, k))
    if (any(abs(new - old) >= tol)) return(FALSE)
  }
  TRUE
}

# Generalized EM followed by a final pass at the accepted parameters.
.run_em <- function(d,p,q0,maxit,tol,inner,cores,engine,trace,stay=FALSE) {
  analytic <- engine=="analytic"
  e <- .estep(d, p, q0, cores)
  hist <- data.frame(iteration = 0:maxit, logLik = NA_real_, max_change = NA_real_)
  hist$logLik[1L] <- e$loglik
  status <- "iteration limit"
  flat <- 0L
  for (it in seq_len(maxit)) {
    counts <- if (d$varying) e$pair else e$counts
    if (stay) {
      # The first state contributes to the same Bernoulli likelihood as
      # a transition from engagement. Report only actual transitions.
      counts[, "10"] <- counts[, "10"] + e$g0[, 1L]
      counts[, "11"] <- counts[, "11"] + e$g1[, 1L]
    }
    u <- .transitions(p, counts, d$X, inner, analytic)
    if (stay) u <- .stay_initial(u)
    else u["pi1"] <- min(.999,max(.001,mean(e$g1[,1])))
    opt <- .optimize_ddm(d,u,q0,cores,e$g1,e$g0,inner,analytic)
    step <- max(abs(p - opt$p))
    enew <- .estep(d,opt$p,q0,cores)
    if (enew$loglik < e$loglik - 1e-9*(1 + abs(e$loglik))) {
      status <- "likelihood decrease rejected"
      it <- it - 1L
      break
    }
    # Require repeated small nonnegative gains, stable occupied-state
    # parameters and stable transition probabilities across all design rows.
    flat <- if (step >= tol && .boundary_step(d$X, p, opt$p, enew,
                                             enew$loglik - e$loglik, tol))
      flat + 1L else 0L
    e <- enew
    p <- opt$p
    hist$logLik[it+1L] <- e$loglik
    hist$max_change[it+1L] <- step
    if (trace) message(sprintf("Iteration %d   logLik %.6f   max change %.3g",
                               it,e$loglik,step))
    if (step < tol || flat >= 3L) {
      status <- "converged"
      break
    }
  }
  free <- "q0" %in% names(p)
  structure(list(coefficients = p, loglik = e$loglik, q0 = .current_q0(p, q0),
                 estimate_q0 = free, n = d$n, J = d$J,
                 df = 9L + 2L*ncol(d$X) + as.integer(free) - as.integer(stay),
                 model = "RL-HMM-DDM", engine = engine, status = status,
                 converged = status == "converged", iterations = it,
                 boundary_convergence = flat >= 3L,
                 history = hist[seq_len(it+1L),,drop = FALSE],
                 engaged = e$g1, filtered = e$filtered,
                 smoothed_log_odds = e$smoothed_log_odds,
                 subject_loglik = e$subject_loglik, transitions = e$counts),
            class = "rlhmmddm")
}

# Single-state comparator with the same observation and learning model.
fit_rlddm <- function(data, start = NULL, q0 = 2, maxit = 150L,
                      cores = 1L, engine = c("analytic", "numeric"),
                      estimate_q0 = FALSE, lapse = FALSE) {
  if (!is.logical(lapse) || length(lapse) != 1L || is.na(lapse))
    stop("lapse must be TRUE or FALSE.")
  if (lapse) return(.fit_lapse_ddm(data, start, q0, maxit, cores,
                                    match.arg(engine), estimate_q0))
  d <- .trials(data, hmm = FALSE, fitting = TRUE)
  maxit <- .scalar(maxit,"maxit",2,integer = TRUE)
  cores <- .scalar(cores,"cores",1,integer = TRUE)
  q0 <- .scalar(q0,"q0")
  engine <- match.arg(engine)
  initial <- .q0_defaults(.init[.dnames[-1L]], d, q0, estimate_q0)
  initial["tau"] <- min(initial[["tau"]], d$minrt/2)
  p <- .params(start,initial,d$minrt, fitting = TRUE)
  sol <- .optimize_ddm(d,p,q0,cores,rep(1, d$n*d$J),NULL,maxit,engine == "analytic")
  ok <- sol$convergence == 0L
  final <- sol$p
  v <- final[["c"]] * .learn(d, .current_q0(final, q0), final[["beta"]])$z
  ll <- .wiener(d, final[["alpha1"]], v, final[["b"]], final[["tau"]], cores)
  result <- structure(list(coefficients = final, loglik = -sol$objective,
                 subject_loglik = rowSums(matrix(ll, d$n, d$J)),
                 q0 = .current_q0(sol$p, q0), estimate_q0 = estimate_q0,
                 n = d$n, J = d$J, df = 5L + as.integer(estimate_q0), model = "RL-DDM", engine = engine,
                 status = if (ok) "converged" else "optimizer stopped",
                 converged = ok, evaluations = sol$evaluations),class = "rlhmmddm")
  result$initial <- p
  result$controls <- list(maxit = maxit)
  result$diagnostics <- .assess(result,d)
  result
}

# The original one-state interface accepted tol but did not pass it to optim.
RL_DDM <- function(T_mat, A_mat, S_mat, R_mat, q0, alpha0, b0, c0,
                   tau0, beta0, tol = 1e-4, cores = 1L) {
  dat <- list(T_mat=T_mat,A_mat=A_mat,S_mat=S_mat,R_mat=R_mat)
  init <- c(alpha0, b0, c0, tau0, beta0)
  names(init) <- .dnames[-1L]
  result <- fit_rlddm(dat, start = init, q0 = q0, maxit = 100L, cores = cores,
                      engine = "numeric")
  ans <- as.list(result$coefficients)
  names(ans)[1L] <- "alpha"
  ans
}

# Paper-script interface. Preserve the original argument order and gamma layout.
EM_RL_HMM_DDM <- function(T_mat, A_mat, S_mat, R_mat, X, q0, pi10,
                           zeta000, zeta010, zeta100, zeta110,
                           alpha00, alpha10, b0, c0, tau0, beta0,
                           M_max = 100, tol = 1e-4, cores = 1L) {
  if (!is.null(dim(X)) && (length(dim(X))!=2L || ncol(X)!=1L))
    stop("Use fit_rlhmmddm() for multiple or time-varying predictors.")
  data <- list(T_mat=T_mat,A_mat=A_mat,S_mat=S_mat,R_mat=R_mat,X=X)
  initial <- c(pi10,zeta000,zeta010,zeta100,zeta110,alpha00,alpha10,b0,c0,tau0,beta0)
  names(initial) <- names(.init)
  fit <- fit_rlhmmddm(data,initial,q0,M_max,tol,cores=cores,engine="numeric")
  g <- fit$engaged
  ans <- as.list(fit$coefficients)
  ans$gamma <- array(c(1-g,g),dim = c(dim(g),2L))
  ans
}

coef.rlhmmddm <- function(object, ...) object$coefficients
logLik.rlhmmddm <- function(object, ...) {
  structure(object$loglik, nobs = object$n*object$J, df = object$df, class = "logLik")
}
nobs.rlhmmddm <- function(object, ...) object$n*object$J
print.rlhmmddm <- function(x, ...) {
  cat(sprintf("%s    %d participants x %d trials\n",x$model,x$n,x$J))
  cat(sprintf("logLik %.5f    %s   (%s)\n",x$loglik,x$status,x$engine))
  if (!isTRUE(x$estimate_q0)) cat(sprintf("Fixed q0 = %.6g\n", x$q0))
  if (!is.null(x$engaged))
    cat(if (identical(x$initial_state, "stay"))
      "Initial engagement equals P(stay engaged)\n" else
      "Initial engagement estimated separately\n")
  print(stats::setNames(as.numeric(x$coefficients),names(x$coefficients)), ...)
  if(length(x$diagnostics$flags)) cat("Review:",paste(x$diagnostics$flags,collapse=", "),"\n")
  invisible(x)
}

summary.rlhmmddm <- function(object, ...) {
  ans <- list(model = object$model, coefficients = object$coefficients,
              participants = object$n, trials = object$J,
              q0 = object$q0, estimate_q0 = isTRUE(object$estimate_q0),
              BIC = log(nobs(object))*object$df - 2*object$loglik,
              logLik = object$loglik, AIC = 2*(object$df-object$loglik),
              status = object$status, iterations = object$iterations)
  ans$flags <- object$diagnostics$flags
  if (!is.null(object$engaged)) {
    ans$initial_state <- if (is.null(object$initial_state)) "estimate" else object$initial_state
    ans$mean_engagement <- mean(object$engaged)
    ans$transition_coefficients <- transition_coef(object)
    ans$starts <- object$starts
  }
  ans
}

plot_engagement <- function(fit, participant = NULL, filtered = FALSE, ...,
                            style = c("base", "ggplot2")) {
  if (!inherits(fit,"rlhmmddm") || is.null(fit$engaged))
    stop("A switching model is required.")
  z <- if (filtered) fit$filtered else fit$engaged
  if (is.null(participant)) {
    y <- colMeans(z)
  } else {
    i <- .scalar(participant, "participant", 1, nrow(z), integer = TRUE)
    y <- z[i,]
  }
  if (match.arg(style) == "ggplot2") {
    .check_gg(...)
    return(.gg_engagement(y, participant, filtered))
  }
  args <- list(x = seq_along(y), y = y, type = "l", ylim = c(0,1),
               xlab = "Trial", ylab = if (filtered) "Filtered P(engaged)" else "Smoothed P(engaged)",
               col = "#007B7B", lwd = 2)
  do.call(graphics::plot, utils::modifyList(args, list(...)))
  invisible(y)
}
