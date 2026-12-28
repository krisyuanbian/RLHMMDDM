# Log probability of the upper boundary. Reflection gives the lower one.
# A rare observed choice can have finite log loss even if its probability
# rounds to zero on the displayed scale.
.log_upper <- function(h, w) {
  x <- abs(h)
  out <- rep(log(w), length(x))
  use <- x > 1e-12
  y <- x[use]
  out[use] <- log(-expm1(-w*y)) - log(-expm1(-y)) +
    pmin(0,h[use])*(1-w)
  out
}

# Forward prediction only. Update engagement AFTER computing a forecast.
.forecast <- function(fit, d, history) {
  p <- coef(fit)
  n <- d$n
  J <- d$J
  hmm <- !is.null(fit$engaged)
  rt <- .uses_rt(fit)
  z <- .learn(d,fit$q0,p[["beta"]])$z
  if (rt) {
    a <- p[["alpha1"]]
    w <- p[["b"]]
    v <- p[["c"]]*z
    h <- 2*a*v
    lp1 <- .log_upper(h,w)
    lp0 <- .log_upper(-h,1-w)
  } else {
    h <- p[["rho"]]*z
    lp1 <- stats::plogis(h,log.p=TRUE)
    lp0 <- stats::plogis(-h,log.p=TRUE)
  }
  log_engaged <- ifelse(d$A==1,lp1,lp0)
  prior <- if ("lapse" %in% names(p)) 1-p[["lapse"]] else 1
  u <- rep(log(prior),n*J)
  l <- rep(log1p(-prior),n*J)
  if (hmm) {
    lp <- .linear(d$X,p,0)
    ep <- .linear(d$X,p,1)
    first <- seq_len(n)
    u[first] <- log(p[["pi1"]])
    l[first] <- log1p(-p[["pi1"]])
    # Default forecasts have the same information for every model. When
    # past RTs are available optionally use their joint density to filter.
    evidence <- log_engaged + log(2)
    if (rt && history=="joint" && J>1L) {
      idx <- seq_len(n*(J-1L))
      # Neither state supports RT <= tau. Keep the marginal choice
      # evidence for that update and resume joint filtering on valid RTs.
      idx <- idx[d$T[idx] > p[["tau"]]]
      if (length(idx)) {
        dd <- d
        dd$T <- d$T[idx]
        dd$response <- d$response[idx]
        evidence[idx] <- .wiener(dd,a,v[idx],w,p[["tau"]],1L) -
          .wiener0(dd,p[["alpha0"]],.5,p[["tau"]],1L)
      }
    }
    for (j in seq_len(J-1L)) {
      i <- first+n*(j-1L)
      k <- if (d$varying) i else first
      odds <- u[i]-l[i]+evidence[i]
      yes <- stats::plogis(odds,log.p=TRUE)
      no <- stats::plogis(-odds,log.p=TRUE)
      u[i+n] <- .lse(yes+stats::plogis(ep[k],log.p=TRUE),
                     no+stats::plogis(lp[k],log.p=TRUE))
      l[i+n] <- .lse(yes+stats::plogis(-ep[k],log.p=TRUE),
                     no+stats::plogis(-lp[k],log.p=TRUE))
    }
  }
  p1 <- exp(.lse(u+lp1,l-log(2)))
  loss <- -.lse(u+log_engaged,l-log(2))
  if (any(!is.finite(c(p1,loss)))) stop("Nonfinite forecasts. Check parameter estimates and RT support.")
  # Limit last-bit floating point roundoff only after calculating log scores.
  p1 <- pmin(1,p1)
  mean_rt <- if (rt) {
    dt0 <- if ("alpha0" %in% names(p)) p[["alpha0"]]^2/4 else 0
    p[["tau"]]+exp(u)*.moments(a,v,w)$dt+exp(l)*dt0
  } else NA_real_
  list(p_action1=p1, log_loss=pmax(0,loss), mean_rt=mean_rt)
}

predictive_diagnostics <- function(fit, data, bins = 10L, history = c("choice","joint")) {
  history <- match.arg(history)
  rows <- .predictive_rows(fit, data, history)
  if (history == "joint" && .uses_rt(fit) && !is.null(fit$engaged) &&
      any(rows$below_support & rows$trial < max(rows$trial)))
    warning("Used choice alone to update engagement when RT <= tau. ",
            "See below_support in predictions.", call. = FALSE)
  .rl_predictions(rows,bins,history,held_out=FALSE)
}

.predictive_rows <- function(fit, data, history) {
  if (!inherits(fit,"rlhmmddm")) stop("Supply a fitted model.")
  if (!fit$converged) warning("Fit did not converge. Interpret predictions with caution.",call.=FALSE)
  rt <- .uses_rt(fit)
  d <- .score_panel(fit, data, support = FALSE)
  pred <- .forecast(fit,d,history)
  p1 <- pred$p_action1
  data.frame(model=fit$model, participant=rep(seq_len(d$n),d$J),
    trial=rep(seq_len(d$J),each=d$n), action=d$A, stimulus=as.vector(data$S_mat),
    reward=as.vector(d$reward), p_action1=p1, log_loss=pred$log_loss,
    brier=(d$A-p1)^2, correct=as.integer((p1>=.5)==d$A),
    rt=if(rt) d$T else NA_real_, mean_rt=pred$mean_rt,
    below_support=if(rt) d$T<=coef(fit)[["tau"]] else NA)
}

# Every row is scored once. Participant scores allow paired comparisons
# without treating serially dependent trials as independent replicates.
.rl_predictions <- function(predictions, bins, history, held_out) {
  bins <- .scalar(bins,"bins",2,1000,integer=TRUE)
  x <- predictions
  x$bin <- pmin(bins,1L+floor(x$p_action1*bins))
  x$model <- factor(x$model,levels=unique(x$model))
  by_groups <- function(keys,fn) {
    groups <- split(seq_len(nrow(x)),x[keys],drop=TRUE,lex.order=TRUE)
    ans <- do.call(rbind,lapply(groups,function(i) {
      y <- x[i,,drop=FALSE]
      cbind(y[1L,keys,drop=FALSE],n=length(i),as.data.frame(as.list(fn(y))))
    }))
    rownames(ans) <- NULL
    ans$model <- as.character(ans$model)
    ans
  }
  score <- function(y) {
    rt <- !all(is.na(y$rt))
    err <- y$mean_rt-y$rt
    c(log_loss=mean(y$log_loss),brier=mean(y$brier),accuracy=mean(y$correct),
      rt_bias=if(rt) mean(err) else NA_real_,rt_mae=if(rt) mean(abs(err)) else NA_real_,
      rt_rmse=if(rt) sqrt(mean(err^2)) else NA_real_,
      below_support=if(rt) sum(y$below_support) else NA_integer_)
  }
  observed <- function(y) c(predicted=mean(y$p_action1),observed=mean(y$action))
  trajectory <- function(y) c(observed(y),mean_rt=mean(y$mean_rt),observed_rt=mean(y$rt),
    observed_match=mean(y$action==y$stimulus),
    predicted_match=mean(ifelse(y$stimulus==1,y$p_action1,1-y$p_action1)))
  structure(list(summary=by_groups("model",score),
    participant=by_groups(c("model","participant"),score),
    calibration=by_groups(c("model","bin"),observed),
    by_trial=by_groups(c("model","trial"),trajectory),
    predictions=predictions,history=history,held_out=held_out,bins=bins),
    class="rl_predictions")
}

print.rl_predictions <- function(x,...) {
  cat(if(x$held_out) "Held-out participants" else "Fixed fit (may be in-sample)",
      " | earlier",if(x$history=="joint") "choices and available RTs" else "choices only","\n")
  print(x$summary,row.names=FALSE,...)
  if (length(x$incomplete))
    cat("Incomplete folds for ", paste(x$incomplete, collapse = ", "),
        ". Inspect x$fits for details.\n", sep = "")
  invisible(x)
}

plot.rl_predictions <- function(x, type = c("calibration","choice","rt","match"), ...,
                                style = c("base","ggplot2")) {
  type <- match.arg(type)
  if (!NROW(x$summary) || !NROW(x$by_trial))
    stop("No model completed every fold. Inspect x$fits.", call. = FALSE)
  cal <- type=="calibration"
  d <- if(cal) x$calibration else x$by_trial
  if (type=="rt") {
    d <- d[!is.na(d$mean_rt),,drop=FALSE]
    if (!nrow(d)) stop("No joint response-time models to plot.")
  }
  models <- unique(d$model)
  cols <- grDevices::hcl.colors(length(models),"Dark 3")
  y <- switch(type, calibration="observed", choice="predicted", rt="mean_rt",
              match="predicted_match")
  obs <- switch(type,rt="observed_rt",match="observed_match","observed")
  axis <- if(cal) "predicted" else "trial"
  yl <- switch(type,calibration="Observed fraction of action 1",choice="Fraction choosing action 1",
               rt="Mean response time (s)",match="Fraction matching the stimulus")
  if (match.arg(style) == "ggplot2") {
    .check_gg(...)
    return(.gg_forecasts(x, d, type, y, obs, yl))
  }
  lim <- if (type=="rt") range(d[[obs]],d[[y]]) else c(0,1)
  args <- list(x=d[[axis]],y=d[[y]],type="n",ylim=lim, bty="l",
               xlab=if(cal) "Predicted probability of action 1" else "Trial",
               ylab=yl, main=if(x$held_out) "Held-out participants" else "Fixed-fit predictions")
  if (cal) args$xlim <- c(0,1)
  # Base graphics consumes par(new = TRUE) on the next high-level plot.
  mar <- graphics::par("mar")
  on.exit(graphics::par(mar = mar, new = FALSE))
  key <- .plot_key(c(if (!cal) "Observed", models))
  do.call(graphics::plot,utils::modifyList(args,list(...)))
  if (cal) graphics::abline(0,1,lty=2,col="#777777")
  else {
    seen <- d$model==models[1L]
    graphics::lines(d$trial[seen],d[[obs]][seen],type="o",pch=16,cex=.5,col="#454545")
  }
  for (i in seq_along(models)) {
    a <- d[d$model==models[i],,drop=FALSE]
    graphics::lines(a[[axis]],a[[y]],col=cols[i],lwd=1.6)
    if(cal || nrow(a)==1L) graphics::points(a[[axis]],a[[y]],col=cols[i],pch=16,
                            cex=if(cal) .6+sqrt(a$n/max(a$n)) else 1)
  }
  key(col=c(if(!cal) "#454545",cols),lty=1,lwd=1.6)
  invisible(d)
}
