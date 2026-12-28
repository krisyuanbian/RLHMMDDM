# Conditional predictions use only earlier outcomes for the current trial.
# The coefficients can of course have been estimated from the full panel.
.check_support <- function(d, tau, through = d$J) {
  if (tau < d$minrt || through == 0L) return(invisible(NULL))
  bad <- which(d$T[seq_len(d$n * through)] <= tau)
  if (!length(bad)) return(invisible(NULL))
  index <- bad[1L] - 1L
  label <- function(k, i) {
    labels <- d$labels[[k]]
    if (is.null(labels)) return(as.character(i))
    paste0(i, " (", labels[i], ")")
  }
  stop("Observed RT outside fitted support at participant ",
       label(1L, index %% d$n + 1L), ", trial ", label(2L, index %/% d$n + 1L),
       ". RT must exceed tau = ", signif(tau, 6L), " seconds.", call. = FALSE)
}

.score_panel <- function(fit, data, support = TRUE, history_only = FALSE) {
  if (!inherits(fit,"rlhmmddm")) stop("Expected an RLHMMDDM fit.")
  if (!length(fit$covariates)) data$X <- NULL
  d <- .trials(data, rt = .uses_rt(fit))
  if (length(fit$covariates)) .check_columns(d$X,fit$covariates)
  if (support && .uses_rt(fit))
    .check_support(d, fit$coefficients[["tau"]], if (history_only) d$J - 1L else d$J)
  d
}

# Hitting probability and unconditional mean decision time for unit noise.
.moments <- function(a,v,w) {
  h <- 2*a*v
  small <- abs(h)<1e-6
  pr <- rep(w,length(h))
  pos <- h>0 & !small
  neg <- h<0 & !small
  pr[pos] <- expm1(-w*h[pos])/expm1(-h[pos])
  pr[neg] <- exp((1-w)*h[neg])*expm1(w*h[neg])/expm1(h[neg])
  pr[small] <- w+w*(1-w)*h[small]/2
  tm <- rep(a*a*w*(1-w),length(h))
  tm[!small] <- a*(pr[!small]-w)/v[!small]
  list(choice=pr,dt=tm)
}

predict.rlhmmddm <- function(object, newdata = NULL,
                             type = c("choice","rt","prior","filtered","engaged",
                                      "transition","q","smoothed_log_odds"), cores = 1L, ...) {
  type <- match.arg(type)
  hmm <- !is.null(object$engaged)
  if(!hmm && type %in% c("filtered","engaged","transition","prior","smoothed_log_odds"))
    stop("Choose a two-state fit for state probabilities.")
  if(is.null(newdata)) {
    if (type %in% c("filtered", "engaged", "smoothed_log_odds") &&
        !is.null(object[[type]])) return(object[[type]])
    stop("Supply newdata with trial histories and the fitted covariate design.")
  }
  if (type=="rt" && !.uses_rt(object)) stop("An RT prediction needs a joint model.")
  history_only <- type %in% c("prior", "choice", "rt")
  d <- .score_panel(object, newdata, support = hmm && !type %in% c("q", "transition"),
                    history_only = history_only)
  p <- coef(object)
  n <- d$n
  J <- d$J
  as_panel <- function(y) matrix(y,n,J,dimnames=d$labels)
  if(type=="q") {
    q <- rep(c(object$q0,0,0,object$q0),each=n)
    lo <- hi <- as_panel(0)
    for (j in seq_len(J)) {
      lo[,j] <- q[d$lo[,j]]
      hi[,j] <- q[d$hi[,j]]
      idx <- d$chosen[,j]
      q[idx] <- q[idx]+p[["beta"]]*(d$reward[,j]-q[idx])
    }
    return(list(lower=lo,upper=hi,contrast=hi-lo))
  }
  prior <- as_panel(if ("lapse" %in% names(p)) 1-p[["lapse"]] else 1)
  if(hmm) {
    a <- stats::plogis(.linear(d$X,p,0))
    b <- stats::plogis(.linear(d$X,p,1))
    if(type=="transition") {
      if (!d$varying) {
        out <- cbind(lapse_to_engaged=a,engaged_to_engaged=b)
        rownames(out) <- d$labels[[1L]]
        return(out)
      }
      return(array(c(a,b),c(n,J-1L,2L),dimnames=list(d$labels[[1L]],
        d$labels[[2L]][-J],c("lapse_to_engaged","engaged_to_engaged"))))
    }
    if (!history_only || J > 1L) {
      e <- if (.uses_rt(object))
        .estep(d, p, object$q0, .scalar(cores,"cores",1,integer=TRUE), history_only)
      else .choice_estep(d, p, object$q0, history_only)
      if (type=="filtered") return(e$filtered)
      if (type=="engaged") return(e$g1)
      if (type=="smoothed_log_odds") return(e$smoothed_log_odds)
    }
    prior[,1L] <- p[["pi1"]]
    if (J>1L) {
      filt <- e$filtered[,-J,drop=FALSE]
      if (d$varying) {
        dim(a) <- dim(b) <- dim(filt)
      }
      prior[,-1L] <- (1-filt)*a + filt*b
    }
    if (type=="prior") return(prior)
  }
  z <- .learn(d,object$q0,p[["beta"]])$z
  if (!.uses_rt(object))
    return(prior*as_panel(stats::plogis(p[["rho"]]*z))+(1-prior)*.5)
  m <- .moments(p[["alpha1"]],p[["c"]]*z,p[["b"]])
  if(type=="choice") return(prior*as_panel(m$choice)+(1-prior)*.5)
  lapse <- if("alpha0" %in% names(p)) p[["alpha0"]]^2/4 else 0
  p[["tau"]]+prior*as_panel(m$dt)+(1-prior)*lapse
}

plot_transitions <- function(fit, data, predictor = 1L, ...,
                       style = c("base", "ggplot2")) {
  prob <- stats::predict(fit,data,type="transition")
  d <- .score_panel(fit, data, support = FALSE)
  if (!ncol(d$X)) {
    x <- 1
    y <- prob[1,,drop=FALSE]
    nm <- "Intercept only"
  } else {
    if (is.character(predictor)) predictor <- match(predictor,colnames(d$X))
    k <- .scalar(predictor,"predictor",1,ncol(d$X),integer=TRUE)
    x <- d$X[,k]
    nm <- colnames(d$X)[k]
    y <- matrix(prob,ncol=2L)
  }
  if (match.arg(style) == "ggplot2") {
    .check_gg(...)
    return(.gg_transitions(x, y, nm, ncol(d$X)))
  }
  cols <- c("#00766C","#B14C24")
  opts <- list(x=x,y=y,col=cols,pch=c(16,2),xlab=nm,
               ylab="Probability of engagement on next trial",ylim=c(0,1))
  .matplot_with_key(opts, list(...), c("After lapse","After engagement"), points = TRUE)
  invisible(prob)
}

.matplot_with_key <- function(opts, extra, labels, points = FALSE) {
  opts <- utils::modifyList(opts, extra)
  # An overlay uses the existing axes and has no margin of its own.
  if (isTRUE(opts$add)) return(do.call(graphics::matplot, opts))
  # Base graphics consumes par(new = TRUE) on the next high-level plot.
  mar <- graphics::par("mar")
  on.exit(graphics::par(mar = mar, new = FALSE))
  key <- .plot_key(labels)
  do.call(graphics::matplot, opts)
  if (points) key(col = opts$col, pch = opts$pch)
  else key(col = opts$col, lty = opts$lty, lwd = opts$lwd)
}

# Reserve a strip below the x-axis for the legend. Measure labels in
# physical units so a narrow device or a long model name adds rows.
.plot_key <- function(labels) {
  # Advance first so layout() reports this panel's dimensions. The next
  # high-level plot will reuse the open panel through par(new = TRUE).
  graphics::plot.new()
  s <- graphics::par(c("fin", "pin", "mai", "cin", "cex"))
  size <- .85
  ch <- s$cin * s$cex * size
  width <- function(x) graphics::strwidth(x, units = "inches", cex = size)
  room <- s$fin[1L] - 5 * ch[1L]
  # Keep oversized names distinct even if they share a long prefix.
  for (i in which(width(labels) > room)) {
    k <- max(1, floor(nchar(labels[i]) * room / width(labels[i])))
    repeat {
      short <- paste0(substr(labels[i], 1L, k), "... [", i, "]")
      if (k <= 1 || width(short) <= room) break
      k <- k - 1L
    }
    labels[i] <- short
  }
  columns <- max(1L, floor((s$fin[1L] - ch[1L]) / (max(width(labels)) + 4*ch[1L])))
  rows <- ceiling(length(labels)/columns)
  height <- (rows + 1) * ch[2L]
  scale <- min(1, .45 * s$pin[2L] / height)
  height <- height * scale
  graphics::par(mai = s$mai + c(height, 0, 0, 0), new = TRUE)
  function(...) graphics::legend(
    x = graphics::grconvertX(.5, "nfc", "user"),
    y = graphics::grconvertY(.5 * height / s$fin[2L], "nfc", "user"),
    legend = labels, xpd = TRUE, xjust = .5, yjust = .5,
    ncol = ceiling(length(labels)/rows), cex = size * scale, bty = "n", ...)
}

plot_behavior <- function(fit, data, type = c("choice","rt"), ...,
                       style = c("base", "ggplot2")) {
  type <- match.arg(type)
  obs <- if(type=="choice") data$A_mat else data$T_mat
  pred <- stats::predict(fit,data,type=type)
  y <- cbind(observed=colMeans(obs),predicted=colMeans(pred))
  if (match.arg(style) == "ggplot2") {
    .check_gg(...)
    return(.gg_behavior(y, type))
  }
  opts <- list(x=seq_len(nrow(y)),y=y,type="l",lty=c(1,2),lwd=2,
               col=c("#414752","#00766C"),xlab="Trial",
               ylab=if(type=="choice") "Fraction choosing action 1" else "Mean RT (s)")
  .matplot_with_key(opts, list(...), c("Observed","Predicted"))
  invisible(y)
}

plot_values <- function(fit,data,participant=1L, ...,
                       style = c("base", "ggplot2")) {
  q <- stats::predict(fit,data,type="q")
  i <- .scalar(participant,"participant",1,nrow(q$lower),integer=TRUE)
  y <- cbind(lower=q$lower[i,],upper=q$upper[i,])
  if (match.arg(style) == "ggplot2") {
    .check_gg(...)
    return(.gg_values(y, data$S_mat[i,], i))
  }
  opts <- list(x=seq_len(nrow(y)),y=y,col=c("#00766C","#B14C24"),type="l",
               lty=c(1,2),lwd=2,xlab="Trial",ylab="Pre-trial Q for presented stimulus")
  .matplot_with_key(opts, list(...), c("Action 0","Action 1"))
  invisible(y)
}
