# Conditional predictions use only earlier outcomes for the current trial.
# The coefficients can of course have been estimated from the full panel.
.score_panel <- function(fit,data) {
  if (!inherits(fit,"rlhmmddm")) stop("Expected an RLHMMDDM fit.")
  if (!length(fit$covariates)) data$X <- NULL
  d <- .trials(data)
  if (length(fit$covariates)) .check_columns(d$X,fit$covariates)
  if (fit$coefficients[["tau"]]>=d$minrt)
    stop("Observed RT outside fitted support. Check units and nondecision time.")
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
                                      "transition","q"), cores = 1L, ...) {
  type <- match.arg(type)
  hmm <- !is.null(object$engaged)
  if(!hmm && type %in% c("filtered","engaged","transition","prior"))
    stop("Choose a two-state fit for state probabilities.")
  if(is.null(newdata)) {
    if(type %in% c("filtered","engaged")) return(object[[type]])
    stop("Supply newdata with trial histories and the fitted covariate design.")
  }
  d <- .score_panel(object,newdata)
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
  prior <- as_panel(1)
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
    e <- .estep(d,p,object$q0,.scalar(cores,"cores",1,integer=TRUE))
    if (type=="filtered") return(e$filtered)
    if (type=="engaged") return(e$g1)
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
  m <- .moments(p[["alpha1"]],p[["c"]]*z,p[["b"]])
  if(type=="choice") return(prior*as_panel(m$choice)+(1-prior)*.5)
  lapse <- if(hmm) p[["alpha0"]]^2/4 else 0
  p[["tau"]]+prior*as_panel(m$dt)+(1-prior)*lapse
}

plot_transitions <- function(fit, data, predictor = 1L, ...,
                       style = c("base", "ggplot2")) {
  prob <- stats::predict(fit,data,type="transition")
  d <- .score_panel(fit,data)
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
  do.call(graphics::matplot,utils::modifyList(opts,list(...)))
  graphics::legend("topright",c("After lapse","After engagement"),col=opts$col,
                   pch=opts$pch,bty="n")
  invisible(prob)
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
  do.call(graphics::matplot,utils::modifyList(opts,list(...)))
  graphics::legend("topright",c("Observed","Predicted"),col=opts$col,
                   lty=opts$lty,bty="n",lwd=opts$lwd)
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
  do.call(graphics::matplot,utils::modifyList(opts,list(...)))
  graphics::legend("topright",c("Action 0","Action 1"),col=opts$col,
                   lty=opts$lty,bty="n",lwd=opts$lwd)
  invisible(y)
}
