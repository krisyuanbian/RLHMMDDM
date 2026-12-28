# Resolve one transition design for simulation, fitting and fixed-parameter scoring.
# Rows of a time-dependent design run by subject within transition.
.design <- function(X, n, J, ids = NULL, trials = NULL) {
  if (is.null(X)) X <- matrix(numeric(), n, 0L)
  if (is.data.frame(X)) {
    if (!all(vapply(X, is.numeric, logical(1))))
      stop("Use numeric columns or encode factors with model.matrix().")
    auto <- .row_names_info(X, type = 1L) < 0L
    X <- as.matrix(X)
    if (auto) rownames(X) <- NULL
  }
  varying <- length(dim(X)) == 3L
  if (is.null(dim(X))) X <- matrix(X, ncol = 1L, dimnames = list(names(X), "X1"))
  if (!is.numeric(X) || !(is.matrix(X) || varying) || nrow(X) != n || any(!is.finite(X)))
    stop("X must have finite numeric values and one row per participant.")
  if (!is.null(ids) && !is.null(rownames(X)) && !identical(ids,rownames(X)))
    stop("X rows must match participant order in the trial matrices.")
  if (varying) {
    if (J < 2L || dim(X)[2L] != J-1L || !dim(X)[3L])
      stop("Time-varying X requires dimensions n by (trials - 1) by predictors.")
    if (!is.null(trials) && !is.null(dimnames(X)[[2L]]) &&
        !identical(dimnames(X)[[2L]],trials[-J]))
      stop("Transition labels must match the preceding trial indices.")
    X <- matrix(X,n*(J-1L),dim(X)[3L],dimnames=list(NULL,dimnames(X)[[3L]]))
  }
  if (anyNA(colnames(X))) stop("Missing predictor name.")
  if ("(Intercept)" %in% colnames(X)) {
    if (sum(colnames(X) == "(Intercept)") != 1L || any(X[,"(Intercept)"] != 1))
      stop("Invalid explicit intercept.")
    X <- X[,colnames(X) != "(Intercept)",drop=FALSE]
  }
  if (ncol(X) && is.null(colnames(X))) colnames(X) <- paste0("X",seq_len(ncol(X)))
  if (anyNA(colnames(X)) || anyDuplicated(colnames(X)) || any(!nzchar(colnames(X))))
    stop("Use distinct, nonempty predictor names.")
  if (varying && !ncol(X)) stop("Use X = NULL for intercepts only.")
  storage.mode(X) <- "double"
  list(X=X, varying=varying)
}

.znames <- function(k,q) paste0("zeta", k, 0:q)
.defaults <- function(template,q) {
  # Keep the two zero placeholders for old code when q = 0.
  if (q==1L) return(template)
  out <- template["pi1"]
  for (k in 0:1) {
    nm <- .znames(k,max(q,1L))
    out <- c(out,stats::setNames(c(template[[nm[1L]]],rep(0,length(nm)-1L)),nm))
  }
  c(out,template[.dnames])
}

.linear <- function(X,p,k) {
  nm <- .znames(k,ncol(X))
  eta <- if (!ncol(X)) rep(p[[nm[1L]]],nrow(X)) else
    if (ncol(X)==1L) p[[nm[1L]]] + p[[nm[2L]]]*X[,1L] else
    p[[nm[1L]]] + as.vector(X %*% p[nm[-1L]])
  if (any(!is.finite(eta))) stop("Non-finite transition predictor. Check X and coefficients.")
  unname(eta)
}

# Transform predictors to [0,1] for the EM stopping rule and transition steps.
# The paper's 0/1 predictor is unchanged.
.scaling <- function(X) {
  q <- ncol(X)
  left <- vapply(seq_len(q),function(i) min(X[,i]),0)
  span <- vapply(seq_len(q),function(i) max(X[,i]),0) - left
  if (any(!is.finite(span))) stop("Rescale X to avoid overflow.")
  if (q==1L && span[1L]==0) return(list(X=X[,FALSE,drop=FALSE],left=left,span=span))
  if (any(span==0)) stop("Remove constant predictors. The model includes intercepts.")
  Z <- if(q) sweep(sweep(X,2L,left),2L,span,"/") else X
  if (q && qr(cbind(1,Z))$rank < q+1L)
    stop("Transition design is rank deficient. Remove redundant columns or one dummy level.")
  list(X=Z,left=left,span=span)
}

# Coefficients and supplied starts use original units outside the optimizer.
.convert <- function(p, sc, to_raw) {
  q <- length(sc$left)
  if (!q) return(p)
  for (k in 0:1) {
    z <- .znames(k,q)
    b <- z[-1L]
    if (to_raw) {
      p[b] <- if (any(sc$span==0)) 0 else p[b]/sc$span
      p[z[1L]] <- p[z[1L]] - sum(p[b]*sc$left)
    } else {
      p[z[1L]] <- p[z[1L]] + sum(p[b]*sc$left)
      p[b] <- p[b]*sc$span
    }
  }
  if (any(!is.finite(p))) stop("Cannot transform transition coefficients. Rescale X.")
  p
}

.check_columns <- function(X, expected) {
  if (!is.null(expected) && !identical(as.character(colnames(X)),as.character(expected)))
    stop("X column names and order must match the fitted model.")
}

transition_coef <- function(fit) {
  if (!inherits(fit,"rlhmmddm") || is.null(fit$engaged))
    stop("Use a two-state fit.")
  q <- length(fit$covariates)
  a <- rbind(fit$coefficients[.znames(0,q)],fit$coefficients[.znames(1,q)])
  dimnames(a) <- list(c("lapse_to_engaged","engaged_to_engaged"),
                      c("(Intercept)",fit$covariates))
  a
}
