# Participants are rows; column order is chronological and never sorted here.
.scalar <- function(x, nm, lo = -Inf, hi = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lo || x > hi || (integer && (x != trunc(x) || x > .Machine$integer.max)))
    stop("Invalid ", nm, call. = FALSE)
  if (integer) as.integer(x) else unname(x)
}

.trials <- function(data, hmm = TRUE, fitting = FALSE, rt = TRUE) {
  if (!is.list(data)) stop("data must be a list of trial matrices.")
  nm <- c(if (rt) "T_mat", "A_mat", "S_mat", "R_mat")
  if (!all(nm %in% names(data))) stop("Expected trial matrices: ", paste(nm, collapse = ", "))
  if (anyDuplicated(names(data))) stop("Repeated entries in trial list.")
  mats <- data[nm]
  tt <- if (rt) data[["T_mat"]]
  dims <- dim(data[["A_mat"]])
  n <- dims[1L]
  J <- dims[2L]
  labels <- list(NULL,NULL)
  for (name in nm) {
    x <- mats[[name]]
    if (!is.matrix(x) || !is.numeric(x) || !length(x) ||
        !identical(dim(x), dims) || any(!is.finite(x)))
      stop(name, " must be a complete numeric matrix matching A_mat.")
    for (d in 1:2) {
      a <- labels[[d]]
      b <- dimnames(x)[[d]]
      if (!is.null(b)) labels[[d]] <- b
      if (!is.null(a) && !is.null(b) && !identical(a, b))
        stop("Mismatched trial or participant labels in ", name)
    }
  }
  if (rt && any(tt <= 0)) stop("Response times must be positive seconds.")
  if (!all(data$A_mat %in% 0:1) || !all(data$S_mat %in% 0:1))
    stop("A_mat and S_mat must use 0 and 1.")
  if (any(data$R_mat < 0 | data$R_mat > 1)) stop("Rewards must lie in [0, 1].")
  if (fitting && J < 2L) stop("Fitting requires at least two trials per subject.")
  if (rt && fitting && stats::median(tt)>50)
    warning("Median RT exceeds 50 seconds. If recorded in milliseconds, divide by 1000.",call.=FALSE)
  z <- .design(if(hmm) data[["X"]] else NULL,n,J,labels[[1L]],labels[[2L]])
  # A single constant column contributes only an intercept. Normalize it
  # before checking the initial-state constraint or comparing fold designs.
  # A varying training predictor may be constant in a test fold, so leave
  # prediction and fixed-parameter likelihood evaluation untouched.
  if (fitting && ncol(z$X) == 1L && all(z$X == z$X[1L])) {
    z$X <- matrix(numeric(), n, 0L)
    z$varying <- FALSE
  }
  # Use linear indices into a separate four-cell Q table for each subject.
  base <- matrix(seq_len(n), n, J) + 2 * n * data$S_mat
  list(n = n, J = J, T = if (rt) as.vector(tt) else NULL, A = as.vector(data$A_mat),
       response = as.integer(data$A_mat) + 1L, reward = data$R_mat,
       lo = base, hi = base + n, chosen = base + n * data$A_mat,
       X = z$X, varying = z$varying, minrt = if (rt) min(tt) else NA_real_, labels = labels)
}

.dnames <- c("alpha0", "alpha1", "b", "c", "tau", "beta")
.init <- c(pi1 = .75, zeta00 = -.2, zeta01 = -.2, zeta10 = 1.3, zeta11 = 1.3,
           alpha0 = 1.1, alpha1 = 1.6, b = .7, c = 1.8, tau = .05, beta = .03)
.truth <- c(pi1 = .8, zeta00 = -.5, zeta01 = -.5, zeta10 = 1, zeta11 = 1,
            alpha0 = 1, alpha1 = 1.5, b = .6, c = 2, tau = .1, beta = .05)

.params <- function(x, defaults, minrt = Inf, fitting = FALSE, full = FALSE) {
  if (is.list(x)) {
    if (any(lengths(x)!=1L) || !all(vapply(x,is.numeric,logical(1))))
      stop("Each named parameter must be one number.")
    x <- vapply(x,unname,numeric(1))
  }
  if (length(x)) {
    if (!is.numeric(x) || is.null(names(x)) || anyDuplicated(names(x)) ||
        !all(names(x) %in% names(defaults)) || any(!is.finite(x)))
      stop("Supply finite named parameters with no duplicates or unknown names.")
    defaults[names(x)] <- x
  }
  if (full && !setequal(names(x), names(defaults))) stop("Supply all model parameters.")
  p <- defaults
  if (fitting && "q0" %in% names(p) && p[["q0"]] <= 0)
    stop("Estimated q0 needs a positive starting value.", call. = FALSE)
  a <- p[intersect(c("alpha0","alpha1"), names(p))]
  if (fitting && (any(a < .001 | a > 1e5) || p["b"] < .001 || p["b"] > .999))
    stop("Initial boundary separations must lie in [0.001, 100000] and b in [0.001, 0.999].")
  if (any(a <= 0) ||
      p["b"] <= 0 || p["b"] >= 1 || p["tau"] < 0 || p["tau"] >= minrt ||
      (fitting && p["tau"] == 0))
    stop("Check boundary, starting fraction or tau (must be below every RT).")
  r <- p[intersect(c("pi1", "beta"), names(p))]
  if (any(r < 0 | r > 1) || (fitting && any(r == 0 | r == 1)))
    stop("pi1 and beta must be probabilities, strictly interior for fitting.")
  p
}

# Convert a complete rectangular panel to the list used by the paper scripts.
rl_trials <- function(id, trial, rt = NULL, action, stimulus, reward, X = NULL) {
  m <- length(id)
  cols <- c(list(id, trial, action, stimulus, reward), if (!is.null(rt)) list(rt))
  if (!m || any(lengths(cols) != m) || anyNA(id) || !is.numeric(trial) ||
      any(!is.finite(trial)) || (!is.null(X) && NROW(X) != m))
    stop("Use equally sized vectors with complete IDs and numeric trial indices.")
  ids <- unique(as.character(id))
  times <- sort(unique(trial))
  i <- match(as.character(id), ids)
  j <- match(trial, times)
  at <- i + length(ids) * (j - 1L)
  if (length(ids) * length(times) != m || anyDuplicated(at))
    stop("Need exactly one record per participant and trial. No omissions are imputed.")
  ix <- order(at)
  mat <- function(v) {
    if (!is.numeric(v)) stop("Use numeric columns, not factors.")
    matrix(v[ix], length(ids), length(times), dimnames = list(ids, as.character(times)))
  }
  out <- list(T_mat = if (!is.null(rt)) mat(rt), A_mat = mat(action), S_mat = mat(stimulus),
              R_mat = mat(reward))
  if (!is.null(X)) {
    design <- .design(X,m,1L)$X
    if (ncol(design)) {
      rows <- match(ids,as.character(id))
      xx <- design[rows,,drop=FALSE]
      if (any(design != xx[i,,drop=FALSE])) stop("X must be constant within participant.")
      rownames(xx) <- ids
      out$X <- if(is.null(dim(X))) stats::setNames(xx[,1L],ids) else xx
    }
  }
  if (is.null(rt)) out$T_mat <- NULL
  .trials(out, rt = !is.null(rt))
  out
}
