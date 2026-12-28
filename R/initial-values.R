# Fixed q0 is passed separately for compatibility with earlier releases.
# When it is a free parameter, the current natural-scale coefficient wins.
.current_q0 <- function(p, fixed) {
  if ("q0" %in% names(p)) p[["q0"]] else fixed
}

# If no reward feeds into a later contrast, the likelihood depends on
# c and q0 only through c * q0, regardless of the engagement states.
.q0_defaults <- function(p, d, q0, estimate_q0) {
  if (!is.logical(estimate_q0) || length(estimate_q0) != 1L || is.na(estimate_q0))
    stop("estimate_q0 must be TRUE or FALSE.", call. = FALSE)
  if (!estimate_q0) return(p)
  if (q0 <= 0) stop("Use a positive q0 to start estimation.", call. = FALSE)
  seen <- logical(4L * d$n)
  for (j in rev(seq_len(d$J))) {
    idx <- d$lo[, j]
    if (any(seen[idx] & d$reward[, j] > 0)) return(c(p, q0 = q0))
    seen[idx] <- TRUE
  }
  stop("Cannot estimate q0 separately from sensitivity. No positive reward is followed ",
       "by the same stimulus for that participant. Use a fixed q0.", call. = FALSE)
}

# For posterior scoring or simulation, an explicit argument can override
# the value in coef(fit), for example in a sensitivity analysis.
.resolve_q0 <- function(parameters, q0, supplied) {
  if (anyDuplicated(names(parameters)) > 0L) stop("Repeated parameter names.")
  if ("q0" %in% names(parameters)) {
    from_fit <- .scalar(parameters[["q0"]], "q0 in parameters")
    if (!supplied) q0 <- from_fit
    parameters <- parameters[names(parameters) != "q0"]
  }
  list(p = parameters, q0 = .scalar(q0, "q0"))
}

# Li et al. (2024) use the probability of remaining engaged on trial one.
# With predictors there is no single transition row at the start of a block.
.check_initial_state <- function(initial_state, X) {
  if (initial_state == "stay" && ncol(X) > 0L)
    stop('initial_state = "stay" requires intercept-only transitions. ',
         'Use X = NULL or initial_state = "estimate".', call. = FALSE)
}

.stay_initial <- function(p) {
  p["pi1"] <- stats::plogis(p[["zeta10"]])
  p
}
