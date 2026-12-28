# Retrospective summaries (Bian et al., 2025, Section 2.6).
rlhmm_metrics <- function(fit, data, cores = 1L) {
  if (!inherits(fit, "rlhmmddm") || !.uses_rt(fit) || is.null(fit$engaged))
    stop("Supply a two-state RL-HMM-DDM fit.")
  d <- .score_panel(fit, data)
  cores <- .scalar(cores, "cores", 1L, integer = TRUE)
  p <- coef(fit)
  e <- .estep(d, p, fit$q0, cores)
  state <- 1L * (e$g1 >= .5)
  n1 <- rowSums(state)
  n0 <- d$J - n1
  mean_rt <- function(k, n) {
    total <- rowSums(data$T_mat * (state == k))
    total / ifelse(n > 0, n, NA_real_)
  }
  person <- data.frame(engagement = unname(rowMeans(e$smoothed_log_odds)),
                       n_lapsed = unname(n0), n_engaged = unname(n1),
                       rt_lapsed = unname(mean_rt(0L, n0)),
                       rt_engaged = unname(mean_rt(1L, n1)))
  if (!is.null(d$labels[[1L]])) person$participant <- d$labels[[1L]]

  # Keep the pre-trial Q table fixed when comparing the two boundaries.
  drift <- p[["c"]] * .learn(d, fit$q0, p[["beta"]])$z
  boundary <- function(response) {
    x <- d
    x$response <- rep.int(response, length(d$T))
    .wiener0(x, p[["alpha1"]], p[["b"]], p[["tau"]], cores)
  }
  # The common quadratic drift term cancels in the log-density ratio.
  odds <- boundary(2L) - boundary(1L) + p[["alpha1"]] * drift
  if (anyNA(odds)) stop("Undefined conditional action probabilities. Check RTs and parameters.")
  engaged <- matrix(stats::plogis(odds), d$n, d$J, dimnames = d$labels)
  # In the lapse state the two densities coincide for every RT.
  odds[state == 0L] <- 0
  panel <- function(x) matrix(x, d$n, d$J, dimnames = d$labels)
  observed <- ifelse(d$A == 1L, odds, -odds)
  list(participant = person, engagement_rate = colMeans(e$g1), state = state,
       p_action1_engaged = engaged, p_action1 = panel(stats::plogis(odds)),
       action = panel(as.integer(odds >= 0)), p_observed = panel(stats::plogis(observed)),
       eq8_indicator = panel(as.integer(observed >= 0)))
}
