# Panel summaries use only observed responses and rewards. Compare change
# over the task using nonoverlapping early and late windows.
.rl_panel_stats <- function(data, rt) {
  a <- data$A_mat
  J <- ncol(a)
  early <- seq_len(max(1L, J %/% 3L))
  late <- J + 1L - early
  change <- function(x) mean(x[, late]) - mean(x[, early])
  match <- a == data$S_mat
  out <- c(action1 = mean(a), match = mean(match), reward = mean(data$R_mat),
           action1_change = change(a), match_change = change(match),
           repeated_action = mean(a[, -1L] == a[, -J]))
  if (rt) {
    q <- stats::quantile(as.vector(data$T_mat), c(.1, .5, .9), names = FALSE)
    out <- c(out, rt10 = q[1L], rt50 = q[2L], rt90 = q[3L])
  }
  out
}

replicate_rl <- function(fit, data, reward, reps = 100L, seed = 1235L, level = .95) {
  if (!inherits(fit, "rlhmmddm") || !isTRUE(fit$converged))
    stop("Supply a converged fit.")
  if (missing(reward) || !(is.null(reward) || is.function(reward)))
    stop("Supply reward = NULL for the default task or a function of action and stimulus.")
  reps <- .scalar(reps, "reps", 2, integer = TRUE)
  seed <- .scalar(seed, "seed", 0, integer = TRUE)
  level <- .scalar(level, "level", .Machine$double.eps, 1 - .Machine$double.eps)
  d <- .score_panel(fit, data, support = FALSE)
  if (d$J < 2L) stop("Replication summaries require at least two trials.")
  rt <- .uses_rt(fit)
  observed <- .rl_panel_stats(data, rt)
  X <- if (length(fit$covariates)) data[["X"]] else NULL

  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  on.exit({
    if (!identical(RNGkind(), kind)) suppressWarnings(do.call(RNGkind, as.list(kind)))
    if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(list = ".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old, envir = .GlobalEnv)
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  draws <- t(vapply(seq_len(reps), function(i) {
    sim <- simulate_rl(n = d$n, trials = d$J, model = fit$model,
                       parameters = coef(fit), q0 = fit$q0,
                       stimulus = data$S_mat, X = X, reward = reward)
    .rl_panel_stats(sim, rt)
  }, observed))
  tails <- (1 - level) / 2
  limits <- apply(draws, 2L, stats::quantile, probs = c(tails, 1 - tails),
                  names = FALSE)
  tab <- data.frame(statistic = names(observed), observed = observed,
                    simulated = colMeans(draws), lower = limits[1L, ],
                    upper = limits[2L, ], row.names = NULL)
  list(summary = tab, draws = draws, model = fit$model, reps = reps, seed = seed,
       level = level)
}
