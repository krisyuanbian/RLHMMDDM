# Only model specifications are accepted. Each training fold is fitted from
# scratch with its own design scaling and no access to the test participants.
.cv_models <- function(models) {
  if (is.character(models) && is.null(dim(models))) {
    if (is.null(names(models))) names(models) <- models
    models <- lapply(models, function(m) list(model = m))
  }
  ids <- names(models)
  if (!is.list(models) || !length(models) || is.null(ids) ||
      anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
    stop("Use a model name vector or a list of uniquely named model specifications.")
  lapply(models, function(spec) {
    if (!is.list(spec) || inherits(spec, "rlhmmddm") ||
        anyNA(names(spec)) || anyDuplicated(names(spec)) ||
        any(!nzchar(names(spec))) || !"model" %in% names(spec))
      stop("Supply a model specification with named arguments, not a fitted object.")
    name <- spec[["model"]]
    if (!is.character(name) || length(name) != 1L || is.na(name))
      stop("Each model name must be a single string.")
    fitter <- switch(name,
      RL = , "RL-lapse" = fit_rl,
      "RL-HMM" = fit_rlhmm,
      "RL-DDM" = , "RL-lapse-DDM" = fit_rlddm,
      "RL-HMM-DDM" = fit_rlhmmddm,
      stop("Unknown model: ", name))
    spec$model <- NULL
    allowed <- setdiff(names(formals(fitter)), c("data", "X", "lapse", "..."))
    bad <- setdiff(names(spec), allowed)
    if (length(bad))
      stop("Invalid controls for ", name, ": ", paste(bad, collapse = ", "),
           ". Specify the transition design in data$X and lapses in the model name.")
    if (name %in% c("RL-lapse", "RL-lapse-DDM")) spec$lapse <- TRUE
    list(fitter = fitter, family = name, args = spec, rt = endsWith(name, "-DDM"),
         hmm = name %in% c("RL-HMM", "RL-HMM-DDM"))
  })
}

.cv_folds <- function(folds, n, seed, ids) {
  if (length(folds) != 1L) {
    if (!is.numeric(folds) || !is.null(dim(folds)) || length(folds) != n ||
        any(!is.finite(folds)) || length(unique(folds)) < 2L ||
        !all(sort(unique(folds)) == seq_along(unique(folds))))
      stop("Use one integer per participant with fold labels from 1 to K, K >= 2.")
    if (!is.null(names(folds)) && !is.null(ids) && !identical(names(folds), ids))
      stop("Named folds must follow the participant order in the data.")
    return(as.integer(folds))
  }
  k <- .scalar(folds, "fold count", 2, n, integer = TRUE)
  seed <- .scalar(seed, "seed", 0, integer = TRUE)
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  on.exit({
    if (!identical(RNGkind(), kind)) suppressWarnings(do.call(RNGkind, as.list(kind)))
    if (is.null(old)) rm(list = ".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old, envir = .GlobalEnv)
  })
  set.seed(seed, kind = "Mersenne-Twister", sample.kind = "Rejection")
  sample(rep_len(seq_len(k), n))
}

cv_rl <- function(data, models = c("RL", "RL-HMM"), folds = 5L,
                  seed = 1235L, bins = 10L, history = c("choice", "joint"),
                  on_failure = c("keep", "stop")) {
  history <- match.arg(history)
  on_failure <- match.arg(on_failure)
  bins <- .scalar(bins, "bins", 2L, 1000L, integer = TRUE)
  specs <- .cv_models(models)
  rt <- any(vapply(specs, function(x) x$rt, logical(1)))
  hmm <- any(vapply(specs, function(x) x$hmm, logical(1)))
  panel <- .trials(data, hmm = hmm, fitting = TRUE, rt = rt)
  if (!rt) data$T_mat <- NULL
  if (!ncol(panel$X)) data$X <- NULL
  for (spec in specs) {
    if (spec$hmm && !is.null(spec$args$initial_state))
      .check_initial_state(match.arg(spec$args$initial_state, c("estimate","stay")), panel$X)
  }
  id <- .cv_folds(folds, panel$n, seed, panel$labels[[1L]])
  forecasts <- fits <- vector("list", length(specs) * max(id))
  index <- 0L
  for (fold in seq_len(max(id))) {
    hold <- which(id == fold)
    train <- .resample(data, which(id != fold))
    test <- .resample(data, hold)
    for (label in names(specs)) {
      spec <- specs[[label]]
      index <- index + 1L
      flags <- character()
      result <- tryCatch({
        fit <- do.call(spec$fitter, c(list(data = train), spec$args))
        flags <- fit$diagnostics$flags
        if (!isTRUE(fit$converged))
          stop("Fit did not converge (", fit$status, "). Review the design or fit controls.")
        if (spec$hmm && length(fit$covariates) != ncol(panel$X))
          stop("A transition predictor lost variation. Check the training folds.")
        p <- .predictive_rows(fit, test, history)
        p$participant <- hold[p$participant]
        p$fold <- fold
        p$model <- label
        p
      }, error = identity)
      failed <- inherits(result, "error")
      if (failed && on_failure == "stop")
        stop("Model ", label, ", fold ", fold, ": ", conditionMessage(result), call. = FALSE)
      if (!failed) forecasts[[index]] <- result
      fits[[index]] <- data.frame(model = label, family = spec$family, fold = fold,
        n_train = panel$n - length(hold), n_test = length(hold),
        status = if (failed) "failed" else "converged",
        flags = paste(c(flags, if (failed) conditionMessage(result)), collapse = ", "))
    }
  }
  fits <- do.call(rbind, fits)
  bad <- fits$status != "converged"
  incomplete <- unique(fits$model[bad])
  if (any(bad)) {
    i <- which(bad)[1L]
    warning(sum(bad), " model/fold failure(s). Model ", fits$model[i],
            ", fold ", fits$fold[i], ": ", fits$flags[i],
            " No pooled scores for ", paste(incomplete, collapse = ", "),
            ". See $fits and $partial_predictions.", call. = FALSE)
  }

  # Keep failed models out of every aggregate and plot. Retain all
  # successful folds separately so a partial result cannot win by omission.
  p <- do.call(rbind, forecasts)
  if (is.null(p)) p <- data.frame(model = character(), participant = integer(),
                                  trial = integer(), fold = integer())
  p <- p[order(match(p$model, names(specs)), p$participant, p$trial), , drop = FALSE]
  rownames(p) <- NULL
  if (history == "joint" && nrow(p)) {
    joint <- names(specs)[vapply(specs, function(s) s$family == "RL-HMM-DDM", logical(1))]
    used <- which(p$model %in% joint & p$below_support & p$trial < panel$J)
    if (length(used)) {
      i <- used[1L]
      who <- p$participant[i]
      labels <- panel$labels[[1L]]
      warning("Used choice alone for ", length(used),
              " joint-history update(s) with RT at or below tau. First affected ",
              "participant ", who, if (!is.null(labels)) paste0(" (", labels[who], ")"),
              ", trial ", p$trial[i], ". See below_support in the prediction rows.",
              call. = FALSE)
    }
  }
  partial <- p$model %in% incomplete
  complete <- p[!partial, , drop = FALSE]
  rownames(complete) <- NULL
  out <- if (nrow(complete)) {
    .rl_predictions(complete, bins, history, held_out = TRUE)
  } else {
    structure(list(summary = data.frame(model = character(), n = integer()),
                   participant = data.frame(), calibration = data.frame(),
                   by_trial = data.frame(), predictions = complete,
                   history = history, held_out = TRUE, bins = bins),
              class = "rl_predictions")
  }
  out$folds <- id
  out$fits <- fits
  if (any(bad)) {
    out$incomplete <- incomplete
    out$partial_predictions <- p[partial, , drop = FALSE]
  }
  out
}
