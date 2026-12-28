library(RLHMMDDM)
set.seed(82)
panel <- simulate_rlhmmddm(24L, 24L, X = NULL)
d <- panel[c("A_mat", "S_mat", "R_mat")]
before <- .Random.seed
opts <- list(base = list(model = "RL"), alternative = list(model = "RL", q0 = 1))
v <- cv_rl(d, opts, folds = 3L, seed = 82L)
stopifnot(identical(before, .Random.seed),
          isTRUE(v$held_out), all(v$summary$n == length(d$A_mat)),
          nrow(v$fits) == 6L, all(v$fits$n_train == 16L), all(v$fits$n_test == 8L),
          all(v$predictions$fold == v$folds[v$predictions$participant]),
          all(v$predictions$action == d$A_mat[cbind(v$predictions$participant,
                                                      v$predictions$trial)]),
          all(table(v$predictions$model, v$predictions$participant,
                    v$predictions$trial) == 1L))
# Reproduce a complete test fold with a direct training-only fit.
rows <- function(data, i) lapply(data, function(x) x[i, , drop = FALSE])
hold <- which(v$folds == 2L)
train <- rows(d, -hold)
test <- rows(d, hold)
m <- fit_rl(train, q0 = 1)
prob <- predict(m, test, type = "choice")
v2 <- subset(v$predictions, model == "alternative" & fold == 2L)
indices <- cbind(match(v2$participant, hold), v2$trial)
stopifnot(max(abs(v2$p_action1 - prob[indices])) < 1e-10)

# Changing test participants' last choices cannot enter any forecast for
# this fold. The RL fit also has no dependence on the response time field.
revised <- d
revised$A_mat[hold,24L] <- 1 - revised$A_mat[hold,24L]
revised$T_mat <- matrix(NA_real_, 24L, 24L)
again <- cv_rl(revised, c(base = "RL"), folds = v$folds)
stopifnot(identical(v$folds, again$folds),
          identical(subset(v$predictions, model == "base" & fold == 2L)$p_action1,
                    subset(again$predictions, fold == 2L)$p_action1))

# A mixed comparison uses one participant split across both observation types.
mixed <- cv_rl(panel, c("RL", "RL-DDM"), folds = 2L)
stopifnot(nrow(mixed$predictions) == 2L * length(panel$A_mat),
          all(is.finite(mixed$predictions$p_action1)),
          all(is.finite(subset(mixed$predictions, model == "RL-DDM")$mean_rt)),
          all(is.na(subset(mixed$predictions, model == "RL")$mean_rt)))

fails <- function(expr, pattern = "") {
  msg <- tryCatch({ force(expr); NULL }, error = conditionMessage)
  stopifnot(!is.null(msg), grepl(pattern, msg, fixed = TRUE))
}
fails(cv_rl(d, "RL-DDM"))
fails(cv_rl(d, c("RL", "RL")))
fails(cv_rl(d, "UNKNOWN"))
fails(cv_rl(d, "RL", bins = 1L))
fails(cv_rl(d, "RL", folds = 25L))
fails(cv_rl(d, "RL", folds = rep(c(1L, 3L), 12L)))
fails(cv_rl(d, list(original = m)))
fails(cv_rl(d, list(base = list(model = "RL", max = 1L))))
fails(cv_rl(d, list(base = list(model = "RL", lapse = TRUE))))
fails(cv_rl(d, list(switching = list(model = "RL-HMM", X = 1:24))))
fails(cv_rl(panel, list(switching = list(model = "RL-HMM-DDM",
            maxit = 1L, tol = 1e-12)), folds = 2L, on_failure = "stop"),
      "Model switching, fold 1")
