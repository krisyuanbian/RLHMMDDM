library(RLHMMDDM)
set.seed(4012)
d <- simulate_rlhmmddm(16, 25, X = NULL)
models <- list(fit_rl(d), fit_rl(d, lapse = TRUE), fit_rlhmm(d),
               fit_rlddm(d), fit_rlddm(d, lapse = TRUE),
               fit_rlhmmddm(d, maxit = 300L))
test <- lapply(d[c("T_mat", "A_mat", "S_mat", "R_mat")],
               function(m) m[1:3, 1:8])
seed_before <- .Random.seed
for (m in models) {
  joint <- "tau" %in% names(coef(m))
  result <- replicate_rl(m, test, reward = function(a, s) as.numeric(a == s),
                         reps = 4, seed = 72, level = .8)
  tab <- result$summary
  draws <- result$draws
  stopifnot(identical(seed_before, .Random.seed),
            nrow(draws) == 4, ncol(draws) == if (joint) 9 else 6,
            max(abs(draws[, "match"] - draws[, "reward"])) < 1e-12,
            identical(tab$statistic, colnames(draws)),
            all(tab$simulated == colMeans(draws)),
            all(tab$lower <= tab$upper),
            tab$observed[tab$statistic == "action1"] == mean(test$A_mat),
            tab$observed[tab$statistic == "match"] == mean(test$A_mat == test$S_mat),
            tab$observed[tab$statistic == "action1_change"] ==
              mean(test$A_mat[, 7:8]) - mean(test$A_mat[, 1:2]))
  if (joint) stopifnot(abs(tab$observed[tab$statistic == "rt50"] - median(test$T_mat)) < 1e-12)
}

# Simulated actions and rewards use the design alone at fixed coefficients.
f <- models[[1L]]
r <- replicate_rl(f, test, reward = NULL, reps = 4L)
other <- test
other$A_mat <- 1 - other$A_mat
other$R_mat[] <- .3
other$T_mat <- NULL
z <- replicate_rl(f, other, reward = NULL, reps = 4L)
stopifnot(identical(z$draws, r$draws),
          !identical(z$summary$observed, r$summary$observed))
fails <- function(x) inherits(try(force(x), silent = TRUE), "try-error")
stopifnot(fails(replicate_rl(f, test)),
          fails(replicate_rl(f, test, reward = test$R_mat)),
          fails(replicate_rl(f, test, reward = function(a, s) stop("bad reward"))),
          identical(seed_before, .Random.seed))
