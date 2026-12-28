library(RLHMMDDM)
# A small serial versus two-worker check. Some installations restrict
# local sockets, in which case the documented serial fallback must agree.
set.seed(245)
d <- simulate_rl(24L, 40L, "RL-HMM", parameters = c(zeta10 = 2.1,
    pi1 = plogis(2.1), rho = 3.5, zeta00 = -1.9))
m <- fit_rlhmm(d,initial_state = "stay")
run <- function(n) bootstrap_rlhmmddm(m,d,B=3L,seed=901,workers=n,
                     keep_states=TRUE,start="fitted",interval="normal")
before <- .Random.seed
serial <- run(1L)
fallback <- FALSE
pair <- withCallingHandlers(run(2L),warning=function(w) {
  if (grepl("Cannot start workers",conditionMessage(w),fixed=TRUE)) {
    fallback <<- TRUE
    invokeRestart("muffleWarning")
  }
})
stopifnot(identical(before,.Random.seed), serial$successful == 3L,
          serial$workers == 1L, pair$workers == if (fallback) 1L else 2L)
serial$workers <- pair$workers <- NULL
stopifnot(identical(serial,pair))
