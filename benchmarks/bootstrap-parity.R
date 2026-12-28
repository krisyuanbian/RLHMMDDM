# Run after installation, outside CRAN checks. Compare identical resamples.
library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(14L, 20L)
m <- fit_rlhmmddm(d)
stopifnot(m$converged)
run <- function(n) suppressWarnings(bootstrap_rlhmmddm(
  m, d, B = 4L, seed = 1L, keep_states = TRUE, workers = n,
  interval = "normal", start = "fitted"))
before <- .Random.seed
serial <- run(1L)
pair <- run(2L)
stopifnot(identical(.Random.seed, before), serial$successful >= 2L,
          pair$workers == 2L, serial$workers == 1L)
pair$workers <- serial$workers <- NULL
stopifnot(identical(serial, pair))
cat("Serial and two-worker bootstrap outputs match. Random state restored.\n")
