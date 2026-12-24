\name{bootstrap_rlhmmddm}
\alias{bootstrap_rlhmmddm}
\title{Refit complete participant sequences in bootstrap samples}
\description{Sample participants with replacement, keeping each participant's
trial history and covariates together. Fit either model and summarize
coefficient uncertainty by the bootstrap standard deviation and quantiles.}
\usage{
bootstrap_rlhmmddm(fit, data, B = 100L, level = .95,
                   seed = NULL, maxit = NULL, cores = 1L,
                   keep_states = FALSE, trace = FALSE)
}
\arguments{
  \item{fit}{Converged single-state or two-state fit.}
  \item{data}{Original panel including \code{data$X} for a fitted transition
  design. If the fit overrode the design, set \code{data$X} accordingly.}
  \item{B}{Number of participant resamples. Use enough draws for stable tails.}
  \item{level}{Two-sided percentile interval coverage between zero and one.}
  \item{seed}{Optional integer seed. The caller's random state is restored when supplied.}
  \item{maxit}{Iteration limit per refit. Defaults to at least 200.}
  \item{cores}{Threads per WienR call. Draws are sequential.}
  \item{keep_states}{Retain engagement matrices for successful two-state draws.}
  \item{trace}{Report each attempt.}
}
\details{Refits use the original engine. If the original fit estimated
\code{q0}, each resample re-estimates it starting at the fitted value.
Otherwise the specified value remains fixed. The switching
model reuses the number of starts, inner limit and tolerance with default
starting values. Failed, rank-deficient and nonconverged fits are excluded.
A different number of active coefficients disqualifies a draw.
Inspect status and flags. Excluding failed draws can distort inference.
Percentile intervals are descriptive when parameters are near boundaries.}
\value{A list containing \code{summary} (estimate, standard error and percentile
limits), \code{level}, \code{successful}, \code{requested}, \code{status},
\code{flags}, \code{valid}, \code{coefficients}, \code{indices}, \code{seed}
and optionally \code{engaged}. Row b of \code{indices} identifies the
original participants in draw b, including duplicates, in resampled order.
Excluded draws have missing coefficient rows. Fewer than two successes give
missing standard errors and limits.}
\examples{
\dontrun{
set.seed(1235)
d <- simulate_rlhmmddm(100, 100)
m <- fit_rlhmmddm(d)
b <- bootstrap_rlhmmddm(m, d, B = 500, seed = 390)
table(b$status)
b$summary
}
}
