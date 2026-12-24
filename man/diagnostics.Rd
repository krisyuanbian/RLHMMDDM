\name{diagnostics}
\alias{diagnostics}
\alias{compare_models}
\title{Inspect a fit and compare converged models}
\description{Report numerical, state-occupancy and probability checks.}
\usage{
diagnostics(fit)

compare_models(...)
}
\arguments{
  \item{fit}{An RL-DDM or RL-HMM-DDM fit.}
  \item{...}{At least two converged fits to the same observed trial records.}
}
\details{Diagnostic flags are screening heuristics. Inspect a median RT over
50 seconds, a nearly zero nondecision margin, boundary estimates, a state
averaging below one percent occupancy, transition probabilities within
one millionth of zero or one, or converged starts differing by more than
0.01 log likelihood units. A small EM step alone does not establish
identification or a global maximum. Check units and the data design.
Comparison checks panel dimensions and convergence. The caller must verify
that the actual observations and likelihood definitions agree. Use named
arguments to label the fits. BIC uses the total number of observed trials,
consistent with \code{nobs} for these models. This convention differs
from a penalty based on the number of independent participants.}
\value{A list of diagnostics and flags, or a data frame of model names,
parameter counts, log likelihood, AIC and BIC, differences from each
minimum, the initial value, its estimation indicator and the fit label.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(10, 15)
m <- fit_rlhmmddm(d, maxit = 2L)
diagnostics(m)
}
