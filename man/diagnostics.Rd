\name{diagnostics}
\alias{diagnostics}
\alias{compare_models}
\alias{AIC.rlhmmddm}
\alias{BIC.rlhmmddm}
\title{Inspect a fit and compare converged models}
\description{Check convergence, identify parameters near their bounds
and see how often each state occurs. Compare models fitted to the same
trial records using AIC and BIC.}
\usage{
diagnostics(fit)

compare_models(...)

\method{AIC}{rlhmmddm}(object, ..., k = 2)

\method{BIC}{rlhmmddm}(object, ...)
}
\arguments{
  \item{k}{Penalty per estimated parameter for AIC.}
  \item{fit,object}{A fitted choice or joint model.}
  \item{...}{Converged fits to the same observed trial records.
  Supply at least two to \code{compare_models}.}
}
\details{
Start with \code{diagnostics(fit)$flags}. Convergence alone cannot tell
you whether a parameter is well determined. The following checks can
help you decide what to investigate.
\itemize{
  \item Check response-time units if the median exceeds 50 seconds.
  The margin \code{tau_margin} is the shortest response time minus
  the fitted nondecision time.
  \item Inspect estimates near their bounds and compare starting points.
  Converged fits that differ by more than 0.01 log likelihood units may
  have reached different solutions.
  \item For switching fits, \code{occupancy} averages the smoothed state
  probabilities over all trials. The package flags a state below one
  percent occupancy in RL-HMM or two percent in RL-HMM-DDM, and
  transitions within one millionth of zero or one. RL-HMM-DDM also
  flags convergence on a flat likelihood near an empty state.
  \item For choice models, check the reward scale and variation in
  action values if \code{rho} reaches 30. If the chosen action always
  has at least as much fitted value as the alternative and has strictly
  more on at least one trial, the estimate of \code{rho} can diverge.
}

\code{compare_models} requires converged fits. It and the multi-fit
\code{AIC} and \code{BIC} methods check the outcomes and a compact
fingerprint of the trial dimensions, ordered actions, stimuli, rewards
and, for joint models, RTs. Numeric storage type, row names and transition
predictors are excluded. Refit older objects that lack the fingerprint
before comparing them. Check that the likelihood definitions agree.
For mixed choice and joint models use \code{\link{cv_rl}} with the
default history to compare choice forecasts. Use named
arguments to label the fits. BIC uses the total number of observed trials,
consistent with \code{nobs} for these models. This convention differs
from a penalty based on the number of independent participants.}
\value{\code{diagnostics} returns a list with convergence information,
diagnostic flags and a fingerprint of the trial records (\code{panel_id}).
\code{compare_models} returns one row per fit with its model and label,
parameter count, log likelihood, AIC, BIC, differences from the lowest
AIC and BIC, initial action value and whether that value was estimated.
\code{AIC} and \code{BIC} return a number for one model and a data frame
for several.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(10, 15)
m <- fit_rlhmmddm(d)
diagnostics(m)
}
