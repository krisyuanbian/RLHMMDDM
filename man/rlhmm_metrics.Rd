\name{rlhmm_metrics}
\alias{rlhmm_metrics}
\title{Summarize engagement and classify actions conditional on response time}
\description{Calculate the retrospective participant and trial measures
in Section 2.6 of Bian, Guo and Wang (2025) for a two-state model.}
\usage{
rlhmm_metrics(fit, data, cores = 1L)
}
\arguments{
  \item{fit}{A two-state fit returned by \code{\link{fit_rlhmmddm}}.}
  \item{data}{A complete trial panel including the fitted covariate design.
  Response times must exceed the fitted nondecision time.}
  \item{cores}{Threads per Wiener density evaluation.}
}
\details{
Equation (7) assigns a trial to engagement when its smoothed probability
is at least one half. This state estimate uses the observed actions
and response times throughout the panel, including the current trial.
The resulting classifications are retrospective. For predictions
using only earlier outcomes at the given coefficients, see
\code{\link{predict.rlhmmddm}}.

For a known state and observed response time, the probability of action 1
is the upper-boundary density divided by the sum of both boundary densities.
Both densities use the same pre-trial action values. The lapse state gives
probability one half. Equation (8) in the paper thresholds the probability
of the \emph{observed} action. This indicator and an action-1 classification
can differ when action 0 is observed. Both are returned explicitly.

The engagement score in equation (9) is the mean smoothed log odds
over trials. Direct log-scale evaluation preserves information when
a probability rounds to zero or one. Equation (10) averages observed
response times within each classified state. An empty state gives
\code{NA} for that participant.
}
\value{A list containing
  \item{participant}{Data frame in panel order with the engagement score,
  numbers of lapsed and engaged trials, mean response times in seconds
  in the two states and any available participant labels.}
  \item{engagement_rate}{Mean smoothed engagement probability at each trial.}
  \item{state}{Participant-by-trial state assignments (1 for engaged).}
  \item{p_action1_engaged}{Probability matrix for action 1 conditional on
  the observed response time and an engaged state.}
  \item{p_action1, action}{Probability of action 1 given response time and
  the classified state, and its binary classification (ties select 1).}
  \item{p_observed, eq8_indicator}{Probability of the observed action given
  response time and the classified state, and its indicator for a
  probability of at least one half.}
}
\references{Bian, Y., Guo, X. and Wang, Y. (2025).
Joint modeling for learning decision-making dynamics in behavioral experiments.
\doi{10.1214/25-AOAS2112}.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(14, 20)
fit <- fit_rlhmmddm(d)
if (fit$converged) {
  result <- rlhmm_metrics(fit, d)
  head(result$participant)
}
}
