\name{replicate_rl}
\alias{replicate_rl}
\title{Check simulated behavior against the observed task}
\description{
Check whether the fitted model reproduces patterns in choices, rewards
and response times. Each simulation keeps the observed stimuli, transition
predictors and fitted parameters fixed and generates a new trial history.
}
\usage{
replicate_rl(fit, data, reward, reps = 100L, seed = 1235L, level = .95)
}
\arguments{
  \item{fit}{A converged fit from \code{\link{fit_rl}}, \code{\link{fit_rlhmm}},
  \code{\link{fit_rlddm}} or \code{\link{fit_rlhmmddm}}.}
  \item{data}{Trial matrices as in \code{\link{rl_trials}}, with at least
  two trials and any transition predictors used in the fit. Stimuli and
  covariates must be exogenous, fixed by the design independently of the
  simulated responses.}
  \item{reward}{Required. A function taking an action and a stimulus and
  returning one reward in [0, 1]. Explicitly supply \code{NULL} for the
  default reward mechanism in \code{\link{simulate_rl}}.}
  \item{reps}{Number of simulated panels, at least two. Use several hundred
  or more to estimate tail quantiles.}
  \item{seed}{Nonnegative integer random seed. The caller's generator
  settings and random seed are restored on exit.}
  \item{level}{Central simulated reference probability between zero and one.}
}
\details{
Each replication starts from the fitted initial values and learns from
its own actions and rewards. Use a reward mechanism that matches your task.
If the simulated participant chooses a different action, replaying the
observed reward could reinforce the wrong action. A reward function of action and stimulus
alone cannot represent every adaptive task.

The summaries include the fraction choosing action 1, fraction of
actions matching the binary stimulus, mean reward, changes in action 1
and match fractions, and the fraction repeating the immediately preceding
action within participant. Matching measures accuracy only when the
correct action is the stimulus label. Changes are the last window mean
minus the first window mean. Each window spans the integer part of one
third of the trials, with at least one trial. The joint models also
report the pooled 10th, 50th and 90th response-time percentiles in seconds.

The reference ranges describe panel variation conditional on the fitted
parameters. They exclude estimation uncertainty. They are descriptive
checks, with no adjustment for examining several summaries. For
out-of-sample performance use \code{\link{cv_rl}}.
}
\value{
A list with \code{summary} (statistic name, observed value, simulated mean,
lower and upper empirical quantiles), \code{draws} (one row per simulated
panel), and \code{model}, \code{reps}, \code{seed} and \code{level}.
}
\examples{
set.seed(4012)
d <- simulate_rlhmmddm(16, 25, X = NULL)
m <- fit_rl(d)
if (m$converged) {
  check <- replicate_rl(m, d, reward = NULL, reps = 5L)
  check$summary
}
}
