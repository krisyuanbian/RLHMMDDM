\name{rlhmm_posterior}
\alias{rlhmm_posterior}
\alias{plot_engagement}
\title{Compute and plot trial-level engagement probabilities}
\description{Use \code{rlhmm_posterior} to evaluate the joint likelihood and
state probabilities for RL-HMM-DDM at fixed parameters. Use
\code{plot_engagement} to plot the fitted probabilities from either
switching model.}
\usage{
rlhmm_posterior(data, parameters, q0 = 2, cores = 1L, X = data[["X"]])

plot_engagement(fit, participant = NULL, filtered = FALSE, ...,
                style = c("base", "ggplot2"))
}
\arguments{
  \item{data}{Trial list described in \code{\link{rl_trials}}. Include
  \code{X} for nonzero transition slopes.}
  \item{parameters}{All named parameters for this design, for example \code{coef(fit)}.}
  \item{q0}{Initial diagonal action value. If omitted, use the \code{q0}
  entry in \code{parameters} when present, otherwise 2. An explicit value
  overrides the entry. Supply the fitted value for nondefault fixed starts.}
  \item{cores}{WienR thread count.}
  \item{X}{Transition predictors in the same column order, coding and units
  as the fitted design. See \code{\link{transition_coef}}.}
  \item{fit}{A fit from \code{\link{fit_rlhmm}} or \code{\link{fit_rlhmmddm}}.}
  \item{participant}{One-based row number. The default averages probabilities across participants.}
  \item{filtered}{Use probabilities conditional on data through the current
  trial. By default the plotted probabilities condition on the whole sequence.}
  \item{style}{Use base R graphics or return an editable ggplot2 object.}
  \item{...}{Additional base graphics arguments, such as \code{main} or \code{col}.}
}
\details{Filtered probabilities include the current choice and, in a joint
model, the current response time. If you estimate parameters on the
full sample, later trials can still influence the filtered probabilities
through those estimates.}
\value{The scoring function returns \code{loglik}, \code{subject_loglik},
two participant by trial probability matrices \code{engaged} (smoothed)
and \code{filtered}, and a matrix \code{transitions} of expected transition
counts per participant with columns 00, 01, 10 and 11. The
\code{smoothed_log_odds} matrix gives the log odds of engagement
conditional on the whole sequence. These values are computed in log
space before any rounding of the posterior probabilities. A deterministic
initial state can give infinite log odds on the first trial.
The plot function invisibly returns the plotted probabilities with base
graphics, or a plot object with \code{style = "ggplot2"}.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(8, 15)
m <- fit_rlhmmddm(d)
post <- rlhmm_posterior(d, coef(m), q0 = m$q0)
range(post$engaged)
plot_engagement(m, participant = 1L)
}
