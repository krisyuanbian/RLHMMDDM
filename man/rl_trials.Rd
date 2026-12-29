\name{rl_trials}
\alias{rl_trials}
\title{Convert a complete panel of reward trials to matrices}
\description{Convert one row per participant and trial into a list of
matrices with one row per participant and one column per trial.}
\usage{
rl_trials(id, trial, rt = NULL, action, stimulus, reward, X = NULL)
}
\arguments{
  \item{id}{Participant identifiers, one per row.}
  \item{trial}{Numeric trial indices. Every participant must have one record for each index.}
  \item{rt}{Positive response times in seconds. Omit for choice-only models and name the remaining arguments.}
  \item{action}{Numeric choice, 0 for the lower and 1 for the upper boundary.}
  \item{stimulus}{Numeric stimulus identity, 0 or 1. Use a constant
  vector for a task with a single pair of action values.}
  \item{reward}{Numeric reward in the interval [0, 1].}
  \item{X}{A numeric vector, matrix or data frame with one row per input
  record. Each column must be constant within a participant. For predictors
  that vary across trials, pass a transition array directly to the fitter.
  See \code{\link{transition_coef}}.}
}
\details{The participants remain in order of first appearance. Trials are sorted by
index within participant. Give each trial a unique time index across blocks.
Learning and the state sequence continue across all columns. Missing values,
duplicated records and incomplete panels are rejected.

The models track two action values for each of at most two stimulus
categories. For a two-armed bandit with the same arms on every trial,
use \code{stimulus = rep(0, length(action))} and supply the chosen arm
and its observed reward. Fix \code{q0 = 0} when fitting so that both
arms start at zero. With this setting, a constant vector of ones gives
the same fit.}
\value{A list containing optional \code{T_mat}, \code{A_mat}, \code{S_mat} and
\code{R_mat} with participants in rows and trials in columns, and a numeric
vector or matrix \code{X} when supplied.}
\examples{
d <- rl_trials(id = c("p1", "p1", "p2", "p2"), trial = c(2, 1, 1, 2),
               rt = c(.48, .35, .55, .41), action = c(1, 0, 0, 1),
               stimulus = c(1, 0, 1, 1), reward = c(1, 0, 0, 1),
               X = c(1, 1, 0, 0))
d$T_mat
}
\seealso{\code{\link{fit_rl}}, \code{\link{fit_rlhmmddm}},
\code{\link{transition_coef}}}
