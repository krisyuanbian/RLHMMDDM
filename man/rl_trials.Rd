\name{rl_trials}
\alias{rl_trials}
\title{Convert a complete panel of reward trials to matrices}
\description{Align trial records for the single-state and two-state models.}
\usage{
rl_trials(id, trial, rt, action, stimulus, reward, X = NULL)
}
\arguments{
  \item{id}{Participant identifiers, one per row.}
  \item{trial}{Numeric trial indices. Every participant must have one record for each index.}
  \item{rt}{Positive response times in seconds.}
  \item{action}{Numeric choice, 0 for the lower and 1 for the upper boundary.}
  \item{stimulus}{Numeric stimulus identity, 0 or 1.}
  \item{reward}{Numeric reward in the interval [0, 1].}
  \item{X}{A numeric vector, matrix or data frame with one row per input record. Each column must be constant within a participant. Use a transition array directly in the fit for time-varying predictors.}
}
\details{The participants remain in order of first appearance. Trials are sorted by
index within participant. Give each trial a unique time index across blocks.
Learning and the state sequence continue across all columns. Missing values,
duplicated records and incomplete panels are rejected.}
\value{A list containing \code{T_mat}, \code{A_mat}, \code{S_mat} and
\code{R_mat} with participants in rows and trials in columns, and a numeric
vector or matrix \code{X} when supplied.}
\examples{
d <- rl_trials(c("p1","p1","p2","p2"), c(2,1,1,2),
               c(.48,.35,.55,.41), c(1,0,0,1),
               c(1,0,1,1), c(1,0,0,1), c(1,1,0,0))
d$T_mat
}
\seealso{\code{\link{fit_rlhmmddm}}}
