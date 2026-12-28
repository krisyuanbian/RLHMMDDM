\name{predictive_diagnostics}
\alias{predictive_diagnostics}
\alias{plot.rl_predictions}
\alias{print.rl_predictions}
\title{Inspect one-step predictions, calibration and trial trajectories}
\description{Use a fitted model to predict each trial before observing
the participant's choice, response time and reward. Compare predictions
with observed outcomes, either overall or by participant. To refit models
on training folds, use \code{\link{cv_rl}}.}
\usage{
predictive_diagnostics(fit, data, bins = 10L, history = c("choice", "joint"))

\method{print}{rl_predictions}(x, ...)

\method{plot}{rl_predictions}(x, type = c("calibration", "choice", "rt", "match"),
     ..., style = c("base", "ggplot2"))
}
\arguments{
  \item{fit}{A fitted choice or joint model.}
  \item{data}{Complete panel as in \code{\link{rl_trials}}. Use the fitted
  transition design and include response times for joint fits.}
  \item{bins}{Number of equal-width probability bins, from 2 to 1000.}
  \item{history}{Use past choices and rewards only, or also earlier response
  times where available. Both modes condition on the current stimulus.
  Transition covariates must be known before the response.}
  \item{x}{Result of this function or \code{\link{cv_rl}}.}
  \item{type}{Calibration, action-1 fraction, mean response time in seconds,
  or the fraction of responses matching the stimulus.}
  \item{style}{Use base graphics or an editable ggplot2 figure with
  a separate panel per model.}
  \item{...}{Options for the printed data frame or base graphics plot.}
}
\details{
\strong{Which trials enter a forecast?}

With \code{history = "choice"}, the filter uses earlier choices and
rewards and integrates over response times. A joint model still uses
response times to estimate its parameters during fitting. With
\code{history = "joint"}, RL-HMM-DDM also uses earlier response times
to update the probability of engagement.

If a response time is at or below the estimated nondecision time
\code{tau}, both states assign it zero density. For that update under
joint history, RL-HMM-DDM uses the choice alone. The function warns
once per call and resumes joint filtering on later trials with valid
response times. When evaluating a joint likelihood or using
\code{\link{predict.rlhmmddm}}, every response time used in a state
update must exceed \code{tau}.

The trial flag \code{below_support} identifies response times at or below
\code{tau}. Both history modes count them and retain their original
values in RT error summaries. A fast final response is counted but
cannot affect a subsequent forecast, so it triggers no warning.

\strong{How should I read the scores?}

\itemize{
  \item Log loss averages the negative natural log of the probability
  assigned to the observed action. The Brier score averages the squared
  difference between the probability of action 1 and the observed action
  (0 or 1). Lower values are better for both scores.
  \item Accuracy is the fraction of choices predicted correctly. The
  model predicts action 1 if its probability is at least one half.
  Stimulus matching measures how often the participant chose the action
  with the same label as the stimulus.
  \item The calibration plot groups predictions by the probability of
  action 1. A point above the diagonal means participants chose action 1
  more often than the model predicted in that bin.
  \item Response-time bias is the mean predicted time minus the mean
  observed time. Positive bias means the model predicts slower responses
  than observed. Mean absolute error (MAE) and root mean squared error
  (RMSE) summarize the trial-level prediction errors in seconds.
}

An in-sample fit uses the full sequence to estimate parameters, even
though the forward predictions only use earlier responses. No state
smoothing enters the forecasts. For independent performance assessment,
use new participants or \code{\link{cv_rl}}. For distributions of simulated
summary statistics use \code{\link{replicate_rl}}.
}
\value{
An object of class \code{rl_predictions} with pooled \code{summary} and
\code{participant} scores, \code{calibration} containing counts and
predicted and observed fractions in nonempty bins, \code{by_trial} means,
and individual trial \code{predictions} with one-based row and column
indices. Also includes \code{history}, \code{bins} and \code{held_out}.
Only cross-validation sets \code{held_out} to true. Response-time
summaries are missing for choice models. Printing returns the object
invisibly. Plotting returns an editable figure for ggplot2 or the plotted data
invisibly for base graphics. Larger calibration points represent bins
with more trials within a model.
Base plots place the legend beneath the axis. If a label is wider than
the figure, the legend shortens it and appends its position in brackets.
The plotted data retain the complete labels.
}
\examples{
set.seed(82)
d <- simulate_rl(25, 30)
fit <- fit_rl(d)
z <- predictive_diagnostics(fit, d)
z$summary
plot(z)
}
