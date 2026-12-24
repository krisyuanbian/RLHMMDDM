\name{predict.rlhmmddm}
\alias{predict.rlhmmddm}
\alias{plot_behavior}
\alias{plot_transitions}
\alias{plot_values}
\title{Predict choice and response time and inspect learned values}
\description{Calculate model predictions conditional on observed histories.
All plots use the supplied trial order.}
\usage{
\method{predict}{rlhmmddm}(object, newdata = NULL,
                    type = c("choice", "rt", "prior", "filtered", "engaged",
                             "transition", "q"), cores = 1L, ...)

plot_behavior(fit, data, type = c("choice", "rt"), ...,
              style = c("base", "ggplot2"))

plot_transitions(fit, data, predictor = 1L, ...,
                 style = c("base", "ggplot2"))

plot_values(fit, data, participant = 1L, ...,
            style = c("base", "ggplot2"))
}
\arguments{
  \item{object,fit}{A fitted model. Transition and state predictions require
  a two-state model.}
  \item{newdata,data}{Complete panel as in \code{\link{rl_trials}}, with
  the design used in the fit in \code{data$X}. Omit only to retrieve stored
  filtered or smoothed probabilities.}
  \item{type}{Quantity to compute or plot. See Details.}
  \item{cores}{WienR threads during scoring.}
  \item{predictor}{Name or one-based index of the covariate on the horizontal axis.}
  \item{participant}{One-based participant row.}
  \item{style}{Use base R plotting or return an editable ggplot2 object.
  With the latter, use the plus operator to add layers, labels or themes.}
  \item{...}{Extra base graphics arguments for \code{matplot}. The prediction method ignores them.}
}
\details{For a fixed parameter vector, \code{prior} gives engagement before
seeing the current response. \code{choice} is the probability of action 1
and \code{rt} the unconditional mean RT in seconds, given the presented
stimulus and earlier trials. Both integrate over this prior state distribution.
\code{filtered} includes the current choice and RT. \code{engaged} uses
all observations, including subsequent trials. Fitting on the evaluation
data still uses all trials to estimate parameters. Use held-out participants
to assess generalization. Scoring requires complete histories with RTs
above the fitted nondecision time.
\code{transition} returns conditional engagement probabilities given each
preceding state. The plot shows predictions at observed covariate combinations.
\code{q} gives pre-trial values of both actions for each presented stimulus.}
\value{Participant by trial matrices, a list of such matrices for \code{q},
or a two-column matrix for \code{transition} (a participant by transition by
two array for changing predictors). The plotting functions invisibly return
the corresponding values with base graphics, or a plot with
\code{style = "ggplot2"}. The ggplot2 Q display separates stimuli into
panels and joins consecutive presentations of the same stimulus.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(10, 15)
m <- fit_rlhmmddm(d, maxit = 2L)
range(predict(m, d, type = "choice"))
plot_behavior(m, d, type = "rt")
plot_transitions(m, d)
plot_values(m, d, participant = 1L)
}
