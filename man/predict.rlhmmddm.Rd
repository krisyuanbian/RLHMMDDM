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
                             "transition", "q", "smoothed_log_odds"), cores = 1L, ...)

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
  filtered probabilities, smoothed probabilities or smoothed log odds.}
  \item{type}{Quantity to compute or plot. See Details.}
  \item{cores}{WienR threads during scoring.}
  \item{predictor}{Name or one-based index of the covariate on the horizontal axis.}
  \item{participant}{One-based participant row.}
  \item{style}{Use base R plotting or return an editable ggplot2 object.
  With the latter, use the plus operator to add layers, labels or themes.}
  \item{...}{Extra base graphics arguments for \code{matplot}. The prediction method ignores them.}
}
\details{
\code{type = "choice"} returns the probability of action 1.
\code{type = "rt"} returns the mean response time in seconds, averaged
over both possible actions. Each prediction uses the current stimulus
and the participant's earlier trials. At fixed parameter estimates, the
prediction precedes the current response. To assess performance on new
participants, use \code{\link{cv_rl}}.

Switching models report the probability of engagement at three points
in the analysis.
\itemize{
  \item \code{"prior"} uses earlier trials only.
  \item \code{"filtered"} includes the current choice and, for a joint
  model, the current response time.
  \item \code{"engaged"} uses the entire sequence, including later
  trials. Use \code{"smoothed_log_odds"} for the corresponding log odds,
  computed directly in log space to retain precision when probabilities
  round to zero or one.
}

For choice-only models, omit RTs or supply a panel with RTs that will
be ignored. The \code{rt} prediction requires a joint model.
For joint models, supply complete panels with positive RTs. Response times must exceed
the fitted nondecision time for every trial used in filtering or smoothing.
For two-state \code{prior}, \code{choice} and \code{rt}, only response
times through the penultimate trial enter the predictions. The support
check does not apply to \code{q}, \code{transition} or single-state
predictions.
\code{transition} returns conditional engagement probabilities given each
preceding state. The plot shows predictions at observed covariate combinations.
\code{q} returns the pre-trial values of actions 0 and 1 for the
presented stimulus in \code{lower} and \code{upper}, respectively.
Their difference, \code{upper - lower}, is stored in \code{contrast}.}
\value{Participant by trial matrices, a list of such matrices for \code{q},
or a two-column matrix for \code{transition} (a participant by transition by
two array for changing predictors). The plotting functions invisibly return
the corresponding values with base graphics, or a plot with
\code{style = "ggplot2"}. The ggplot2 Q display separates stimuli into
panels and joins consecutive presentations of the same stimulus.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(10, 15)
m <- fit_rlhmmddm(d)
range(predict(m, d, type = "choice"))
plot_behavior(m, d, type = "rt")
plot_transitions(m, d)
plot_values(m, d, participant = 1L)
}
