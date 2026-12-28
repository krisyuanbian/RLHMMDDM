\name{cv_rl}
\alias{cv_rl}
\title{Compare predictions on held-out participants}
\description{
Compare how well models predict the next choice or response time for a
new participant. Each fold holds out entire participants. The models
train on the same remaining participants and then predict one trial at a
time, keeping their fitted parameters fixed.
}
\usage{
cv_rl(data, models = c("RL", "RL-HMM"), folds = 5L,
      seed = 1235L, bins = 10L, history = c("choice", "joint"),
      on_failure = c("keep", "stop"))
}
\arguments{
  \item{data}{Trial matrices as returned by \code{\link{rl_trials}}.
  Include response times for drift-diffusion models. Supply transition predictors
  in \code{data$X} if needed.}
  \item{models}{A character vector of model names, optionally named to
  label output rows. Available names are \code{"RL"}, \code{"RL-lapse"},
  \code{"RL-HMM"}, \code{"RL-DDM"}, \code{"RL-lapse-DDM"} and
  \code{"RL-HMM-DDM"}. Alternatively, use a named list of specifications.
  Each specification is a list with \code{model} and optional arguments
  for its fitter. Use exact argument names. The panel determines
  \code{data} and \code{X}, and the model name determines \code{lapse}.}
  \item{folds}{Integer K from 2 to the participant count for random folds
  of nearly equal size. Alternatively supply one integer per participant
  in row order, using every label from 1 to K. If both participants and
  folds have names, they must agree in order.}
  \item{seed}{Nonnegative integer seed for random splits. The function
  restores the caller's random state. Explicit fold assignments ignore
  this argument.}
  \item{bins}{Number of probability bins for calibration, from 2 to 1000.}
  \item{on_failure}{With \code{"keep"}, record model-specific fit or
  scoring failures, continue the remaining folds and warn once about
  incomplete models. With \code{"stop"}, stop at the first such failure.
  Invalid model specifications, panel formats and fold assignments
  detected before fitting always stop the call.}
  \item{history}{With \code{"choice"}, all predictions condition on
  earlier actions and rewards, ignoring earlier response times when
  updating state probabilities. With \code{"joint"}, joint models can
  also use earlier response times.}
}
\details{
\strong{What information enters a prediction?}

Each forecast uses the current stimulus and the participant's earlier
choices and rewards. Joint models use response times in the training
data under either history setting. The default \code{history = "choice"}
gives all models the same information about a held-out participant.
With \code{history = "joint"}, RL-HMM-DDM also uses that participant's
earlier response times to update the probability of engagement.

Choose model specifications independently of the test participants.
Do not use full-panel estimates as starting values. For a final performance
estimate after model tuning, use an independent test sample or nested
validation. Transition predictors must be available at the time of prediction.

To constrain initial engagement in every fold, omit predictors from
the panel and supply, for example,
\code{models = list(dynamic = list(model = "RL-HMM", initial_state = "stay"))}.
See \code{\link{fit_rlhmm}} for the constraint.

If a held-out response time is at or below the fitted nondecision
time, the joint model assigns it zero density. For that update under
\code{history = "joint"}, RL-HMM-DDM uses the choice alone.
\code{cv_rl} warns once if this occurs and keeps the recorded response
time in the error summaries. The \code{below_support} column flags these
trials, including the last trial, which has no subsequent update.

\strong{What happens when a fold fails?}

Only models that complete every fold appear in pooled scores and plots.
A single predictor constant throughout the panel is absorbed by the
intercepts. If an otherwise varying predictor loses variation in a
training set, that model fails in that fold. For rare levels, choose
folds that retain variation in each training sample.

With few lapses, a continuous transition predictor can lead to separation
in a training fold. Inspect \code{result$fits} for convergence warnings.
To assess an intercept-only transition model on the same splits, copy
the panel with \code{reduced <- data}, set \code{reduced$X <- NULL}, then
run \code{cv_rl(reduced, "RL-HMM-DDM", folds = result$folds)} with the
same history and fitting options as before. Evaluate the simpler model
in every fold. Substituting it only in failed folds would mix predictions
from different models.
}
\value{An \code{rl_predictions} object from
\code{\link{predictive_diagnostics}} with the pooled held-out forecasts.
In \code{predictions}, \code{participant} is the original row number,
\code{model} is the requested label and \code{fold} identifies the test
fold. The additional fields \code{folds} and \code{fits} give the
participant fold assignments and one row per fit with the model family,
sample counts, status and diagnostic flags. With failures,
\code{incomplete} lists the affected models and
\code{partial_predictions} retains their successful test-fold predictions.
Only complete models enter \code{predictions} and the summaries. If none
finish, the score tables are empty. Inspect \code{fits} for details.}
\examples{
set.seed(82)
d <- simulate_rlhmmddm(24L, 24L, X = NULL)
models <- list(base = list(model = "RL"),
               alternative = list(model = "RL", q0 = 1))
result <- cv_rl(d, models, folds = 3L, seed = 82L)
result$summary
result$fits
}
