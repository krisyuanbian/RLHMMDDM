\name{transition_coef}
\alias{transition_coef}
\title{Read the two transition regressions on the original covariate scale}
\description{The probability of engagement on trial j + 1 is a logistic
function of covariates and the state on trial j. Separate regressions
describe returning to engagement and staying engaged.}
\usage{
transition_coef(fit)
}
\arguments{
  \item{fit}{A fit from \code{\link{fit_rlhmm}} or \code{\link{fit_rlhmmddm}}.}
}
\details{
For \eqn{n} participants who each complete \eqn{J} trials, supply
predictors in \code{data$X} or pass \code{X} directly to the fitter.
\itemize{
  \item \code{NULL} fits two intercepts. An absent design has the same
  effect. A single constant predictor is absorbed into the intercepts.
  Two zero slopes remain in the flat coefficient vector for compatibility.
  These placeholders do not count as parameters.
  \item A numeric vector of length n fits one predictor for each transition
  row. A numeric matrix or data frame of n rows and p columns fits p
  predictors. Row order must match the trial matrices. For factors or
  interactions, use \code{model.matrix} and retain the same contrasts for
  new data. An all-one column named \code{(Intercept)} is removed.
  \item A numeric array with dimensions n by (J - 1) by p supplies the
  covariates for each transition. Row i and transition j describe the
  move from trial j to j + 1. If present, transition labels must equal
  the first J - 1 trial labels. Repeat static predictors across the second
  dimension to combine them with changing predictors. Use information
  available before the next response. Do not include the next outcome.
}
Both logistic regressions use the same design and separate coefficients.
The probability \code{pi1} at the first trial is common to all participants.
The intercepts are \code{zeta00} and \code{zeta10}. For column k, the
coefficients are \code{paste0("zeta0",k)} and \code{paste0("zeta1",k)}.
With p active columns and fixed \code{q0}, RL-HMM-DDM estimates
9 + 2p parameters and RL-HMM estimates 5 + 2p. Estimating \code{q0}
adds one parameter. When p is zero, \code{initial_state = "stay"}
removes one parameter. Supplied starts
are on the raw scale. For a fixed design with several columns, remove any
constant or linearly dependent columns. New covariates must follow the same
column order and units. Large offsets may make raw intercepts hard to interpret.
}
\value{A matrix with rows \code{lapse_to_engaged} and
\code{engaged_to_engaged}. Each row gives a log-odds intercept and
one slope per active covariate. Positive slopes increase the conditional
probability of engagement, holding the other predictors fixed.}
\examples{
set.seed(21)
d <- simulate_rlhmmddm(12, 16)
x <- cbind(group = rep(0:1, 6), age = 21:32)
m <- fit_rlhmmddm(d, X = x)
transition_coef(m)
d$X <- x
head(predict(m, d, type = "transition"))
}
