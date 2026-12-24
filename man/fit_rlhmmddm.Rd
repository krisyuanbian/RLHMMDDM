\name{fit_rlhmmddm}
\alias{fit_rlhmmddm}
\alias{fit_rlddm}
\alias{coef.rlhmmddm}
\alias{logLik.rlhmmddm}
\alias{nobs.rlhmmddm}
\alias{summary.rlhmmddm}
\alias{print.rlhmmddm}
\title{Fit a reinforcement learning drift-diffusion model with or without switching}
\description{Fit the two-state RL-HMM-DDM by generalized expectation maximization
or the single-state RL-DDM by maximum likelihood.}
\usage{
fit_rlhmmddm(data, start = NULL, q0 = 2, maxit = 100L,
             tol = 1e-4, inner = 5L, cores = 1L,
             engine = c("analytic", "numeric"), trace = FALSE,
             X = data[["X"]], n_starts = 1L, estimate_q0 = FALSE)

fit_rlddm(data, start = NULL, q0 = 2, maxit = 150L,
          cores = 1L, engine = c("analytic", "numeric"),
          estimate_q0 = FALSE)

\method{coef}{rlhmmddm}(object, ...)
\method{logLik}{rlhmmddm}(object, ...)
\method{nobs}{rlhmmddm}(object, ...)
\method{summary}{rlhmmddm}(object, ...)
\method{print}{rlhmmddm}(x, ...)
}
\arguments{
  \item{data}{List as in \code{\link{rl_trials}}. Supply at least two trials per
  participant, numeric binary actions and stimuli, response times in seconds and
  rewards in [0, 1]. The single-state model ignores \code{X}.}
  \item{start}{Named numeric vector or list on the natural scale. Partial
  specifications override individual defaults. See Details.}
  \item{q0}{Initial diagonal value of the two by two action by stimulus table.
  The other two cells start at zero. With estimation enabled, supply a
  positive starting value. An entry named \code{q0} in \code{start} can
  override this start only when estimation is enabled.}
  \item{estimate_q0}{If \code{TRUE}, estimate one positive diagonal
  value shared by all participants and both stimuli. The default
  \code{FALSE} keeps the specified initial value fixed.}
  \item{maxit}{Maximum number of outer EM iterations or, for one state,
  BFGS iterations (at least two).}
  \item{tol}{Stop EM if the largest absolute parameter change is below this value.}
  \item{inner}{Maximum BFGS iterations per M-step optimization, at least two.}
  \item{cores}{Threads for WienR density and derivative evaluations.}
  \item{engine}{Use analytic derivatives or numerical differences in BFGS.}
  \item{trace}{Print the log likelihood and maximum parameter change after each EM step.}
  \item{X}{Optional transition predictors overriding the design in the data.
  Use \code{NULL}, a vector, a numeric matrix or data frame, or a three-dimensional
  array. See \code{\link{transition_coef}} for dimensions and coding.}
  \item{n_starts}{Number of deterministic initializations. The first uses
  \code{start} and the rest vary initial engagement and decision parameters.
  Select the highest likelihood among converged fits. If none converges,
  retain the highest finite likelihood and report nonconvergence.}
  \item{object,x}{A fitted model.}
  \item{...}{Additional arguments passed to the coefficient print method by
  \code{print}. Other methods ignore them.}
}
\details{
The engaged state uses boundary separation \code{alpha1}, starting fraction
\code{b}, and drift \code{c} times the pre-trial value of action 1 minus the
value of action 0 for the presented stimulus. Nondecision time \code{tau} is
in seconds. Learning rate \code{beta} multiplies the difference between the
observed reward and the current value of the chosen action. Only this cell
updates after each trial, including lapses. These five parameters define the
single-state model. Defaults in the order given are 1.6, 0.7, 1.8, the
smaller of 0.05 and half the minimum response time, and 0.03.

With \code{estimate_q0 = TRUE}, the optimizer works on the log scale.
The first engaged drift has magnitude \eqn{|c|q_0}. Subsequent rewards
help distinguish the initial value from the drift multiplier. If no
positive reward precedes a later encounter with that stimulus in the same
participant, estimation stops because the two effects are confounded.
This safeguard cannot guarantee identification. Compare starts and
inspect the fitted scaling and learning rate. A fixed value of zero is
allowed. The estimated model adds one parameter to either model.

The lapse state has boundary separation \code{alpha0}, starting fraction 0.5,
zero drift and the same nondecision time. The initial engagement probability
is \code{pi1}. The logits of engagement given a preceding lapse or engagement
are respectively \code{zeta00 + zeta01 * X} and \code{zeta10 + zeta11 * X}.
The six additional starting values in this order are 1.1, 0.75, -0.2, -0.2,
1.3 and 1.3. If \code{X} is absent or constant, the two slopes are set to
zero and the model estimates two intercepts. For multiple covariates,
both slope vectors default to zero. Transition optimization and the stopping
criterion use predictors scaled to the unit interval. Supplied starts and
reported estimates use the original units. See \code{\link{transition_coef}}.

Supply interior probabilities and a positive \code{tau} smaller than every
response time. The optimizer restricts boundary separations to [0.001, 100000]
and the starting fraction to [0.001, 0.999]. Each EM update clips \code{pi1}
to [0.001, 0.999]. The drift multiplier may have either sign. The fit rejects
material decreases in observed log likelihood. Inspect the stopping status and
compare multiple initializations before interpreting a fit.
}
\value{
An object of class \code{rlhmmddm} with \code{coefficients}, \code{loglik},
\code{converged}, \code{status}, \code{n}, \code{J}, \code{df}, \code{model},
\code{q0}, \code{estimate_q0} and \code{engine}. A free \code{q0}
appears in \code{coef} on its original scale and contributes one degree
of freedom. Two-state fits include \code{history},
\code{iterations}, \code{starts}, \code{selected_start}, \code{covariates},
\code{time_varying}, \code{scaling}, \code{controls} and the probability and count fields described in
\code{\link{rlhmm_posterior}}. Single-state fits include optimizer evaluation
counts. Both models include \code{diagnostics}. Methods return a coefficient vector, log likelihood with degrees of
freedom, number of trials across participants, a summary list with AIC and BIC (trial count), or
the object invisibly after printing.
}
\references{Bian, Y., Guo, X. and Wang, Y. (2025). Joint modeling for learning
decision-making dynamics in behavioral experiments. \doi{10.1214/25-AOAS2112}.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(8, 15)
# Short runs to illustrate the interface only.
m <- fit_rlhmmddm(d, maxit = 2L)
m$history
coef(m)
logLik(fit_rlddm(d, maxit = 5L))
}
