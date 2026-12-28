\name{fit_rlhmmddm}
\alias{fit_rlhmmddm}
\alias{fit_rlddm}
\alias{coef.rlhmmddm}
\alias{logLik.rlhmmddm}
\alias{nobs.rlhmmddm}
\alias{summary.rlhmmddm}
\alias{print.rlhmmddm}
\title{Fit reinforcement learning and drift-diffusion models to choices and response times}
\description{
Use \code{fit_rlddm} for a model with no lapses or, with
\code{lapse = TRUE}, independent lapses. Use \code{fit_rlhmmddm} for a
hidden Markov model in which the probability of a lapse depends on the
previous state. Both functions fit choices and response times jointly
by maximum likelihood. The switching model uses generalized expectation
maximization (EM).
}
\usage{
fit_rlhmmddm(data, start = NULL, q0 = 2, maxit = 2000L,
             tol = 1e-4, inner = 5L, cores = 1L,
             engine = c("analytic", "numeric"), trace = FALSE,
             X = data[["X"]], n_starts = 1L, estimate_q0 = FALSE,
             initial_state = c("estimate", "stay"))

fit_rlddm(data, start = NULL, q0 = 2, maxit = 150L,
          cores = 1L, engine = c("analytic", "numeric"),
          estimate_q0 = FALSE, lapse = FALSE)

\method{coef}{rlhmmddm}(object, ...)
\method{logLik}{rlhmmddm}(object, ...)
\method{nobs}{rlhmmddm}(object, ...)
\method{summary}{rlhmmddm}(object, ...)
\method{print}{rlhmmddm}(x, ...)
}
\arguments{
  \item{data}{List as in \code{\link{rl_trials}}. Supply at least two trials per
  participant, numeric binary actions and stimuli, response times in seconds and
  rewards in [0, 1]. \code{fit_rlddm} ignores \code{X}.}
  \item{start}{Named numeric vector or list on the natural scale. Partial
  specifications override individual defaults. See Details.}
  \item{q0}{Initial value for each action that matches the stimulus.
  The other two stimulus-action pairs start at zero. To estimate
  \code{q0}, supply a positive starting value. In that case a value
  named \code{q0} in \code{start} takes precedence.}
  \item{estimate_q0}{If \code{TRUE}, estimate one positive diagonal
  value shared by all participants and both stimuli. The default
  \code{FALSE} keeps the specified initial value fixed.}
  \item{maxit}{Maximum number of outer EM iterations for
  \code{fit_rlhmmddm} (at least one) or BFGS iterations for
  \code{fit_rlddm} (at least two).}
  \item{lapse}{With \code{fit_rlddm}, use \code{TRUE} for
  \code{\link{independent_lapses}}. This adds the probability
  \code{lapse} and a lapse boundary \code{alpha0}, with starting
  values 0.15 and 1.1.}
  \item{tol}{EM tolerance for parameter changes. See Details for the
  additional stopping criterion near an empty state.}
  \item{inner}{Maximum BFGS iterations per M-step optimization, at least two.}
  \item{cores}{Threads for WienR density and derivative evaluations.}
  \item{engine}{Use analytic derivatives or numerical differences in BFGS.}
  \item{trace}{Print the log likelihood and maximum parameter change after each EM step.}
  \item{initial_state}{For a switching model, \code{"estimate"} fits the
  initial probability of engagement separately. With intercept-only
  transitions, \code{"stay"} sets it equal to the probability of staying
  engaged, following Li et al. (2024). Use \code{X = NULL} for that model.
  The starting value of \code{zeta10} determines initial engagement and
  overrides any valid starting \code{pi1}.}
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
By default, \code{fit_rlddm} fits a single-state RL-DDM. Following
Pedersen, Frank and Biele (2017, equation 5), the drift rate is
\eqn{c(Q_1-Q_0)}, where \eqn{Q_1} and \eqn{Q_0} are the values of the
two actions for the current stimulus before the participant responds.
Positive drift favors action 1.

The RL-HMM of Guo, Zeng and Wang (2025) models switches between
engagement and lapses. In the RL-HMM-DDM of Bian, Guo and Wang (2025),
the RL-DDM drift rule applies during engagement. Lapses have zero drift.

The other drift-diffusion parameters are the boundary separation \code{alpha1},
the starting fraction \code{b} and the nondecision time \code{tau} in
seconds. After every trial, including a lapse, the learning rule of
Rescorla and Wagner (1972) updates only the chosen action's value
for the observed stimulus. The change equals
the learning rate \code{beta} times the difference between the reward
and the current value.

The default starting values are \code{c = 1.8}, \code{alpha1 = 1.6},
\code{b = 0.7} and \code{beta = 0.03}. The starting value for \code{tau}
is the smaller of 0.05 seconds and half the minimum response time.

With \code{estimate_q0 = TRUE}, the optimizer works on the log scale.
On trial one, the engaged state has drift magnitude \eqn{|c|q_0}.
To distinguish the initial value from the drift multiplier, at least one
participant must see the same stimulus again after a positive reward.
Otherwise the two effects are confounded and estimation stops.
Even with such rewards, the data may carry little information about
\code{q0}. Compare estimates of \code{q0}, \code{c} and \code{beta}
across starting values. Estimating \code{q0} adds one free parameter.
A fixed \code{q0} may be zero.

During a lapse, the model uses boundary separation \code{alpha0}, starting fraction 0.5,
zero drift and the same nondecision time. In \code{fit_rlhmmddm},
the initial probability of engagement is \code{pi1}. With one predictor,
the logits of engagement after a lapse and after engagement are,
respectively, \code{zeta00 + zeta01 * X} and \code{zeta10 + zeta11 * X}.
By default \code{alpha0} starts at 1.1 and \code{pi1} at 0.75.
For one predictor scaled to [0, 1], the first regression starts with
intercept and slope both equal to -0.2, and the second with both equal
to 1.3. If \code{X} is absent or constant, the two slopes are set to
zero and the model estimates two intercepts. For multiple covariates,
both slope vectors default to zero. Transition optimization and the stopping
criterion use predictors scaled to the unit interval. Supplied starts and
reported estimates use the original units. See \code{\link{transition_coef}}.

Set starting probabilities strictly between zero and one. The starting
value for \code{tau} must be positive and below every response time. The optimizer restricts boundary separations to [0.001, 100000]
and the starting fraction to [0.001, 0.999]. With \code{initial_state = "estimate"},
each EM update clips \code{pi1} to [0.001, 0.999]. With
\code{initial_state = "stay"}, the first-trial state probabilities
contribute to the update of the engaged transition row, and
\code{pi1 = plogis(zeta10)}. The transition counts returned by the fit
still exclude the first state. This applies the initialization of
Li et al. (2024) to a drift-diffusion model for choices and response times.
The drift multiplier may have either sign. The EM algorithm rejects
steps that substantially decrease the observed log likelihood. Inspect the stopping status and
compare multiple initializations before interpreting a fit.

EM normally stops when every parameter changes by less than \code{tol}.
If one state has mean posterior occupancy below two percent, parameters
specific to that state may keep drifting. A second stopping rule requires
three consecutive iterations with nonnegative log likelihood gains no
larger than \code{min(tol, 1e-4)^2 * (1 + abs(logLik))}. At each step,
changes in the initial engagement probability, nondecision time,
parameters of the occupied state and all fitted transition probabilities
must also be below \code{tol}. This stop triggers a diagnostic flag.
Estimates for the nearly empty state can remain poorly determined.

With few lapses, a continuous predictor can almost perfectly separate
transitions into the two states. Its slope may keep growing even when
the fitted probabilities barely change. If the fit reaches the iteration
limit, inspect \code{\link{diagnostics}} and consider fitting
\code{fit_rlhmmddm(data, X = NULL)} as a sensitivity analysis. This
simpler model estimates a separate transition intercept for each state
and omits all transition predictors.
}
\value{
An object of class \code{rlhmmddm} with \code{coefficients}, \code{loglik},
participant log likelihood contributions in \code{subject_loglik},
\code{converged}, \code{status}, \code{n}, \code{J}, \code{df}, \code{model},
\code{q0}, \code{estimate_q0} and \code{engine}. A free \code{q0}
appears in \code{coef} on its original scale and contributes one degree
of freedom. The \code{initial} vector gives all starting values for the
first run in the original units. The \code{controls} list records
the iteration limit and any EM settings. See \code{\link{diagnostics}}
for the checks stored in \code{diagnostics}.

Switching fits include \code{history}, \code{iterations}, \code{starts},
\code{selected_start}, \code{covariates}, \code{time_varying},
\code{scaling}, \code{initial_state} and the state probabilities, log
odds and transition counts described in \code{\link{rlhmm_posterior}}.
The field \code{boundary_convergence} indicates whether the second
stopping rule applied. A derived \code{pi1} appears in \code{coef}
without adding a free parameter. Fits from \code{fit_rlddm} report
optimizer evaluation counts.

Use \code{coef} for parameter estimates and \code{logLik} for the log
likelihood and degrees of freedom. \code{nobs} counts all trials across
participants. \code{summary} returns a list including AIC and BIC, with
BIC based on the trial count. \code{print} returns the fit invisibly.
}
\seealso{\code{\link{bootstrap_rlhmmddm}}, \code{\link{rlhmm_metrics}}}
\references{
Bian, Y., Guo, X. and Wang, Y. (2025). Joint modeling for learning
decision-making dynamics in behavioral experiments.
\emph{The Annals of Applied Statistics}, 19(4), 3372--3393.
\doi{10.1214/25-AOAS2112}.

Guo, X., Zeng, D. and Wang, Y. (2025). HMM for discovering
decision-making dynamics using reinforcement learning experiments.
\emph{Biostatistics}, 26(1), kxae033. \doi{10.1093/biostatistics/kxae033}.

Li, J.-J., Shi, C., Li, L. and Collins, A. G. E. (2024).
Dynamic noise estimation: A generalized method for modeling noise
fluctuations in decision-making. \emph{Journal of Mathematical Psychology},
119, 102842. \doi{10.1016/j.jmp.2024.102842}.

Pedersen, M. L., Frank, M. J. and Biele, G. (2017). The drift diffusion
model as the choice rule in reinforcement learning.
\emph{Psychonomic Bulletin & Review}, 24(4), 1234--1251.
\doi{10.3758/s13423-016-1199-y}.

Rescorla, R. A. and Wagner, A. R. (1972). A theory of Pavlovian
conditioning: Variations in the effectiveness of reinforcement and
nonreinforcement. In A. H. Black and W. F. Prokasy (Eds.),
\emph{Classical conditioning II: Current theory and research}
(pp. 64--99). Appleton-Century-Crofts.
}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(8, 15)
m <- fit_rlhmmddm(d)
tail(m$history)
coef(m)
single <- fit_rlddm(d)
if (single$converged && m$converged) compare_models(single, m)
}
