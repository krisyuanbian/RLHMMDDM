\name{fit_rl}
\alias{fit_rl}
\alias{fit_rlhmm}
\title{Fit reward learning models to binary choices}
\description{
Fit a softmax model to binary choices with \code{fit_rl}. Set
\code{lapse = TRUE} to allow a constant probability of guessing on each
trial. Use \code{fit_rlhmm} when lapses may persist across trials.
Both functions ignore response times.
}
\usage{
fit_rl(data, start = NULL, q0 = 2, maxit = 200L, n_starts = 1L,
       estimate_q0 = FALSE, lapse = FALSE)

fit_rlhmm(data, start = NULL, q0 = 2, maxit = 200L, n_starts = 1L,
          estimate_q0 = FALSE, X = data[["X"]],
          initial_state = c("estimate", "stay"))
}
\arguments{
  \item{data}{List with matching participant-by-trial numeric matrices
  \code{A_mat} (action, 0 or 1), \code{S_mat} (stimulus, 0 or 1) and
  \code{R_mat} (reward, in [0,1]). The trials are in chronological order.
  Supply at least two trials per participant. For long-format records use \code{\link{rl_trials}}.}
  \item{start}{Optional named numeric vector or list of starting values.
  Use \code{beta} for the learning rate and \code{rho} for positive
  sensitivity to the value difference. The independent lapse model adds
  \code{lapse}. The switching model adds \code{pi1} and the transition
  coefficients described in \code{\link{transition_coef}}. Probabilities
  must be strictly between zero and one.}
  \item{q0}{Initial value for matching stimulus-action pairs. Other cells
  start at zero. With \code{estimate_q0 = TRUE}, supply a positive starting
  value, optionally overridden by \code{start}.}
  \item{maxit}{Positive iteration limit for each optimization.}
  \item{n_starts}{Number of deterministic starting points. The fitter
  returns the converged solution with the highest log likelihood. If no
  run converges, check \code{starts} for the outcome of each attempt.}
  \item{estimate_q0}{Estimate one positive initial value shared by all
  participants. At least one participant must encounter the same
  stimulus again after a positive reward to separate the effects of \code{rho} and
  \code{q0}. Short sequences may provide little information.}
  \item{lapse}{Set to \code{TRUE} to estimate the probability of an
  independent lapse. Both actions are equally likely during a lapse.}
  \item{initial_state}{For a switching model, \code{"estimate"} fits the
  initial probability of engagement separately. With intercept-only
  transitions, \code{"stay"} sets it equal to the probability of staying
  engaged, following Li et al. (2024). Use \code{X = NULL} for that model.
  The starting value of \code{zeta10} determines initial engagement and
  overrides any valid starting \code{pi1}.}
  \item{X}{Predictors for the two transition logits. Use \code{NULL} for
  intercepts only, an individual-level numeric vector or matrix, or an
  array of dimension participants by (trials minus one) by predictors.
  Align each transition with its preceding trial. Use only information
  available before the next choice.}
}
\details{
For the current stimulus, let \eqn{z = Q_1 - Q_0} be the pre-trial value
difference. When engaged, the participant chooses action 1 with probability
\eqn{\mathrm{logit}^{-1}(\rho z)}. In a lapse, each action has probability
one half. After every choice, including a lapse, the learning rule of
Rescorla and Wagner (1972) changes the chosen value by \eqn{\beta (R-Q)}.
The other values remain unchanged.

With independent lapses of probability \eqn{l}, the action-1 probability is
\eqn{(1-l)\mathrm{logit}^{-1}(\rho z) + l/2}.
\code{fit_rlhmm} implements a two-action version of the RL-HMM of
Guo, Zeng and Wang (2025). The initial probability of engagement is
\code{pi1}.
Thereafter, switching depends on the previous state and optional predictors.
Both policies use the same value history.

The independent and switching lapse mechanisms correspond to static and
dynamic noise in Li et al. (2024). With \code{initial_state = "stay"},
\code{pi1} is derived as \code{plogis(zeta10)} throughout estimation.
This differs in general from the stationary probability of engagement.
If both transition rows give the same engagement probability, the
constrained model reduces to independent lapses.

In \code{fit_rlhmm}, the forward recursion sums over all state sequences.
Smoothed state and transition probabilities give
the gradient of the observed log likelihood via Fisher's identity.
All three models use \code{\link[stats]{nlminb}} with analytic gradients.
The logits for \code{beta}, \code{lapse} and \code{pi1} (when present)
are limited to [-30, 30] to avoid rounding to zero or one. This also
applies to \code{zeta10} when it determines \code{pi1}. For singular or
false convergence (PORT messages 7 and 8), the fit requires a finite
objective and maximum absolute gradient below 0.001 on the optimizer
scale. A fit that reaches the iteration or evaluation limit is flagged as unconverged. The
\code{starts} table records \code{optimizer_message} and
\code{max_gradient} for each attempted fit.

When the difference in action values varies little, lapses can be hard
to distinguish from low sensitivity to that difference. Examine
\code{\link{diagnostics}} and the spread of log likelihoods across starts.
Use \code{\link{compare_models}} for fits to the same choices. To compare
with models that also use response times, compare held-out choice predictions
with \code{\link{cv_rl}}.
}
\value{
An object of class \code{rlhmmddm} with natural-scale coefficients,
\code{loglik}, \code{subject_loglik}, parameter count \code{df},
\code{q0}, convergence and starting-value information, and diagnostics.
The switching fit also contains filtered and smoothed probabilities
(\code{filtered}, \code{engaged}), \code{smoothed_log_odds} and posterior
transition counts. Without predictors the two stored zero slopes are
placeholders excluded from \code{df}. The switching fit records
\code{initial_state}. A derived \code{pi1} remains in \code{coef}
and contributes no additional degree of freedom.
}
\references{
Guo, X., Zeng, D. and Wang, Y. (2025). HMM for discovering
decision-making dynamics using reinforcement learning experiments.
\emph{Biostatistics}, 26(1), kxae033. \doi{10.1093/biostatistics/kxae033}.

Li, J.-J., Shi, C., Li, L. and Collins, A. G. E. (2024).
Dynamic noise estimation: A generalized method for modeling noise
fluctuations in decision-making. \emph{Journal of Mathematical Psychology},
119, 102842. \doi{10.1016/j.jmp.2024.102842}.

Rescorla, R. A. and Wagner, A. R. (1972). A theory of Pavlovian
conditioning: Variations in the effectiveness of reinforcement and
nonreinforcement. In A. H. Black and W. F. Prokasy (Eds.),
\emph{Classical conditioning II: Current theory and research}
(pp. 64--99). Appleton-Century-Crofts.
}
\seealso{\code{\link{independent_lapses}}, \code{\link{fit_rlhmmddm}}}
\examples{
set.seed(12)
d <- simulate_rl(20, 30, "RL-HMM")
single <- fit_rl(d)
iid <- fit_rl(d, lapse = TRUE)
switching <- fit_rlhmm(d, initial_state = "stay")
coef(single)
switching$starts
if (single$converged && iid$converged && switching$converged)
  compare_models(single, iid, switching)
}
