\name{simulate_rlhmmddm}
\alias{simulate_rlhmmddm}
\alias{simulate_rl}
\title{Simulate choice, response time and engagement trajectories}
\description{Use \code{simulate_rl} for any of the six models.
\code{simulate_rlhmmddm} simulates the joint switching model with the
Case I defaults from Bian, Guo and Wang (2025).}
\usage{
simulate_rl(n = 100L, trials = 100L,
            model = c("RL", "RL-lapse", "RL-HMM", "RL-DDM",
                      "RL-lapse-DDM", "RL-HMM-DDM"),
            parameters = NULL, q0 = 2, stimulus = NULL, X = NULL,
            reward = NULL)

simulate_rlhmmddm(n = 100L, trials = 100L, parameters = NULL,
                  q0 = 2, stimulus = NULL, X = NULL, reward = NULL)
}
\arguments{
  \item{model}{Choose a softmax or drift-diffusion model with no lapses,
  independent lapses or switching.}
  \item{n}{Number of participants.}
  \item{trials}{Trials per participant.}
  \item{parameters}{Named vector or list overriding any of the generating
  parameters. See \code{\link{fit_rl}} or \code{\link{fit_rlhmmddm}}.}
  \item{q0}{Initial diagonal action value. If omitted, use the \code{q0}
  entry in \code{parameters} when present, otherwise 2. An explicit value
  overrides the entry. Supply the fitted value for nondefault fixed starts.}
  \item{stimulus}{Optional numeric matrix of zeros and ones with \code{n}
  rows and \code{trials} columns. Otherwise Bernoulli with probability 0.5.}
  \item{X}{The generic simulator defaults to intercepts only. When
  omitted in \code{simulate_rlhmmddm}, draw a Bernoulli covariate with probability 0.6 as
  in Case I. Pass \code{NULL} explicitly for intercepts only. Fixed and
  trial-varying designs follow \code{\link{transition_coef}}.}
  \item{reward}{A function taking the action and stimulus in that order
  and returning one number in [0, 1]. By default an action that differs from
  the stimulus earns zero. A matching action earns one with probability 0.30 for stimulus
  0 or 0.75 for stimulus 1. For a two-armed bandit, use a constant
  stimulus matrix, set \code{q0 = 0}, and supply a reward function
  that depends on the chosen arm. For example,
  \code{function(action, stimulus) rbinom(1, 1, c(0.30, 0.70)[action + 1])}
  gives the two arms reward probabilities of 0.30 and 0.70.}
}
\details{Choice models default to \code{beta = .1}, \code{rho = 2},
and, where applicable, independent lapse probability 0.1 or switching
parameters \code{pi1 = .75}, \code{zeta00 = -1}, \code{zeta10 = 1.5}
and zero slopes. The independent joint model defaults to a lapse
probability of 0.15. The single-policy models stay engaged throughout.

Joint models use the applicable subset of \code{pi1 = .8}, \code{zeta00 = zeta01 = -.5},
\code{zeta10 = zeta11 = 1}, \code{alpha0 = 1}, \code{alpha1 = 1.5},
\code{b = .6}, \code{c = 2}, \code{tau = .1} and \code{beta = .05}.
For multiple predictors or a single nonbinary predictor, slopes default
to zero. Set the desired slopes explicitly on the input scale. The simulator
uses the current R random number stream.}
\value{The trial matrices described in \code{\link{rl_trials}}, the transition design
\code{X}, and the true latent state matrix \code{U_mat}, with 1 for
engagement and 0 for lapse. Choice-only models omit \code{T_mat}.
Fitting functions ignore the true states.}
\examples{
set.seed(1235)
d <- simulate_rlhmmddm(8, 15, parameters = c(beta = .12))
table(d$U_mat)
s <- simulate_rl(15, 30, "RL-HMM", parameters = c(beta = .2))
head(s$A_mat[,1:4])
}
