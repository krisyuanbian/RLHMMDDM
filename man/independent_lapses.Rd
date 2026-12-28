\name{independent_lapses}
\alias{independent_lapses}
\title{Independent lapses in reward learning}
\description{
Set \code{lapse = TRUE} in \code{\link{fit_rl}} or \code{\link{fit_rlddm}}
to estimate a common probability of guessing on each trial. To assess whether
lapses tend to occur in runs, compare the fit with a switching model.
}
\details{
Let \eqn{\ell} denote \code{lapse}, the probability of a lapse at the start
of a trial. The model draws an independent state for each response.
It updates the chosen action value using the observed reward on every
trial, including lapses. The likelihood contribution is
\deqn{(1-\ell) f_1 + \ell f_0,}
where the engaged component \eqn{f_1} uses the pre-trial action values.

For choices alone, \eqn{f_0 = 1/2} and \eqn{f_1} is the probability of
the observed action under the reinforcement learning policy. For choices
and response times, both components use drift-diffusion densities. The
lapse component has zero drift, starting fraction one half, its own
boundary separation \code{alpha0} and the same nondecision time
\code{tau} as the engaged component.

Supply a starting probability strictly between zero and one as
\code{start = c(lapse = 0.2)}. The joint model starts \code{lapse} at
0.15 and \code{alpha0} at 1.1 by default. It estimates seven parameters
with a fixed \code{q0}, or eight with \code{estimate_q0 = TRUE}. A very
small fitted lapse probability can leave the lapse boundary weakly
determined. Inspect diagnostics and compare fits from different starts.

An independent lapse model has no transition coefficients. It is
equivalent to a switching model whose initial probability of engagement
and both conditional probabilities of engagement are all \eqn{1-\ell}.
Use the same observations and response variables for information
criterion comparisons. Li et al. (2024) call the independent and
switching mechanisms static and dynamic noise. Their analyses used
\code{initial_state = "stay"} in the terminology of this package.
The drift-diffusion models extend this comparison to choices and
response times jointly.
}
\references{Li, J.-J., Shi, C., Li, L. and Collins, A. G. E. (2024).
Dynamic noise estimation: A generalized method for modeling noise
fluctuations in decision-making. \emph{Journal of Mathematical Psychology},
119, 102842. \doi{10.1016/j.jmp.2024.102842}.}
\seealso{\code{\link{fit_rlhmm}}, \code{\link{fit_rlhmmddm}},
\code{\link{compare_models}}}
\examples{
set.seed(4012)
a <- qlogis(.8)
d <- simulate_rlhmmddm(16, 25, X = NULL,
    parameters = c(pi1 = .8, zeta00 = a, zeta10 = a))
m <- fit_rlddm(d, lapse = TRUE)
coef(m)[c("lapse", "alpha0")]
}
