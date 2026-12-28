\name{RL_DDM}
\alias{RL_DDM}
\alias{EM_RL_HMM_DDM}
\title{Compatibility interfaces for RLDDM and the two-state analysis scripts}
\description{Apply numerical optimization with the original matrix argument
order. Use \code{\link{fit_rlhmmddm}} and \code{\link{fit_rlddm}} to obtain
convergence diagnostics and access analytic derivatives.}
\usage{
RL_DDM(T_mat, A_mat, S_mat, R_mat, q0, alpha0, b0, c0,
       tau0, beta0, tol = 1e-4, cores = 1L)

EM_RL_HMM_DDM(T_mat, A_mat, S_mat, R_mat, X, q0, pi10,
              zeta000, zeta010, zeta100, zeta110,
              alpha00, alpha10, b0, c0, tau0, beta0,
              M_max = 100, tol = 1e-4, cores = 1L)
}
\arguments{
  \item{T_mat,A_mat,S_mat,R_mat}{Participant by trial matrices of response times
  in seconds, binary actions, binary stimuli and rewards. See \code{\link{rl_trials}}.}
  \item{X}{Single participant-level covariate. For intercepts only set
  \code{X = NULL} and both starting slopes to zero. Use the main fitting
  function for more general designs.}
  \item{q0}{Initial diagonal action value.}
  \item{alpha0}{Initial boundary separation in the single-state model.}
  \item{alpha00,alpha10}{Initial lapse and engaged boundary separations.}
  \item{b0,c0,tau0,beta0}{Initial starting fraction, drift multiplier,
  nondecision time and learning rate.}
  \item{pi10}{Starting value for the engagement probability at trial one.}
  \item{zeta000,zeta010,zeta100,zeta110}{Initial intercepts and slopes in
  the order given by \code{\link{fit_rlhmmddm}}.}
  \item{M_max}{Maximum EM iterations.}
  \item{tol}{EM tolerance. Retained for compatibility and unused in \code{RL_DDM}.}
  \item{cores}{WienR thread count.}
}
\value{\code{RL_DDM} returns a list of five estimates called \code{alpha},
\code{b}, \code{c}, \code{tau} and \code{beta}. The two-state interface returns
the eleven named estimates and \code{gamma}, an array indexed by participant,
trial and state (lapse then engaged). This array is recomputed at the final
estimates, so it can differ from the last pre-update array in the paper scripts.}
