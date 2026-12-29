\name{RLHMMDDM-package}
\alias{RLHMMDDM-package}
\alias{RLHMMDDM}
\docType{package}
\title{Reward learning and drift-diffusion models with optional state switching}
\description{
\if{html}{\figure{logo.png}{options: width="104" style="float: right; margin: 0 0 8px 16px" alt="RLHMMDDM hex logo"}}
Model how participants learn from rewards in a two-choice task.
Fit choices alone or model choices and response times jointly. Each
approach allows for independent lapses or switching between engagement
and lapses across trials.}
\details{
Start with \code{\link{simulate_rl}} to try the models on simulated data.
For your own data, use \code{\link{rl_trials}} to arrange records by
participant and trial.

All six models use the learning rule of Rescorla and Wagner (1972). The
choice-only switching model follows Guo, Zeng and Wang (2025). The
comparison of independent lapses and Markov switching follows Li et al.
(2024). The joint switching model follows Bian, Guo and Wang (2025).

\itemize{
  \item For choices alone, \code{\link{fit_rl}} uses a softmax choice rule.
  For choices and response times, \code{\link{fit_rlddm}} fits RL-DDM
  using the drift-diffusion choice rule of Pedersen, Frank and Biele
  (2017). Both functions accept \code{lapse = TRUE} to
  allow independent lapses.
  \item To let the probability of a lapse depend on the previous state,
  use \code{\link{fit_rlhmm}} for choices or \code{\link{fit_rlhmmddm}}
  for choices and response times.
  \item Check convergence with \code{\link{diagnostics}}. For a joint
  switching model, \code{\link{plot_overview}} shows one participant's
  engagement, choices and response times.
  \item Use \code{\link{predictive_diagnostics}} to examine forecasts from
  a fitted model and \code{\link{cv_rl}} to compare how well models predict
  choices for new participants. To see whether the model reproduces
  broader patterns of behavior, use \code{\link{replicate_rl}}.
}

Run \code{vignette("decision-noise", package = "RLHMMDDM")} for a
worked comparison of the six models. For more examples, run
\code{file.show(system.file("TUTORIALS.md", package = "RLHMMDDM"))}.
You can also find \file{README.md} in that directory.
}
\seealso{
\href{https://yuanbian.netlify.app/rlhmmddm/}{Package website},
\href{https://github.com/krisyuanbian/RLHMMDDM}{source code} and
\href{https://github.com/krisyuanbian/RLHMMDDM/issues}{issue tracker}.}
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
