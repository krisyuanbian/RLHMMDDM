\name{RLHMMDDM-package}
\alias{RLHMMDDM-package}
\alias{RLHMMDDM}
\docType{package}
\title{Reward learning and drift diffusion with optional state switching}
\description{Fit a single-state or two-state model to complete panels of
binary decisions, response times and rewards.}
\details{Begin with \code{\link{simulate_rlhmmddm}} or convert records using
\code{\link{rl_trials}}. Fit \code{\link{fit_rlddm}} or
\code{\link{fit_rlhmmddm}}. Use \code{\link{diagnostics}} and
\code{\link{plot_overview}} to inspect a fit.

To open the installed README, run
\code{file.show(system.file("README.md", package = "RLHMMDDM", mustWork = TRUE))}.
Use \code{"TUTORIALS.md"} for worked examples.}
\seealso{\url{https://github.com/krisyuanbian/RLHMMDDM},
\url{https://github.com/krisyuanbian/RLHMMDDM/issues}.}
\references{Bian, Guo and Wang (2025). \doi{10.1214/25-AOAS2112}.}
