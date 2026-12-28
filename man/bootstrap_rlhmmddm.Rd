\name{bootstrap_rlhmmddm}
\alias{bootstrap_rlhmmddm}
\title{Refit complete participant sequences in bootstrap samples}
\description{Sample participants with replacement, keeping each participant's
trial history and covariates together. Refit the specified model and summarize
coefficient uncertainty by the bootstrap standard deviation and percentile or normal intervals.}
\usage{
bootstrap_rlhmmddm(fit, data, B = 100L, level = .95,
                   seed = NULL, maxit = NULL, cores = 1L,
                   keep_states = FALSE, trace = FALSE,
                   start = c("default", "fitted", "original"),
                   workers = 1L, interval = c("percentile", "normal"))
}
\arguments{
  \item{fit}{Converged choice-only or joint fit, with or without lapses.}
  \item{data}{Original panel including \code{data$X} for a fitted transition
  design. If the fit overrode the design, set \code{data$X} accordingly.}
  \item{B}{Number of participant resamples. Use enough draws for stable tails.}
  \item{level}{Two-sided interval coverage between zero and one.}
  \item{seed}{Optional integer seed. The caller's random state is restored when supplied.}
  \item{maxit}{Iteration limit per refit. The default is the larger of 200
  and the iteration limit used in the original fit.}
  \item{cores}{Threads per WienR call. Use one thread with multiple workers.}
  \item{keep_states}{Retain engagement matrices for successful two-state draws.}
  \item{trace}{Report each attempt in draw order. For parallel jobs
  messages are printed once workers have returned.}
  \item{start}{Use default starting values, the fitted coefficients, or
  the complete first initialization of the original fit, respectively.}
  \item{workers}{Number of local processes. The default runs serially.
  Participant indices are drawn before dispatch. If workers cannot be
  started the function warns and uses one process.}
  \item{interval}{Use empirical quantiles or a normal approximation with
  the bootstrap standard error.}
}
\details{Refits use the original engine and retain the switching fit's
\code{initial_state} setting. Under \code{"stay"}, each draw reports
the derived \code{pi1} from its own fitted transition probability. If the original fit estimated
\code{q0}, each resample re-estimates it starting at the fitted value
with \code{start = "default"} or \code{start = "fitted"}, or at its
original initialization with \code{start = "original"}. Otherwise it
remains fixed. Refits reuse the number of starts when available, and the EM
inner limit and tolerance for joint switching fits. Starting from
the fitted estimates can save time but may lead to a different local
optimum. With multiple starts the selected
initialization method sets the first start and anchors the others.
Normal intervals use the original estimate plus or minus the normal
critical value times the bootstrap standard error, following Section 3.2
of Bian, Guo and Wang (2025). They can extend beyond parameter bounds.

The summary excludes failed or unconverged fits, rank-deficient designs
and draws with a different number of active coefficients. Check
\code{status} and \code{flags} before interpreting the intervals.
Excluding many draws can distort inference. Conversely, a converged
draw with a boundary flag still contributes to the summary. If a state
is nearly empty, its transition coefficients may be poorly determined
even when predictions are stable. Treat percentile intervals near a
parameter boundary as descriptive.}
\value{A list containing \code{summary} (estimate, standard error and interval
limits), \code{level}, \code{successful}, \code{requested}, \code{status},
\code{flags}, \code{valid}, \code{coefficients}, \code{indices}, \code{seed},
\code{start}, \code{interval}, the actual number of \code{workers}
and optionally \code{engaged}. Row b of \code{indices} identifies the
original participants in draw b, including duplicates, in resampled order.
Excluded draws have missing coefficient rows. Fewer than two successes give
missing standard errors and limits.}
\references{Bian, Y., Guo, X. and Wang, Y. (2025).
Joint modeling for learning decision-making dynamics in behavioral experiments.
\doi{10.1214/25-AOAS2112}.}
\examples{
# Three resamples illustrate the interface. Use many more for inference.
set.seed(1235)
d <- simulate_rlhmmddm(14L, 20L)
m <- fit_rlddm(d)
if (m$converged) {
  b <- bootstrap_rlhmmddm(m, d, B = 3L, seed = 1)
  table(b$status)
}
}
