\name{plot_overview}
\alias{plot_overview}
\title{View engagement, choices and response times on the same trial axis}
\description{Display an individual trajectory in three aligned panels using
the optional ggplot2 package. The figure shows model estimates as lines and
observed choices and response times as dots.}
\usage{
plot_overview(fit, data, participant = 1L, filtered = FALSE)
}
\arguments{
  \item{fit}{A fitted two-state model from \code{\link{fit_rlhmmddm}}.}
  \item{data}{A complete panel with at least two trials. Supply
  the correct predictor columns in \code{data$X} for covariate models.}
  \item{participant}{One-based participant row in the supplied panel.}
  \item{filtered}{If true, the first panel uses observations up to and
  including the current trial. Otherwise it uses the full sequence.}
}
\details{The shading fills the area below the engagement probability.
It does not represent uncertainty. Panels B and C predict action 1
and mean response time given the current stimulus and earlier trials
at fixed parameter estimates. The filtering option affects only panel A.
A figure computed on the fitting data is an in-sample diagnostic.}
\value{An editable ggplot2 object. Use \code{print} to display the plot in
a script, or \code{ggplot2::ggsave} to export it. The plotted records
remain in the object. To share the figure without the underlying trial
records, export the rendered image.}
\examples{
if (requireNamespace("ggplot2", quietly = TRUE)) {
  set.seed(1235)
  d <- simulate_rlhmmddm(10, 15)
  fit <- fit_rlhmmddm(d)
  print(plot_overview(fit, d, participant = 1))
}
}
\seealso{\code{\link{plot_engagement}}, \code{\link{plot_behavior}},
\code{\link{plot_transitions}}, \code{\link{plot_values}}}
