# Recreate the example in the README using simulated data only.
# Run from the repository root after installing RLHMMDDM and ggplot2.
library(RLHMMDDM)
set.seed(1235)
trials <- simulate_rlhmmddm(40, 60)
fit <- fit_rlhmmddm(trials,maxit=200L)
stopifnot(fit$converged)
p <- plot_overview(fit, trials, participant = 1L) +
  ggplot2::labs(title = "Engagement during a simulated reward task",
                subtitle = "Participant 1   /   60 trials")
dir.create("out",showWarnings=FALSE)
ggplot2::ggsave("out/overview.pdf",plot=p,width=8,height=6,units="in")
ggplot2::ggsave("out/overview.png",plot=p,width=8,height=6,units="in",dpi=300)
if (interactive()) print(p)
