library(RLHMMDDM)
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply an input RDS and an output PNG path.")
r <- readRDS(args[1L])
z <- if (is.null(r$main)) r$shared else r$main$full
info <- if (is.null(r$main)) "All forecasts use the same past choices and rewards." else
  "Only RL-HMM-DDM uses earlier response times to update engagement."
lab <- function(v) sprintf("%s    /    %.3f",v,z$summary$log_loss[match(v,z$summary$model)])
q <- plot(z,"calibration",style="ggplot2") +
 labs(title="Choice calibration for six reward-learning models",
      subtitle="5-fold validation on 80 simulated participants, 80 trials each. Lower mean log loss indicates better predictions.",
      caption=paste0("The dashed line marks perfect calibration. Larger points represent more trials. Data simulated from RL-HMM-DDM.\n", info)) +
 theme(plot.subtitle=element_text(size=10.5), strip.text=element_text(size=11.5),
       panel.spacing.x=grid::unit(1.5,"lines"),
       plot.caption.position="plot",plot.caption=element_text(hjust=0,size=9.5,colour="#49647B",margin=margin(t=12)),
       plot.margin=margin(17,20,15,20))
q <- q + facet_wrap(~model, ncol = 3, labeller = labeller(model = lab))
ggsave(args[2L], q, width = 10.1, height = 7.7, dpi = 175,
       device = if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png")
