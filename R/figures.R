# Rendering lives outside the estimators. Each ggplot keeps its plotted data.
.check_gg <- function(...) {
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      utils::packageVersion("ggplot2") < "3.4.0")
    stop("For this figure, install ggplot2 >= 3.4.0 with install.packages('ggplot2').",
         call. = FALSE)
  if (...length()) stop("Use + labs() or + theme() to customize ggplot2 figures. ",
                        "Base graphics arguments require style = 'base'.", call. = FALSE)
}

.ink <- "#142D43"
.teal <- "#00786E"
.copper <- "#C45223"
.cool <- "#49647B"

.rl_theme <- function() {
  ggplot2::theme_minimal(base_size = 11, base_family = "sans") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = .ink),
      plot.title = ggplot2::element_text(size = 15, face = "bold",
                                        margin = ggplot2::margin(b = 5)),
      plot.subtitle = ggplot2::element_text(size = 10, colour = .cool,
                                           margin = ggplot2::margin(b = 6)),
      plot.title.position = "plot",
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(13, 17, 10, 13),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(colour = "#EDF1F3", linewidth = .26),
      panel.grid.major.y = ggplot2::element_line(colour = "#DCE4E7", linewidth = .32),
      panel.spacing.y = ggplot2::unit(13, "pt"),
      strip.text = ggplot2::element_text(hjust = 0, face = "bold", colour = .ink, size = 11,
                                         margin = ggplot2::margin(b = 6)),
      axis.title = ggplot2::element_text(size = 10, colour = .cool),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 6)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      axis.text = ggplot2::element_text(size = 9, colour = .cool),
      axis.ticks.x = ggplot2::element_line(colour = "#A8B8C3", linewidth = .3),
      legend.position = "top", legend.justification = "left",
      legend.margin = ggplot2::margin(t = 0, b = 6),
      legend.key.width = ggplot2::unit(21, "pt"),
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 9))
}

.trial_scale <- function(n) {
  br <- if (n<=8L) seq_len(n) else {
    h <- pretty(c(1,n), n=7)
    unique(c(1,h[h>1+.065*n & h<n-.065*n],n))
  }
  ggplot2::scale_x_continuous("Trial",breaks=br,limits=c(1,n),
                              expand=ggplot2::expansion(mult=.014))
}

.probability <- function(label) {
  ggplot2::scale_y_continuous(label,breaks=c(0,.25,.50,.75,1),
    labels=c("0","0.25","0.50","0.75","1"),limits=c(0,1),
    oob=function(x,range) pmax(range[1L],pmin(range[2L],x)),
    expand=ggplot2::expansion(mult=.045))
}

.gg_engagement <- function(y,participant,filtered) {
  .data <- NULL
  df <- data.frame(trial=seq_along(y), probability=unname(y))
  heading <- if (is.null(participant)) "Mean engagement across participants" else
    paste("Engagement for participant",participant)
  ggplot2::ggplot(df,ggplot2::aes(.data$trial,.data$probability)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin=0,ymax=.data$probability),
                         fill="#D8F0EB",colour=NA) +
    ggplot2::geom_line(colour=.teal,linewidth=.8,lineend="round") +
    .trial_scale(nrow(df)) + .probability("Probability of engagement") +
    ggplot2::labs(title=heading,subtitle=if (filtered)
      "Filtered using observations through each trial" else
      "Smoothed using the complete sequence") + .rl_theme()
}

.gg_behavior <- function(y,type) {
  .data <- NULL
  df <- data.frame(trial=seq_len(nrow(y)),observed=y[,1],predicted=y[,2])
  choice <- type=="choice"
  fig <- ggplot2::ggplot(df,ggplot2::aes(x=.data$trial)) +
    ggplot2::geom_line(ggplot2::aes(y=.data$predicted,colour="Model"),
                       linewidth=.82,lineend="round") +
    ggplot2::geom_point(ggplot2::aes(y=.data$observed,colour="Observed"),
                        size=1.8,alpha=.88) +
    ggplot2::scale_colour_manual(values=c(Model=.teal,Observed=.copper)) +
    .trial_scale(nrow(y)) +
    ggplot2::labs(title=if(choice) "Choice across trials" else "Response time across trials",
                  subtitle="Trial means across participants") + .rl_theme()
  if(choice) fig + .probability("Proportion choosing action 1") else
    fig + ggplot2::labs(y="Mean response time (s)")
}

.gg_transitions <- function(x,y,nm,nvar) {
  .data <- NULL
  labels <- c("After a lapse","After engagement")
  df <- unique(data.frame(value=rep(x,2L),probability=c(y),
    previous=factor(rep(labels,each=length(x)),levels=labels)))
  p <- ggplot2::ggplot(df,ggplot2::aes(.data$value,.data$probability,
       colour=.data$previous,shape=.data$previous,group=.data$previous))
  # Connect only a single continuous predictor. Additional predictors may
  # vary at the same displayed x, so a connecting curve would be misleading.
  if(nvar==1L && length(unique(x))>3L)
    p <- p + ggplot2::geom_line(linewidth=.63,show.legend=FALSE)
  if(!nvar) {
    p <- p + ggplot2::scale_x_continuous(breaks=1,labels="All participants")
  } else if(length(unique(x))<=6L) {
    p <- p + ggplot2::scale_x_continuous(breaks=sort(unique(x)),
                                         expand=ggplot2::expansion(mult=.15))
  }
  p + ggplot2::geom_point(size=if(nrow(df)>100L) 1.55 else 3,
                          alpha=if(nrow(df)>100L) .58 else .95) +
    ggplot2::scale_colour_manual(values=c(.copper,.teal)) +
    ggplot2::scale_shape_manual(values=c(17,16)) +
    .probability("Probability of engagement") +
    ggplot2::labs(x=if(nvar) nm else NULL,title="Engagement on the next trial",
      subtitle=if(nvar>1L) "Fitted probabilities at the observed covariate combinations"
               else NULL) + .rl_theme()
}

.gg_values <- function(y,stim,i) {
  .data <- NULL
  df <- data.frame(trial=rep(seq_len(nrow(y)),2L),value=c(y),
                   stimulus=paste("Stimulus",rep(stim,2L)),
                   action=rep(c("Action 0","Action 1"),each=nrow(y)))
  p <- ggplot2::ggplot(df,ggplot2::aes(.data$trial,.data$value,
                  colour=.data$action,linetype=.data$action,group=.data$action))
  enough <- df$stimulus %in% names(which(table(df$stimulus)>=4L))
  if(any(enough)) p <- p+ggplot2::geom_line(data=df[enough,],linewidth=.75)
  p + ggplot2::geom_point(size=1.3,show.legend=!any(enough)) +
    ggplot2::facet_wrap(~stimulus,ncol=1L) +
    ggplot2::scale_colour_manual(values=c(.teal,.copper)) +
    ggplot2::scale_linetype_manual(values=c("solid","42")) +
    .trial_scale(nrow(y)) +
    ggplot2::labs(title=paste("Action values for participant",i),
      subtitle="Each panel shows trials on which that stimulus appeared", y="Pre-trial Q") +
    .rl_theme()
}

plot_overview <- function(fit, data, participant = 1L, filtered = FALSE) {
  .check_gg()
  if (!inherits(fit,"rlhmmddm") || is.null(fit$engaged))
    stop("Use a fitted two-state model.")
  if (!.uses_rt(fit)) stop("The three-panel overview requires response times. Use plot_engagement() or plot_behavior().")
  i <- .scalar(participant,"participant",1,nrow(data$T_mat),integer=TRUE)
  if (!is.logical(filtered) || length(filtered)!=1L || is.na(filtered))
    stop("filtered must be TRUE or FALSE.")
  n <- ncol(data$T_mat)
  if(n<2L) stop("Provide at least two trials for the overview.")
  state <- if (filtered) "filtered" else "engaged"
  group <- c("A    Probability of engagement","B    Probability of choosing action 1",
             "C    Response time (s)")
  est <- c(stats::predict(fit,data,type=state)[i,],
           stats::predict(fit,data,type="choice")[i,],
           stats::predict(fit,data,type="rt")[i,])
  obs <- c(rep(NA_real_,n),data$A_mat[i,],data$T_mat[i,])
  df <- data.frame(trial=rep(seq_len(n),3L),panel=factor(rep(group,each=n),levels=group),
                   estimate=unname(est),observed=unname(obs))
  anchors <- data.frame(trial=1L,panel=factor(group[c(1,1,2,2,3)],levels=group),
                        estimate=c(0,1,0,1,0))
  .data <- NULL
  ggplot2::ggplot(df,ggplot2::aes(x=.data$trial,y=.data$estimate)) +
    ggplot2::geom_blank(data=anchors) +
    ggplot2::geom_ribbon(data=df[seq_len(n),],ggplot2::aes(ymin=0,ymax=.data$estimate),
                         fill="#D7EFEA",colour=NA) +
    ggplot2::geom_line(ggplot2::aes(colour="Model"),linewidth=.8,lineend="round") +
    ggplot2::geom_point(data=df[!is.na(df$observed),],
        ggplot2::aes(y=.data$observed,colour="Observed"),size=1.8,alpha=.88) +
    ggplot2::scale_colour_manual(values=c(Model=.teal,Observed=.copper)) +
    ggplot2::facet_wrap(~panel,ncol=1L,scales="free_y") +
    ggplot2::scale_y_continuous(name=NULL,breaks=function(lim) {
      if(lim[2]>1 && lim[2]<1.1) c(0,.5,1) else pretty(c(0,lim[2]),n=4)
    },expand=ggplot2::expansion(mult=.065)) +
    .trial_scale(n) +
    ggplot2::labs(title=paste("Participant",i),
      subtitle=paste(if(filtered) "Filtered" else "Smoothed",
                     "engagement and predictions from earlier trials")) +
    .rl_theme()
}

.gg_forecasts <- function(x, d, type, y, obs, yl) {
  .data <- NULL
  d$model <- factor(d$model, levels=unique(d$model))
  title <- if(x$held_out) "Held-out participants" else "Fixed-fit predictions"
  caption <- if(x$history=="choice") "Earlier choices and rewards" else
    "Earlier choices, rewards and available response times"
  if (type=="calibration") {
    panel <- ggplot2::ggplot(d, ggplot2::aes(.data$predicted,.data$observed)) +
      ggplot2::geom_abline(slope=1,intercept=0,colour=.cool,linetype=2,linewidth=.5) +
      ggplot2::geom_point(ggplot2::aes(size=.data$n),shape=21,fill=.teal,
                          colour="white",stroke=.35,alpha=.9) +
      ggplot2::scale_size_area(max_size=6,guide="none") +
      ggplot2::scale_x_continuous("Predicted probability of action 1",
                                  limits=c(0,1),breaks=(0:4)/4) +
      ggplot2::scale_y_continuous(yl,limits=c(0,1),breaks=(0:4)/4) +
      ggplot2::coord_equal()
    caption <- paste(caption, " /  Larger points represent more trials")
  } else {
    d$estimate <- d[[y]]
    d$actual <- d[[obs]]
    panel <- ggplot2::ggplot(d, ggplot2::aes(x=.data$trial)) +
      ggplot2::geom_point(ggplot2::aes(y=.data$actual,colour="Observed"),size=1.25) +
      ggplot2::geom_line(ggplot2::aes(y=.data$estimate,colour="Predicted"),
                         linewidth=.7) +
      ggplot2::scale_colour_manual(values=c(Observed=.copper,Predicted=.teal)) +
      ggplot2::labs(x="Trial",y=yl)
    if (type!="rt") panel <- panel + .probability(yl)
  }
  panel + ggplot2::facet_wrap(~model, ncol=min(3L,nlevels(d$model))) +
    ggplot2::labs(title=title,subtitle=caption) + .rl_theme()
}
