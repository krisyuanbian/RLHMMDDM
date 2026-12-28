library(RLHMMDDM)
set.seed(812)
d <- simulate_rlhmmddm(14L,18L)
m <- fit_rlhmmddm(d,maxit=3L)
# A file-free graphics device also works on headless workers.
grDevices::pdf(NULL)
v <- plot_engagement(m,participant=2L)
z <- plot_behavior(m,d,"rt")
a <- plot_values(m,d,2L)
u <- plot_transitions(m,d)
stopifnot(is.numeric(v),length(v)==18L,identical(dim(z),c(18L,2L)),
          identical(dim(a),c(18L,2L)),identical(dim(u),c(14L,2L)))

# A legend must fit its own layout slot, even if the preceding slot is wider.
grDevices::pdf(NULL,width=1300/120,height=500/120)
plot_key <- getFromNamespace(".plot_key","RLHMMDDM")
labels <- c("Observed","RL","RL-lapse","RL-HMM","RL-DDM")
for (w in list(c(2.4,1),c(1,2.4))) {
  layout(matrix(1:2,1),widths=w)
  old <- par(c("mar","new"))
  for (i in 1:2) {
    key <- plot_key(labels)
    plot(0:1,0:1,type="n")
    box <- key(col=1:5,lty=1)$rect
    edges <- grconvertX(c(box$left,box$left+box$w),"user","nfc")
    stopifnot(par("mfg")[2L] == i, edges[1L] >= 0, edges[2L] <= 1,
              box$top < par("usr")[3L])
    par(old)
  }
  plot_transitions(m,d)
  stopifnot(par("mfg")[2L] == 1, identical(par(c("mar","new")),old))
  plot_transitions(m,d,add=TRUE)
  stopifnot(par("mfg")[2L] == 1, identical(par(c("mar","new")),old))
  plot_values(m,d)
  stopifnot(par("mfg")[2L] == 2, identical(par(c("mar","new")),old))
}

# par(new = TRUE) overlays exactly one high-level plot. The next plot
# must advance to the following panel, with the original margins.
layout(matrix(1:2, 1))
plot(0:1, 0:1)
par(new = TRUE)
plot_transitions(m, d)
stopifnot(!par("new"), par("mfg")[2L] == 1, identical(par("mar"), old$mar))
plot(1:3)
stopifnot(par("mfg")[2L] == 2)
invisible(grDevices::dev.off())

if(requireNamespace("ggplot2",quietly=TRUE)) {
  p <- plot_overview(m,d,participant=2L)
  pf <- plot_overview(m,d,participant=2L,filtered=TRUE)
  stopifnot(inherits(p,"ggplot"),nrow(p$data)==54L,
            identical(p$data$trial,rep(seq_len(18L),3L)),
            all(is.na(p$data$observed[1:18])),
            max(abs(p$data$estimate[1:18]-v))<1e-10,
            max(abs(pf$data$estimate[1:18]-m$filtered[2,]))<1e-10,
            identical(p$data$estimate[19:54],pf$data$estimate[19:54]),
            identical(p$data$observed[19:36],as.numeric(d$A_mat[2,])),
            identical(p$data$observed[37:54],as.numeric(d$T_mat[2,])),
            max(abs(p$data$estimate[19:36]-predict(m,d,"choice")[2,]))<1e-10,
            max(abs(p$data$estimate[37:54]-predict(m,d,"rt")[2,]))<1e-10)
  p2 <- plot_engagement(m,participant=2L,style="ggplot2")
  b <- plot_behavior(m,d,"rt",style="ggplot2")
  q <- plot_values(m,d,2L,style="ggplot2")
  tr <- plot_transitions(m,d,style="ggplot2")
  stopifnot(max(abs(v-p2$data$probability))<1e-10,
            max(abs(z[,1]-b$data$observed))<1e-10,
            max(abs(c(a)-q$data$value))<1e-10,
            length(unique(q$data$stimulus))==length(unique(d$S_mat[2,])))
  for (g in list(p,pf,p2,b,q,tr,plot_behavior(m,d,style="ggplot2"))) {
    stopifnot(inherits(g,"ggplot"))
    print(g+ggplot2::labs(title="Check"))
  }
  m0 <- fit_rlhmmddm(d,X=NULL,maxit=2)
  print(plot_transitions(m0,d,style="ggplot2"))
  d$X <- cbind(group=d$X,interval=seq_len(14))
  m2 <- fit_rlhmmddm(d,maxit=2)
  print(plot_transitions(m2,d,"interval",style="ggplot2"))
  stopifnot(inherits(try(plot_overview(m,d,participant=0L),silent=TRUE),"try-error"),
            inherits(try(plot_behavior(m,d,style="unused"),silent=TRUE),"try-error"))
}
invisible(grDevices::dev.off())
