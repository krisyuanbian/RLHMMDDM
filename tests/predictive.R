library(RLHMMDDM)
fails <- function(x) inherits(try(force(x), silent=TRUE),"try-error")
same <- function(x,y,eps=1e-9) stopifnot(length(x)==length(y),max(abs(x-y)) < eps)
set.seed(4012)
d <- simulate_rlhmmddm(16,25,X=NULL)
set.seed(4012)
stopifnot(identical(d,simulate_rl(16,25,"RL-HMM-DDM")))
a <- fit_rl(d)
b <- fit_rlhmm(d)
j <- fit_rlhmmddm(d,maxit=300)
stopifnot(fails(compare_models(a,j)),fails(AIC(j,a)),fails(BIC(a,j)))
same(AIC(a,b)$AIC,compare_models(a,b)$AIC)
same(BIC(a,b)$BIC,compare_models(a,b)$BIC)
same(AIC(a,k=4),4*a$df-2*a$loglik)
same(BIC(j),summary(j)$BIC)
stopifnot(fails(rlhmm_metrics(b,d)),fails(predict(b,d,type="rt")))

# Both histories forecast trial t before using t's action, reward or RT.
changed <- d
changed$A_mat[,9:25] <- 1-d$A_mat[,9:25]
changed$R_mat[,9:25] <- 1-d$R_mat[,9:25]
changed$T_mat[,9:25] <- 1.3*d$T_mat[,9:25]
changed$S_mat[,10:25] <- 1-d$S_mat[,10:25]
for (fit in list(a,b,j,fit_rl(d,lapse=TRUE),fit_rlddm(d),fit_rlddm(d,lapse=TRUE))) {
  out <- predictive_diagnostics(fit,d,history="joint")
  x <- out$predictions
  same(x$p_action1,as.vector(predict(fit,d,"choice")))
  same(out$summary$brier,mean((x$p_action1-x$action)^2))
  same(out$summary$accuracy,mean((x$p_action1>=.5)==x$action))
  same(sum(out$calibration$n),nrow(x))
  if ("tau" %in% names(coef(fit))) {
    same(x$mean_rt,as.vector(predict(fit,d,"rt")))
  } else same(sum(x$log_loss),-fit$loglik)
  for (history in c("choice","joint")) {
    z <- predictive_diagnostics(fit,d,history=history)$predictions
    y <- predictive_diagnostics(fit,changed,history=history)$predictions
    same(z$p_action1[z$trial<=9L],y$p_action1[y$trial<=9L])
    if ("tau" %in% names(coef(fit)))
      same(z$mean_rt[z$trial<=9L],y$mean_rt[y$trial<=9L])
  }
}
fast <- d
fast$T_mat[1,1] <- coef(j)[["tau"]]/2
z <- predictive_diagnostics(j,fast)
same(z$predictions$p_action1,predictive_diagnostics(j,d)$predictions$p_action1)
joint <- suppressWarnings(predictive_diagnostics(j,fast,history="joint"))
stopifnot(z$summary$below_support == 1L, joint$summary$below_support == 1L,
          fails(predict(j,fast,"choice")))
same(joint$predictions$p_action1[nrow(d$A_mat)+1L],
     z$predictions$p_action1[nrow(d$A_mat)+1L])
# With a centered start, the marginal choice process of the joint model
# reduces to the softmax HMM at rho = alpha1 * c.
j$coefficients["b"] <- .5
j$coefficients["c"] <- 1.2
beta <- coef(j)[["beta"]]
b$coefficients[names(coef(b))] <- c(coef(j),rho=coef(j)[["alpha1"]]*1.2)[names(coef(b))]
same(predictive_diagnostics(j,d)$predictions$p_action1,as.vector(predict(b,d)))
# Saturated displayed probabilities must not give capped or infinite log loss.
a$coefficients["rho"] <- 1000
e <- d
e$A_mat[,1] <- 1-e$S_mat[,1]
same(predictive_diagnostics(a,e)$predictions$log_loss[1],2000)
# Omit RT entirely, including during simulation and conversion.
s <- simulate_rl(12,20,"RL-HMM")
stopifnot(is.null(s$T_mat))
plain <- rl_trials(rep(1:12,20),rep(1:20,each=12),
                   action=as.vector(s$A_mat), stimulus=as.vector(s$S_mat),
                   reward=as.vector(s$R_mat))
same(coef(fit_rl(s)),coef(fit_rl(plain)))
stopifnot(fails(fit_rlddm(plain)))
file <- tempfile(fileext=".pdf")
grDevices::pdf(file)
for (type in c("calibration","choice","match","rt"))
  stopifnot(is.data.frame(plot(z,type)))
# Forecast plots consume the overlay request just as base graphics does.
par(new = TRUE)
plot(z, "calibration")
stopifnot(!par("new"))
# Long, related labels must fit outside the data panel. Plotting does
# not alter stored labels or the caller's graphics margins.
wide <- z
wide$by_trial <- do.call(rbind, lapply(1:4, function(i) {
  one <- z$by_trial
  one$model <- paste0(strrep("Joint model ", 14), i)
  one
}))
mar <- graphics::par("mar")
stopifnot(identical(plot(wide, "rt"), wide$by_trial),
          identical(graphics::par("mar"), mar))
empty <- z
empty$summary <- empty$summary[FALSE,,drop = FALSE]
empty$incomplete <- c("Model A", "Model B")
stopifnot(fails(plot(empty, "rt")),
          any(grepl("Model A, Model B. Inspect x$fits", capture.output(print(empty)),
                    fixed = TRUE)))
grDevices::dev.off()
unlink(file)

if (requireNamespace("ggplot2", quietly=TRUE)) {
  for (kind in c("calibration","choice","match","rt")) {
    figure <- plot(z, type=kind, style="ggplot2")
    stopifnot(inherits(figure,"ggplot"), length(ggplot2::ggplot_build(figure)$data)>=2L)
  }
}
