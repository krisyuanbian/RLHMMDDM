# Run with RLHMMDDM 0.2.0 installed. All RT errors below are in milliseconds.
# Usage: Rscript --vanilla compare-bias.R [workers] [new output directory]
library(RLHMMDDM)
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else 1L
if (.Platform$OS.type == "windows") workers <- 1L
stopifnot(workers %in% 1:3)
output <- if (length(args) > 1) args[2] else "bias-results"
stopifnot(dir.create(output), dir.create(file.path(output,"rt-forecasts")))
# The first seed reproduces the worked example. The other 20 quantify variability.
grid <- expand.grid(b = c(.80, .50), seed = 20261228:20261248)
one_run <- function(i) {
  seed <- grid$seed[i]
  b <- grid$b[i]
  set.seed(seed)
  d <- simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
    parameters = c(pi1 = .8, beta = .14, c = 1.7, b = b, tau = .1,
                   alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
  rows <- function(i) lapply(d[c("S_mat","A_mat","R_mat","T_mat")],
                             function(x) x[i, , drop = FALSE])
  train <- rows(17:80)
  test <- rows(1:16)
  u <- d$U_mat[1:16, ]
  hmm <- fit_rlhmm(train)
  ddm <- fit_rlhmmddm(train)
  if (!hmm$converged || !ddm$converged)
    stop("Fit failed at seed ", seed, ", b = ", b, " (",hmm$status,", ",ddm$status,")")
  plain <- fit_rlddm(train)
  static <- fit_rlddm(train, lapse = TRUE)
  if (!plain$converged || !static$converged)
    stop("RT comparison failed at seed ", seed, ", b = ", b)
  # The same fitted joint model is scored twice on the held-out participants.
  # Change only which earlier responses are used to update engagement.
  rt_predictions <- function(fit, history = "choice") {
    x <- predictive_diagnostics(fit, test, history = history)
    p <- x$predictions
    stopifnot(nrow(p) == 1280, !anyDuplicated(p[c("participant","trial")]),
              all(is.finite(p$mean_rt)), all(p$rt == test$T_mat[cbind(p$participant,p$trial)]))
    err <- p$mean_rt - p$rt
    stopifnot(abs(mean(abs(err)) - x$summary$rt_mae) < 1e-10,
              abs(sqrt(mean(err^2)) - x$summary$rt_rmse) < 1e-10)
    pred <- matrix(NA_real_, 16, 80)
    pred[cbind(p$participant,p$trial)] <- p$mean_rt
    pred
  }
  pred <- list(RL_DDM = rt_predictions(plain), RL_lapse_DDM = rt_predictions(static),
               no_rt_history = rt_predictions(ddm), joint = rt_predictions(ddm, "joint"))
  stopifnot(max(abs(pred$joint[,1]-pred$no_rt_history[,1])) < 1e-10)
  ms <- lapply(pred, function(x) {
    error <- 1000 * (x - test$T_mat)
    c(mae = mean(abs(error)), rmse = sqrt(mean(error^2)), bias = mean(error))
  })
  saveRDS(c(list(observed = test$T_mat),pred),
          file.path(output,"rt-forecasts",sprintf("%d-%.2f.rds",seed,b)))
  get_results <- function(fit, history) {
    s <- predictive_diagnostics(fit, test, history = history)$summary
    stopifnot(s$n == 1280)
    c(loss = s$log_loss, choice = 100 * s$accuracy)
  }
  states <- function(fit) {
    p <- predict(fit, test, type = "prior")
    f <- predict(fit, test, type = "filtered")
    s <- predict(fit, test, type = "engaged")
    stopifnot(all(dim(s) == dim(u)), all(is.finite(s)),all(s >= 0 & s <= 1))
    acc <- function(prob) 100 * mean((prob >= .50) == u)
    c(prior = acc(p), filtered = acc(f), smoothed = acc(s),
      brier = mean((s-u)^2), sensitivity = 100*mean(s[u == 1] >= .50),
      specificity = 100*mean(s[u == 0] < .50), prior_brier = mean((p-u)^2))
  }
  if (seed == 20261228) {
    rec <- data.frame(participant = rep(1:16,80), trial = rep(1:80,each=16),
      stimulus = c(test$S_mat), action = c(test$A_mat), reward = c(test$R_mat),
      rt = c(test$T_mat), engaged = c(u),
      hmm_filtered = c(predict(hmm,test,type="filtered")), ddm_filtered = c(predict(ddm,test,type="filtered")),
      hmm_smoothed = c(predict(hmm,test,type="engaged")), ddm_smoothed = c(predict(ddm,test,type="engaged")))
    write.csv(rec, file.path(output,sprintf("trials-%.2f.csv",b)),row.names=FALSE)
  }
  res <- data.frame(seed,b,
      t(c(hmm = c(get_results(hmm,"choice"), states(hmm)),
          joint = c(get_results(ddm,"joint"), states(ddm)),
          no_rt_history = get_results(ddm,"choice"))),
      t(unlist(ms)), plain_tau=unname(coef(plain)["tau"]),
      static_tau=unname(coef(static)["tau"]),
      plain_flags=paste(diagnostics(plain)$flags,collapse=", "),
      static_flags=paste(diagnostics(static)$flags,collapse=", "),
      b_hat=unname(coef(ddm)["b"]), tau=unname(coef(ddm)["tau"]),
      rt_min=min(test$T_mat), prevalence=mean(u), match=mean(test$A_mat==test$S_mat),
      hmm_flags=paste(diagnostics(hmm)$flags,collapse=", "),
      ddm_flags=paste(diagnostics(ddm)$flags,collapse=", "))
  print(res[,c("seed","b","hmm.choice","joint.choice","hmm.smoothed","joint.smoothed","b_hat")],row.names=FALSE)
  res
}
res <- parallel::mclapply(seq_len(nrow(grid)), function(i)
  tryCatch(one_run(i),error=function(e) list(i=i,reason=conditionMessage(e))),
  mc.cores=workers, mc.preschedule=FALSE, mc.set.seed=FALSE)
failed <- !vapply(res,is.data.frame,logical(1))
if (any(failed)) {
  print(res[failed])
  saveRDS(res,file.path(output,"partial.rds"))
  stop("Inspect failed runs before reporting any comparisons.")
}
z <- do.call(rbind,res)
write.csv(z,file.path(output,"panel-scores.csv"),row.names=FALSE)
calc <- function(d) do.call(rbind,lapply(c("loss","choice","prior","filtered","smoothed","brier","sensitivity","specificity","prior_brier"),function(k) {
  h <- d[[paste0("hmm.",k)]]
  j <- d[[paste0("joint.",k)]]
  data.frame(b=d$b[1],measure=k,n=length(h),hmm=mean(h),joint=mean(j),
             difference=mean(j-h),mcse=sd(j-h)/sqrt(length(h)),joint_larger=sum(j>h),ties=sum(j==h))
}))
replicates <- subset(z,seed != 20261228)
tab <- do.call(rbind,lapply(split(replicates,replicates$b),calc))
write.csv(tab,file.path(output,"mean-scores.csv"),row.names=FALSE)
print(tab,row.names=FALSE,digits=5)

# The first seed is excluded from all means and paired differences.
rt_summary <- do.call(rbind,lapply(split(replicates,replicates$b),function(d)
  do.call(rbind,lapply(c("RL_DDM","RL_lapse_DDM","no_rt_history","joint"),function(m) {
    x <- d[[paste0(m,".mae")]]
    delta <- x - d$joint.mae
    data.frame(b=d$b[1],model=m,n=length(x),mae_ms=mean(x),
      rmse_ms=mean(d[[paste0(m,".rmse")]]),bias_ms=mean(d[[paste0(m,".bias")]]),
      mae_reduction_ms=mean(delta),mcse_ms=sd(delta)/sqrt(length(x)),
      joint_lower=sum(delta>0))
  }))))
write.csv(rt_summary,file.path(output,"rt-summary.csv"),row.names=FALSE)
print(rt_summary,row.names=FALSE,digits=6)
