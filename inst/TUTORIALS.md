# RLHMMDDM tutorials

[Package and installation](https://github.com/krisyuanbian/RLHMMDDM#installation) · [Source](https://github.com/krisyuanbian/RLHMMDDM/tree/main/R) · [Issues](https://github.com/krisyuanbian/RLHMMDDM/issues)

All examples start from simulated observations. No clinical or study files are required.

## 1. Choose the transition design

Simulate two groups and a continuous covariate. Coefficient names use the preceding state followed by the predictor index, with 0 denoting the intercept.

```r
library(RLHMMDDM)
set.seed(308)
X <- cbind(group = rep(0:1, 20), age_z = as.numeric(scale(rnorm(40))))
d <- simulate_rlhmmddm(40, 40, X = X,
  parameters = c(zeta01 = -.4, zeta02 = .25, zeta11 = .9, zeta12 = .3))
m0 <- fit_rlhmmddm(d, X = NULL, maxit = 250)
m1 <- fit_rlhmmddm(d, X = X[, "group"], maxit = 250)
m2 <- fit_rlhmmddm(d, maxit = 250, n_starts = 3)
transition_coef(m2)
diagnostics(m2)
m2$starts
if (all(c(m0$converged, m1$converged, m2$converged))) {
  print(compare_models(m0, m1, m2))
}
```

For a one-unit increase in a covariate, exponentiating a slope gives the conditional odds ratio for engagement on the next trial, holding the other predictors fixed. To compare probabilities at observed profiles, run `head(predict(m2, d, type = "transition"))`. The second row of the coefficient table models staying engaged. A positive slope in this row corresponds to lower odds of leaving engagement.

To include a factor and an interaction, use a design such as `model.matrix(~ group * age_z + site, participants)` with one row per participant and site encoded as a factor. Keep row names aligned with the RT matrix. Set the reference levels before generating the matrix. Avoid a separate indicator for every level in addition to the built-in intercepts.

### Changing predictors between trials

This example uses group and whether the previous response was rewarded. Use previous reward as a predictor only if this is part of the scientific model. It also enters the learning update.

```r
n <- nrow(d$T_mat)
J <- ncol(d$T_mat)
z <- array(0, c(n, J - 1L, 2L), dimnames = list(NULL, NULL, c("group","reward")))
z[, , "group"] <- X[, "group"]
z[, , "reward"] <- d$R_mat[, -J, drop = FALSE]
time_data <- d
time_data$X <- z
mt <- fit_rlhmmddm(time_data, maxit = 250)
transition_coef(mt)
dim(predict(mt, time_data, type = "transition"))
```

The first slice along the second dimension refers to the move from trial 1 to trial 2. For simulation pass a prespecified design, such as time on task, since future rewards have yet to be generated.

## 2. Analyze simulated reward-task records

The default reward mechanism pays correct choices with probabilities 0.30 and 0.75 for stimuli 0 and 1. The example gives one row per participant and trial, as in a behavioral data file.

```r
library(RLHMMDDM)
set.seed(1235)
raw <- simulate_rlhmmddm(100, 100)
records <- data.frame(id = rep(1:100, 100), trial = rep(1:100, each = 100),
  rt = c(raw$T_mat), action = c(raw$A_mat), stimulus = c(raw$S_mat),
  reward = c(raw$R_mat), group = rep(raw$X, 100))
panel <- with(records, rl_trials(id, trial, rt, action, stimulus, reward, group))
fit <- fit_rlhmmddm(panel)
print(summary(fit))
plot_engagement(fit, participant = 1)
plot_values(fit, panel, participant = 1)
plot_behavior(fit, panel, type = "choice")
plot_behavior(fit, panel, type = "rt")
plot_transitions(fit, panel)
```

The choice forecast predicts action 1. To get the probability of choosing correctly for this response mapping, use `ifelse(panel$S_mat == 1, p, 1 - p)` with `p <- predict(fit, panel, type = "choice")`. The RT forecast averages over actions. Q values in the plot are specific to the stimulus on each trial.

The prior, filtered and smoothed engagement curves answer different questions. Prior probabilities use earlier trials. Filtering also uses the current observation. Smoothing includes subsequent trials. Scores evaluated on training records describe within-sample fit. For predictive evaluation, estimate parameters on different participants and keep them fixed during scoring.

### Bootstrap uncertainty

```r
if (fit$converged) {
  boot <- bootstrap_rlhmmddm(fit, panel, B = 10, seed = 490)
  print(table(boot$status))
  print(boot$summary)
}
```

Ten draws illustrate the API. For inference increase the number, examine convergence and boundary flags, and assess whether the interval endpoints have stabilized. Each resampled participant contributes a complete sequence. A failed fit leaves a missing coefficient row. State matrices retained with `keep_states = TRUE` follow the resampled row order recorded in `boot$indices`.

### Prepare a figure for a manuscript

The example uses the individual trial records in `panel` and the fitted switching model from this tutorial. Choose participant rows deliberately. Use synthetic data or obtain appropriate permission before displaying an individual trajectory.

```r
p <- plot_overview(fit, panel, participant = 1) +
  ggplot2::labs(title = "Simulated reward task",
                subtitle = "Smoothed engagement and behavioral predictions")
print(p)
ggplot2::ggsave("participant.pdf", p, width = 8, height = 6)
ggplot2::ggsave("participant.png", p, width = 8, height = 6, dpi = 300)

q <- plot_values(fit, panel, participant = 1, style = "ggplot2")
print(q)
```

In the Q figure the two stimuli appear in separate panels. This prevents a change in stimulus from being mistaken for an abrupt update to the same value. A transition scatterplot uses each observed covariate profile. With multiple predictors it leaves points unconnected because the other predictors can vary.

## 3. Reproduce and extend the simulation checks

Install the package and run the commands from the repository root.

```sh
Rscript replication/quickstart.R
Rscript replication/recovery.R 6 24 40
Rscript replication/case1.R 0
```

The second command runs six replicates per design, with 24 participants and 40 trials. It prints convergence counts, parameter bias, RMSE and mean squared error of smoothed states against known binary states. This small exercise checks code paths. When sourcing the driver interactively, use `plot_recovery(results, "beta")` to inspect estimation error by design. A parameter-recovery study requires many more replicates and the intended sample sizes. The last command runs one Case I replicate without resampling. See the [replication notes](https://github.com/krisyuanbian/RLHMMDDM/blob/main/DEVELOPMENT.md) in the full repository for the original seeds, 50-resample mode and cluster controls.

## 4. Estimate the initial action value

At the first trial, the two matching action–stimulus pairs have value `q0` and the two mismatches have value zero. The default fit fixes `q0 = 2`. To estimate a positive value shared across participants and stimuli, set `estimate_q0 = TRUE`. Then `q0` supplies the starting value, and the fit adds one free parameter. The same option works in `fit_rlddm()`.

```r
library(RLHMMDDM)
set.seed(812)
panel <- simulate_rlhmmddm(n = 60, trials = 80, q0 = 1.5)
fixed <- fit_rlhmmddm(panel, q0 = 2, maxit = 300)
free <- fit_rlhmmddm(panel, q0 = 2, estimate_q0 = TRUE,
                      n_starts = 3, maxit = 300)
free$starts
diagnostics(free)
if (free$converged) {
  print(coef(free)[c("q0", "c", "beta")])
  values <- predict(free, panel, type = "q")
  print(head(values$contrast[1, ]))
}
if (fixed$converged && free$converged) {
  print(compare_models(fixed = fixed, estimated = free))
}
```

The first engaged drift has magnitude `abs(c) * q0`. A reward can help separate these effects only when the participant encounters that stimulus again. The fitter detects the absence of such rewards. Even with informative trials, a low learning rate or a short sequence can make estimates unstable. Inspect the estimates across starts. The participant bootstrap re-estimates a free initial value on every draw.

`compare_models()` reports AIC and BIC for converged fits. Its BIC penalty uses the total number of trials across participants, consistent with `nobs()`. Compare fits on the same observations.

### Check sensitivity to the starting value

```r
starts <- c(0.5, 1, 2, 4)
fits <- lapply(starts, function(a)
  fit_rlhmmddm(panel, q0 = a, estimate_q0 = TRUE, maxit = 300))
do.call(rbind, lapply(seq_along(fits), function(i) {
  m <- fits[[i]]
  data.frame(start = starts[i], q0 = m$q0, c = coef(m)[["c"]],
             beta = coef(m)[["beta"]], logLik = m$loglik, status = m$status)
}))
```

Compare the converged rows. Nearly equal likelihoods with different estimates suggest weak information or several optima. For a fixed-value sensitivity analysis, repeat the fits with `estimate_q0 = FALSE`. When scoring coefficients from a fit with a fixed nondefault value, supply `q0 = m$q0` to `rlhmm_posterior()`. A free value travels in `coef(m)`.

Run `Rscript replication/q0-recovery.R 10 60 80` in the [source tree](https://github.com/krisyuanbian/RLHMMDDM) to compare simulated starting values across replicates. Ten replicates are illustrative.
