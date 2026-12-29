# Analyzing a two-choice reward task with RLHMMDDM

A participant sometimes chooses the action with the lower learned value. Did the two actions have similar values, or was the participant responding at random? A switching model uses the sequence of choices and response times (RTs) to estimate how likely the participant was to be engaged on each trial.

Each numbered section starts with its own simulated data. Run the code blocks in order within a section. The examples use base R graphics unless you choose to export a figure with ggplot2.

## 1. From trial records to an engagement curve

### Prepare the trial records

Suppose 40 participants each completed 60 trials of a probabilistic reward task with two stimuli and two actions. A correct action matches the stimulus label. It earns one point with probability 0.30 for stimulus 0 and 0.75 for stimulus 1. An incorrect action earns nothing.

The first block creates a table like one you might export from a task. If you already have one row per participant and trial, start with `rl_trials()` below.

```r
library(RLHMMDDM)
set.seed(1235)
raw <- simulate_rlhmmddm(40, 60)
records <- data.frame(
  id = rep(1:40, 60), trial = rep(1:60, each = 40),
  rt = c(raw$T_mat), action = c(raw$A_mat), stimulus = c(raw$S_mat),
  reward = c(raw$R_mat), group = rep(raw$X, 60)
)
head(records)
```

Use seconds for RTs and code each action and stimulus as 0 or 1. Every participant needs a complete record for the same set of trials. If trial numbers restart in each block, give each trial a unique index in chronological order. The model carries learning and engagement across blocks.

We fit the RL-HMM-DDM of [Bian, Guo and Wang (2025, Sections 2.3–2.4)](https://doi.org/10.1214/25-AOAS2112). During engagement, the model uses the RL-DDM choice rule described by [Pedersen, Frank and Biele (2017)](https://doi.org/10.3758/s13423-016-1199-y). The difference between the two learned action values determines the drift rate. With a centered starting point, the engaged choice probabilities match those of RL-HMM when `rho = alpha1 * c`. During a lapse, the drift rate is zero and evidence starts midway between the response boundaries. Each action then has probability 0.50, mimicking random guessing.

```r
panel <- with(records, rl_trials(id, trial, rt, action, stimulus, reward, X = group))
dim(panel$A_mat)
fit <- fit_rlhmmddm(panel)
summary(fit)
diagnostics(fit)
```

Participants occupy the rows of `panel$A_mat` in order of first appearance. Its columns follow trial order. Check convergence and inspect `diagnostics(fit)$occupancy` before interpreting either state. If one state is rare, its parameters may be hard to estimate even when the fit converges.

### Read the curves

```r
plot_engagement(fit, participant = 1)
plot_values(fit, panel, participant = 1)
plot_behavior(fit, panel, type = "choice")
plot_behavior(fit, panel, type = "rt")
plot_transitions(fit, panel)
```

The first two plots follow participant 1. The engagement curve uses the full sequence, so a later response can change the estimated probability of engagement on an earlier trial. The two action values correspond to the stimulus shown on each trial. A jump can reflect a change of stimulus.

The behavior plots average across participants at each trial. The choice curve averages the probabilities of action 1. In this task, a response is correct if the action matches the stimulus. For stimulus 1 the probability of a correct response is the probability of action 1. For stimulus 0 subtract that probability from one. The RT curve averages over both possible responses. The last plot shows how the chance of engagement on the next trial varies by group and current state.

For a closer look, compare three estimates of engagement for the first six trials.

```r
head(cbind(
  prior = predict(fit, panel, type = "prior")[1, ],
  filtered = predict(fit, type = "filtered")[1, ],
  smoothed = predict(fit, type = "engaged")[1, ]
))
```

At fixed parameter estimates, the prior uses earlier trials, the filtered estimate adds the current choice and RT, and the smoothed estimate also uses later trials. All three use parameters estimated from these participants. Section 4 shows how the initial probability of engagement affects forecasts for new participants.

### Check whether the model reproduces the task

```r
check <- replicate_rl(fit, panel, reward = NULL, reps = 20)
check$summary
```

Compare the observed frequency of repeated actions and the RT percentiles with the simulated ranges. For example, a model might reproduce the median RT but miss the slowest responses. Each simulated participant responds to the original stimuli and learns from the rewards earned by those new responses.

Here `reward = NULL` specifies the reward rule used to generate the data. Supply your task's reward function if it differs. The ranges describe variation across simulated tasks with the fitted parameters held fixed. Use several hundred replications or more to estimate tail quantiles.

### Estimate uncertainty by resampling participants

```r
boot <- bootstrap_rlhmmddm(fit, panel, B = 10, seed = 490)
table(boot$status)
boot$flags
boot$summary
```

Each draw resamples participants with their entire trial histories. Ten draws let you check that the refits work. For inference, increase `B` until the interval endpoints are stable. Check how often the model fails to converge or a state becomes rare. Failed draws have missing coefficient rows and drop out of the intervals. Converged draws with boundary warnings remain in the summary.

### Save a participant figure

This optional block requires ggplot2 and writes two files in the working directory.

```r
p <- plot_overview(fit, panel, participant = 1) +
  ggplot2::labs(title = "Simulated reward task",
                subtitle = "Smoothed engagement and behavioral predictions")
print(p)
ggplot2::ggsave("participant.pdf", p, width = 8, height = 6)
ggplot2::ggsave("participant.png", p, width = 8, height = 6, dpi = 300)
print(plot_values(fit, panel, participant = 1, style = "ggplot2"))
```

In the final plot, each stimulus has its own panel. Follow one panel to see how feedback changes the value of each action when that stimulus appears again.

### A two-armed bandit

Suppose the same two arms are available on every trial. Each participant learns one value for each arm. In the probabilistic reward task above, participants learn a separate pair of values for each stimulus. RLHMMDDM supports at most two such pairs per participant.

For recorded data, pass the chosen arm (0 or 1) as `action` and its observed payoff (between 0 and 1) as `reward` to `rl_trials()`. Set `stimulus = rep(0, length(action))`. A constant vector of ones works equally well. With a constant code, matching the stimulus simply means choosing that arm, so the match rate does not measure accuracy.

Fix `q0 = 0` when fitting the model so that both arms start at zero. The default `q0 = 2` would give the arm matching the stimulus code a head start. In the drift-diffusion models, the starting fraction `b` can still favor one response even when the two action values are equal.

To simulate a bandit, supply the reward rule for each arm. The default rule rewards only actions that match the stimulus. Here arm 0 pays one point with probability 0.30 and arm 1 with probability 0.70.

```r
library(RLHMMDDM)
set.seed(1235)
arm_reward <- function(action, stimulus) {
  rbinom(1, 1, c(0.30, 0.70)[action + 1])
}
bandit <- simulate_rl(
  n = 40, trials = 60, model = "RL-HMM-DDM",
  stimulus = matrix(0, 40, 60), q0 = 0,
  parameters = c(beta = 0.2, c = 3, b = 0.5),
  reward = arm_reward
)
bandit_fit <- fit_rlhmmddm(bandit, q0 = 0)
diagnostics(bandit_fit)
```

The fit uses the observed rewards. The reward probabilities are needed only to simulate new data. For a choice-only switching model, use `fit_rlhmm(bandit, q0 = 0)`.

## 2. What predicts a return to engagement?

A group difference in engagement could arise in two ways. Participants in one group might return to engagement more readily after a lapse, or they might stay engaged longer. The model estimates a separate logistic regression for each transition.

```r
library(RLHMMDDM)
set.seed(308)
X <- cbind(group = rep(0:1, 20), age_z = as.numeric(scale(rnorm(40))))
d <- simulate_rlhmmddm(40, 40, X = X,
  parameters = c(zeta01 = -.4, zeta02 = .25, zeta11 = .9, zeta12 = .3))
m0 <- fit_rlhmmddm(d, X = NULL)
m1 <- fit_rlhmmddm(d, X = X[, "group"])
m2 <- fit_rlhmmddm(d, n_starts = 3)
m2$starts
diagnostics(m2)
transition_coef(m2)
head(predict(m2, d, type = "transition"))
if (all(c(m0$converged, m1$converged, m2$converged))) {
  print(compare_models(intercepts = m0, group = m1, group_age = m2))
}
```

Read the `group` column of `transition_coef(m2)`. The first row measures the group difference in log odds of returning to engagement after a lapse. The second measures the group difference in log odds of staying engaged. Exponentiate each slope to obtain the corresponding odds ratio for group 1 versus group 0 at the same age. The `age_z` slopes describe a one-standard-deviation increase in age.

In this simulation, AIC favors the model with both predictors. BIC gives a slight advantage to the intercept-only model. To assess how well the predictors generalize, compare their forecasts on the same held-out participants.

For factors and interactions, use a design such as `model.matrix(~ group * age_z + site, participants)`, with `site` coded as a factor. Set reference levels first and align participant rows with the trial matrices. The fitter supplies both intercepts.

### Let a predictor change between trials

Does a reward on trial *j* help predict engagement on trial *j* + 1? Reward already updates the chosen action value. Including it in the transition model allows a separate association with next-trial engagement.

```r
n <- nrow(d$T_mat)
J <- ncol(d$T_mat)
z <- array(0, c(n, J - 1L, 2L),
           dimnames = list(NULL, NULL, c("group", "reward")))
z[, , "group"] <- X[, "group"]
z[, , "reward"] <- d$R_mat[, -J, drop = FALSE]
time_data <- d
time_data$X <- z
mt <- fit_rlhmmddm(time_data)
transition_coef(mt)
dim(predict(mt, time_data, type = "transition"))
```

There are 39 transitions in 40 trials. The first column of `z[, , "reward"]` contains the rewards from trial 1. The final reward has no following trial to predict. For simulations with `replicate_rl()`, use predictors fixed by design, such as time on task. Observed rewards depend on the original actions and cannot serve as fixed predictors for newly simulated choices.

## 3. How much does the initial action value matter?

The Rescorla–Wagner learning rule (Rescorla & Wagner, 1972) updates action values after each trial. What values should we use before the first response? In this task, actions that match the stimulus start at `q0` and the other actions start at zero. The default is `q0 = 2`. Here we simulate a task with `q0 = 1.5`, then fit one model with the default and another that estimates a common positive initial value.

```r
library(RLHMMDDM)
set.seed(812)
panel <- simulate_rlhmmddm(n = 60, trials = 80, q0 = 1.5)
fixed <- fit_rlhmmddm(panel, q0 = 2)
free <- fit_rlhmmddm(panel, q0 = 2, estimate_q0 = TRUE, n_starts = 3)
free$starts
diagnostics(free)
coef(free)[c("q0", "c", "beta")]
if (fixed$converged && free$converged) {
  print(compare_models(fixed = fixed, estimated = free))
}
```

With `estimate_q0 = TRUE`, the supplied value of 2 is the starting point for estimation. The fitted value is about 1.30 in this sample. Estimating it adds one parameter. The same option works in `fit_rlddm()`.

If a participant is engaged on trial 1, the drift has magnitude `abs(c) * q0`. Distinguishing these two parameters depends on what happens after feedback. A reward can help separate them only if the participant encounters that stimulus again. With short sequences or slow learning, several combinations of `q0`, `c` and `beta` may fit nearly equally well.

### Try different starting values

```r
starts <- c(0.5, 1, 2, 4)
fits <- lapply(starts, function(a)
  fit_rlhmmddm(panel, q0 = a, estimate_q0 = TRUE))
do.call(rbind, lapply(seq_along(fits), function(i) {
  m <- fits[[i]]
  data.frame(start = starts[i], q0 = m$q0, c = coef(m)[["c"]],
             beta = coef(m)[["beta"]], logLik = m$loglik, status = m$status)
}))
```

Here all four starts give similar estimates and log likelihoods. If you want to assess the effect of fixing `q0` at different values, repeat this block with `estimate_q0 = FALSE`. When using `rlhmm_posterior()` with a fixed, nondefault value, pass `q0 = m$q0`. For an estimated value, `coef(m)` already includes it.

## 4. How does initial engagement affect choice predictions?

In the RL-HMM of [Guo, Zeng and Wang (2025)](https://doi.org/10.1093/biostatistics/kxae033), a participant can start the task engaged or in a lapse. By default, `fit_rlhmm()` estimates the probability of starting engaged separately from the probability of staying engaged between trials. For a model without transition predictors, `initial_state = "stay"` sets these probabilities equal, as in [Li et al. (2024)](https://doi.org/10.1016/j.jmp.2024.102842).

We use the centered starting point (`b = 0.50`) from the vignette to study initial engagement. The starting point describes where evidence begins within a trial. Initial engagement describes the state on the first trial. Participants have an 80% chance of starting engaged and about a 92% chance of staying engaged. We fit both models without response times and compare them on the same five groups of held-out participants. All 80 trials from each participant stay together.

```r
library(RLHMMDDM)
set.seed(20261228)
panel <- simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
  parameters = c(pi1 = .8, beta = .14, c = 1.7, b = .5, tau = .1,
                 alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
models <- list(
  free = list(model = "RL-HMM", initial_state = "estimate"),
  tied = list(model = "RL-HMM", initial_state = "stay")
)
cv <- cv_rl(panel, models, folds = 5, seed = 1235)
subset(cv$by_trial, trial == 1,
       select = c(model, observed_match, predicted_match))
cv$summary[, c("model", "n", "log_loss")]
```

Across all 6,400 choices, the two models had nearly identical mean log loss (0.5547 and 0.5554). The difference is easier to see on the first trial. Of the 80 participants, 71 (88.8%) chose the action matching the stimulus. The model with separate estimates predicted a match with an average probability of 86.7%, compared with 95.2% under the constraint. These are probabilities of matching the stimulus. Even a participant who starts in a lapse has a 50% chance of a match.

For the full comparison of all six models and the effect of earlier response times, open *Predicting choices from rewards and response times* with `vignette("decision-noise", package = "RLHMMDDM")`.

## 5. Reproduce the simulation checks

These commands use scripts from the source repository. After installing the package, run them in a terminal from the repository root.

```sh
Rscript replication/quickstart.R
Rscript replication/recovery.R 6 24 40
Rscript replication/case1.R 0
```

The first script fits the two original joint models. The second runs six simulations for each transition design, with 24 participants and 40 trials per participant. It reports convergence, bias, root mean squared error and the mean squared error of the smoothed engagement probabilities against the simulated states. Use more replicates and your planned sample size for a parameter recovery study.

The last command runs one Case I simulation without bootstrap resampling and writes the result under `out/`. See `DEVELOPMENT.md` in the source repository for the original seeds, bootstrap settings and a separate study of initial action values.
