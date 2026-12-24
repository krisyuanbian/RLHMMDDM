# RLHMMDDM

**Reinforcement learning and drift diffusion with hidden Markov switching**

How does a participant's decision process change during a reward task? RLHMMDDM fits choices and response times jointly. The single-state RL-DDM models reward learning throughout the task. The RL-HMM-DDM lets the participant switch between engagement and lapses and estimates the probability of engagement on every trial.

[Methods paper](https://doi.org/10.1214/25-AOAS2112) · [Tutorials](https://github.com/krisyuanbian/RLHMMDDM/blob/main/inst/TUTORIALS.md) · [Version 0.1.0](https://github.com/krisyuanbian/RLHMMDDM/blob/main/NEWS.md) · [Issues](https://github.com/krisyuanbian/RLHMMDDM/issues) · [GPL-3](https://github.com/krisyuanbian/RLHMMDDM/blob/main/LICENSE)

![Three panels showing estimated engagement, choice probability and response time over 60 simulated trials](man/figures/overview.png)

In this simulated sequence, estimated engagement falls near trial 10. The probability of choosing action 1 then moves toward 0.5. The top panel uses the full sequence for smoothing. The two lower curves use earlier responses and the current stimulus at the fitted parameters. Orange dots show observed choices and response times. The shaded area under the engagement curve shows its magnitude.

## Installation

Install the latest version from [GitHub](https://github.com/krisyuanbian/RLHMMDDM) with R 4.1 or newer.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("krisyuanbian/RLHMMDDM")
library(RLHMMDDM)
```

The installer handles the required dependency WienR (>= 0.3-17). The overview figure and editable plots also use ggplot2 (>= 3.4.0). Install it with `install.packages("ggplot2")` if needed. The base plots work without it.

To reproduce a tagged version, supply its tag as `ref` in `install_github()`. See [Releases](https://github.com/krisyuanbian/RLHMMDDM/releases) for available tags.

## Quick start

```r
library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(40, 60)
fit <- fit_rlhmmddm(d, maxit = 200)
summary(fit)
if (fit$converged) plot_engagement(fit, participant = 1)
```

## Reproduce the figure

```r
library(RLHMMDDM)
set.seed(1235)
trials <- simulate_rlhmmddm(40, 60)
fit <- fit_rlhmmddm(trials,maxit=200L)
stopifnot(fit$converged)
p <- plot_overview(fit, trials, participant = 1L) +
  ggplot2::labs(title = "Engagement during a simulated reward task",
                subtitle = "Participant 1   /   60 trials")
print(p)
ggplot2::ggsave("overview.pdf", plot = p, width = 8, height = 6, units = "in")
```

The four individual plot functions keep their base R defaults. Pass `style = "ggplot2"` to return a plot you can edit, combine or save.

```r
plot_engagement(fit, participant = 1, style = "ggplot2")
plot_values(fit, trials, participant = 1, style = "ggplot2")
plot_behavior(fit, trials, type = "rt", style = "ggplot2")
plot_transitions(fit, trials, style = "ggplot2")
```

## Fit both models

```r
library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(n = 100, trials = 100)
single <- fit_rlddm(d)
switching <- fit_rlhmmddm(d)
summary(switching)
tail(switching$history)
diagnostics(switching)
if (single$converged && switching$converged) print(compare_models(single, switching))

plot_engagement(switching, participant = 1)
plot_engagement(switching, filtered = TRUE)
```

The first curve estimates the probability of engagement on each trial of participant 1 using the full sequence. The second averages over participants and uses observations through each trial at the fitted parameters. Neither curve measures engagement directly. Filtered estimates from a full-sample fit are still in-sample estimates.

To evaluate a sequence with parameters held fixed, use

```r
post <- rlhmm_posterior(d, coef(switching), q0 = switching$q0)
head(post$transitions)
stopifnot(max(abs(post$engaged - switching$engaged)) < 1e-10)
```

## Estimate the initial action value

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

## Which predictors can I use?

Both transition rows have separate intercepts and slopes. One gives the probability of engagement after a lapse, the other the probability of remaining engaged. The initial engagement probability is common to all participants.

| Supply in `d$X` or the fitter's `X` argument | Interpretation |
|---|---|
| `NULL` | Two intercepts, nine free parameters with fixed `q0` |
| Numeric vector of length n | One effect per transition row |
| Numeric matrix or data frame with n rows and p columns | p slopes per transition row |
| Numeric array of size n × (J − 1) × p | Entry [i, j, k] predicts the transition from trial j to trial j + 1 |

The default fit reads `d$X`. Passing `X = NULL` to the fitter overrides it. For the simulator, omitting `X` generates the paper's binary covariate. Explicit `X = NULL` simulates intercepts alone. Each model adds the intercepts automatically. The fit scales predictors internally and reports slopes in the original units.

```r
# Continue with the simulated panel above
set.seed(51)
participants <- data.frame(group = d$X, age = round(rnorm(100, 38, 9)))
d$X <- model.matrix(~ group + age, participants)
m <- fit_rlhmmddm(d, n_starts = 3, maxit = 200)
transition_coef(m)
m$starts
head(predict(m, d, type = "transition"))
plot_behavior(m, d, type = "rt")
```

Use the same column order and factor contrasts in new data. Passing a separate design to the fitter does not overwrite the caller's data. Set `d$X` to that design before prediction or bootstrap. A time-varying design must use information available before the response it predicts.

## Prepare trial data

Use one row per participant and trial. For a data frame named `records`, run

```r
d <- with(records, rl_trials(id, trial, rt, action, stimulus, reward, X = group))
fit <- fit_rlhmmddm(d, start = c(beta = 0.10), trace = TRUE)
```

| Field | Meaning |
|---|---|
| `id`, `trial` | Participant ID and numeric chronological index, unique within participant |
| `rt` | Positive response time in seconds |
| `action` | Chosen response, 0 for the lower boundary and 1 for the upper boundary |
| `stimulus` | Stimulus coded 0 or 1 using the same response mapping |
| `reward` | Delivered reward in [0, 1] |
| `X` | Optional numeric vector, matrix or data frame repeated within each participant |

You can also supply a list with `T_mat`, `A_mat`, `S_mat`, `R_mat` and optionally `X`. Rows index participants and columns follow chronological order. In this format fixed predictors have one row per participant. Supply transition arrays directly in the list. The simulator also returns `U_mat` for validation. The estimators ignore that matrix.

This version assumes complete rectangular panels and one continuous sequence per participant. There is no automatic reset between blocks. Missing actions and censored RTs require a separate observation model. Do not code omissions as action 0. If the input has an accuracy indicator, reconstruct the chosen response using the stimulus mapping before fitting.

## What the parameters mean

The action-value table starts with `q0` on the diagonal and zero elsewhere. The engaged drift is `c` times the current value difference between actions 1 and 0 for the presented stimulus. After the response, only the chosen cell moves toward the observed reward, with learning rate `beta`. Learning continues after a lapse. The model conditions on the observed stimulus and reward history.

| Parameter | Interpretation |
|---|---|
| `alpha1`, `b` | Engaged boundary separation and relative starting point |
| `c`, `beta` | Drift multiplier and learning rate |
| `tau` | Shared nondecision time in seconds, strictly below the minimum RT |
| `alpha0` | Lapse boundary separation, with zero drift and midpoint start |
| `pi1` | Probability of engagement at the first trial |
| `zeta00`, `zeta01` | Intercept and slope for log odds of engagement after a lapse |
| `zeta10`, `zeta11` | Intercept and slope for log odds of remaining engaged |

With no predictors or one constant column, the fitted flat vector retains two zero slope placeholders for compatibility. With multiple predictors, column k uses coefficients `zeta0k` and `zeta1k`. Use `transition_coef()` for an annotated table. The single-state fit estimates `alpha1`, `b`, `c`, `beta` and `tau`, plus `q0` if requested. Fits pool participants and do not include participant-specific random effects.

## Compatibility with earlier analyses

- `RLHMMDDM::RL_DDM()` accepts the original RLDDM arguments and returns `alpha`, `b`, `c`, `tau` and `beta`. The legacy name `alpha0` means the initial value of the single boundary separation. The corresponding fitted coefficient under `fit_rlddm()` is `alpha1`.
- `RLHMMDDM::EM_RL_HMM_DDM()` accepts the two-state script arguments and returns the eleven estimates and `gamma`. The second slice `gamma[, , 2]` gives engagement probabilities recomputed at the final estimates. Its default thread count is one.
- Both compatibility calls use numerical differences. For convergence details and analytic gradients use `fit_rlddm()` or `fit_rlhmmddm()`. Explicit namespace prefixes avoid conflicts if RLDDM is also attached.

Check `fit$status`, compare several starts and inspect the log likelihood and state occupancy. A converged run can be a local solution. Weak separation of the two states can make transition estimates unstable. Use `bootstrap_rlhmmddm()` to obtain participant bootstrap standard errors and percentile intervals. Check the number of successful draws. See the [replication notes](https://github.com/krisyuanbian/RLHMMDDM/blob/main/DEVELOPMENT.md) for simulation scripts and the [source code](https://github.com/krisyuanbian/RLHMMDDM/tree/main/R) for implementation details.

## Reference

Bian Y, Guo X and Wang Y (2025). [Joint modeling for learning decision-making dynamics in behavioral experiments](https://doi.org/10.1214/25-AOAS2112). *The Annals of Applied Statistics* 19(4), 3372–3393.

## Support

Report an issue on [GitHub](https://github.com/krisyuanbian/RLHMMDDM/issues) with a minimal simulated example, the package version and `sessionInfo()`. Exclude participant data, credentials and identifying details.

## License

GNU General Public License version 3 only. The repository includes the full license text. Run `citation("RLHMMDDM")` in R for the methods reference.
