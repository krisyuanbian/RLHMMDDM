# RLHMMDDM <img src="man/figures/logo.png" align="right" width="132" alt="RLHMMDDM hex logo" />

**Reinforcement learning and drift-diffusion models with hidden Markov switching**

When a participant makes several unexpected choices in a row, how much should that change our prediction for the next trial? Response times can help distinguish a brief lapse from a longer period of disengagement.

RLHMMDDM fits six models to two-choice reward tasks. You can analyze choices alone or model choices and response times (RTs) together.

| How lapses occur | Choices only | Choices and RTs |
| --- | --- | --- |
| No lapse state | `fit_rl(d)` | `fit_rlddm(d)` |
| Independently on each trial | `fit_rl(d, lapse = TRUE)` | `fit_rlddm(d, lapse = TRUE)` |
| Switching between engagement and lapses | `fit_rlhmm(d)` | `fit_rlhmmddm(d)` |

All six models use the Rescorla–Wagner learning rule (Rescorla & Wagner, 1972). After each trial, the value of the chosen action for the current stimulus moves toward the reward received. Learning continues during a lapse.

The choice-only models use a softmax rule to translate learned values into choice probabilities. In the RL-HMM of [Guo, Zeng and Wang (2025)](https://doi.org/10.1093/biostatistics/kxae033), the probability of a lapse depends on the previous state. We compare this model with independent lapses, following [Li et al. (2024)](https://doi.org/10.1016/j.jmp.2024.102842).

RL-DDM uses a drift-diffusion model (DDM) to predict both the choice and the response time. Following [Pedersen, Frank and Biele (2017)](https://doi.org/10.3758/s13423-016-1199-y), the drift rate is proportional to the difference between the two learned action values.

In RL-HMM-DDM, [Bian, Guo and Wang (2025, Sections 2.3–2.4)](https://doi.org/10.1214/25-AOAS2112) use this rule during engagement. When evidence starts midway between the boundaries, the engaged choice probabilities match those of RL-HMM with reward sensitivity `rho = alpha1 * c`. During a lapse, the drift rate is zero and evidence starts midway between the response boundaries. Each action then has probability 0.50, mimicking random guessing.

[Worked examples](inst/TUTORIALS.md) · [Vignette](vignettes/decision-noise.Rmd) · [Release notes](NEWS.md) · [Replication](DEVELOPMENT.md)

## Installation

Use R 4.1 or later. To install the current version from GitHub, run

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("krisyuanbian/RLHMMDDM")
```

To include the rendered vignette, install [Pandoc](https://pandoc.org/installing.html) if needed. The following commands also rebuild an existing installation of the same revision.

```r
install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github("krisyuanbian/RLHMMDDM",
                        build_vignettes = TRUE, force = TRUE)
vignette("decision-noise", package = "RLHMMDDM")
```

To reproduce a tagged version, pass its tag as `ref` to `install_github()`. See [Releases](https://github.com/krisyuanbian/RLHMMDDM/releases) for available tags.

### Install from a built R source archive

If you have `RLHMMDDM_0.2.0.tar.gz` built with `R CMD build`, open R in its directory and run

```r
install.packages(c("WienR", "digest", "ggplot2"))
install.packages("RLHMMDDM_0.2.0.tar.gz", repos = NULL, type = "source")
```

The package requires WienR 0.3-17 or later. The overview figure and editable plots use ggplot2 3.4.0 or later. You can use the other plots with base R.

To build the archive from a checkout, install those dependencies plus `knitr`, `rmarkdown` and Pandoc. Run `R CMD build .` in a terminal at the repository root. The archive includes the rendered vignette.

## Fit a switching model

Simulate 40 participants completing 60 trials each. By default, `simulate_rlhmmddm()` also generates a binary group indicator. The model lets the probability of switching states depend on group. Use `X = NULL` in the simulator for a model without transition predictors.

```r
library(RLHMMDDM)
set.seed(1235)
d <- simulate_rlhmmddm(40, 60)
fit <- fit_rlhmmddm(d)
summary(fit)
diagnostics(fit)
plot_engagement(fit, participant = 1)
```

To see the choices and RTs alongside the engagement curve, run `plot_overview(fit, d, participant = 1)`. The [figure script](replication/overview.R) saves both PDF and PNG versions.

![Participant 1 over 60 simulated trials. Panel A shows smoothed engagement. Panels B and C show predicted and observed choices and response times.](man/figures/overview.png)

Panel A shows the smoothed probability of engagement at each trial using all 60 trials for participant 1. Panels B and C compare the observed choices and RTs with one-step-ahead predictions based on the current stimulus and earlier trials. All three panels use the same model fitted to all 40 participants.

To fit the same data without a lapse state, use `fit_rlddm()`. Both fits use the same choices and RTs, so you can compare their AIC and BIC.

```r
baseline <- fit_rlddm(d)
if (baseline$converged && fit$converged) {
  compare_models(RL_DDM = baseline, RL_HMM_DDM = fit)
}
```

## Predict choices for new participants

How well does each model predict the next choice? We simulate 80 participants completing 80 trials each under RL-HMM-DDM. During engagement, evidence starts closer to the boundary for action 1 (`b = 0.80`). When the two actions have equal value, the probability of choosing action 1 is 80% during engagement and 50% during a lapse.

We use the same five folds for all six models. In each fold, `cv_rl()` fits the models to 64 participants and predicts choices for the other 16, one trial at a time. Each prediction uses the current stimulus and earlier stimuli, choices and rewards. With `history = "joint"`, RL-HMM-DDM also uses the participant’s earlier RTs to update the probability of engagement.

```r
library(RLHMMDDM)
set.seed(20261228)
panel <- simulate_rl(80, 80, "RL-HMM-DDM", q0 = 2,
  parameters = c(pi1 = .8, beta = .14, c = 1.7, b = .80, tau = .1,
                 alpha0 = .8, alpha1 = 1.6, zeta00 = -2, zeta10 = 2.5))
models <- c("RL", "RL-lapse", "RL-HMM", "RL-DDM", "RL-lapse-DDM", "RL-HMM-DDM")
cv <- cv_rl(panel, models, folds = 5, seed = 1235, history = "joint")
cv$fits
cv$summary
plot(cv, "calibration")
```

Each row summarizes 6,400 held-out choices. Accuracy is the percentage of choices predicted correctly. Log loss penalizes confident errors more heavily. Lower log loss indicates better probability forecasts.

| Model | Accuracy | Log loss |
| --- | ---: | ---: |
| RL | 66.03% | 0.6092 |
| RL-lapse | 66.03% | 0.6092 |
| RL-HMM | 66.03% | 0.5965 |
| RL-DDM | 68.69% | 0.5923 |
| RL-lapse-DDM | 68.67% | 0.5898 |
| **RL-HMM-DDM** | **68.66%** | **0.5514** |

RL-HMM-DDM predicted **168 more choices correctly** than RL-HMM. The three drift-diffusion models had nearly identical accuracy. RL-HMM-DDM had the lowest log loss. The calibration plot compares predicted probabilities of action 1 with how often participants chose it.

Check `cv$fits` for convergence warnings. Only models that finish every fold receive a pooled score.

## Predict response times for new participants

The three drift-diffusion models also predict how long a participant will take to respond. Each predicts the mean RT before observing the current choice or RT. We can use the same cross-validation results to compare mean absolute errors in milliseconds.

```r
with(subset(cv$summary, !is.na(rt_mae)),
     data.frame(model, MAE_ms = round(1000 * rt_mae)))
plot(cv, "rt")
```

In this simulation, mean absolute RT error was **191 ms** for RL-DDM, **189 ms** for RL-lapse-DDM and **182 ms** for RL-HMM-DDM. The plot compares predicted and observed mean RTs across participants at each trial.

The vignette [*Predicting choices from rewards and response times*](vignettes/decision-noise.Rmd) shows what happens when evidence starts midway between the boundaries (`b = 0.50`). It also compares RL-HMM-DDM forecasts with and without earlier RTs from the held-out participant. Both analyses use the training participants’ choices and RTs. If you installed the rendered vignette, open it in R.

```r
vignette("decision-noise", package = "RLHMMDDM")
```

## Prepare your data

Start with one row per participant and trial. In this example, `records` includes a participant-level predictor called `group`. Omit `X = group` if you have no transition predictors.

```r
library(RLHMMDDM)
task <- with(records, rl_trials(id, trial, rt, action, stimulus, reward, X = group))
```

| Field | What to supply |
| --- | --- |
| `id`, `trial` | Participant ID and a numeric trial index in chronological order |
| `action`, `stimulus` | Binary codes 0 and 1. Use the action the participant chose, even on errors. |
| `reward` | Reward received, between 0 and 1 |
| `rt` | Positive response time in seconds. Omit this argument for choice-only data and name the remaining arguments. |
| `X` | Optional numeric predictors. In `rl_trials()`, each predictor must be constant within a participant. |

All participants must have the same set of trial indices. The model treats each participant's history as one continuous sequence across blocks. It assumes complete responses and does not handle omissions or censored RTs. Reserve action 0 for an observed response.

## Where to go next

- [Worked examples](inst/TUTORIALS.md) cover trial records, transition predictors, the initial action value, participant bootstrap intervals and held-out forecasts.
- For the participant summaries in Bian, Guo and Wang (2025), use `rlhmm_metrics(fit, d)$participant`. The engagement score averages the smoothed log odds of engagement over trials.
- For numerical checks, simulation scripts and the original analysis interface, see [Validation and replication](DEVELOPMENT.md).
- To report a problem, include a short simulated example and `sessionInfo()`. Keep participant records private.

## References

If you use RLHMMDDM in your research, please cite Bian, Guo and Wang (2025).

Bian, Y., Guo, X., & Wang, Y. (2025). [Joint modeling for learning decision-making dynamics in behavioral experiments](https://doi.org/10.1214/25-AOAS2112). *The Annals of Applied Statistics, 19*(4), 3372–3393.

Guo, X., Zeng, D., & Wang, Y. (2025). [HMM for discovering decision-making dynamics using reinforcement learning experiments](https://doi.org/10.1093/biostatistics/kxae033). *Biostatistics, 26*(1), kxae033.

Li, J.-J., Shi, C., Li, L., & Collins, A. G. E. (2024). [Dynamic noise estimation: A generalized method for modeling noise fluctuations in decision-making](https://doi.org/10.1016/j.jmp.2024.102842). *Journal of Mathematical Psychology, 119*, 102842.

Pedersen, M. L., Frank, M. J., & Biele, G. (2017). [The drift diffusion model as the choice rule in reinforcement learning](https://doi.org/10.3758/s13423-016-1199-y). *Psychonomic Bulletin & Review, 24*(4), 1234–1251.

Rescorla, R. A., & Wagner, A. R. (1972). A theory of Pavlovian conditioning: Variations in the effectiveness of reinforcement and nonreinforcement. In A. H. Black & W. F. Prokasy (Eds.), *Classical conditioning II: Current theory and research* (pp. 64–99). Appleton-Century-Crofts.

Run `citation("RLHMMDDM")` for the methods paper and software citation. RLHMMDDM 0.2.0 is licensed under the [GNU General Public License version 3](LICENSE).
