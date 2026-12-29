# RLHMMDDM <img src="man/figures/logo.png" align="right" width="132" alt="RLHMMDDM hex logo" />

**Reinforcement learning and drift-diffusion models with hidden Markov switching**

RLHMMDDM fits six reinforcement learning (RL) models to reward tasks with two actions and up to two stimulus categories. You can estimate the probability of engagement on each trial and predict a participant’s next choice and response time (RT).

[Package website](https://yuanbian.netlify.app/rlhmmddm/) · [Interactive demo](https://yuanbian.netlify.app/publication/aoas2025/#interactive-demo) · [Worked examples](https://yuanbian.netlify.app/rlhmmddm/articles/tutorials.html) · [Compare models](https://yuanbian.netlify.app/rlhmmddm/articles/decision-noise.html) · [Function reference](https://yuanbian.netlify.app/rlhmmddm/reference/)

When participants are engaged, learned action values guide their choices. During a lapse, both actions are equally likely. The models differ in how they account for lapses and whether they use RTs.

| Lapse model | Choices only | Choices and RTs |
| --- | --- | --- |
| No lapses | `fit_rl(d)` | `fit_rlddm(d)` |
| Independent lapses | `fit_rl(d, lapse = TRUE)` | `fit_rlddm(d, lapse = TRUE)` |
| Markov switching | `fit_rlhmm(d)` | `fit_rlhmmddm(d)` |

In the probabilistic reward task, the models track two action values for each of two stimuli. In a two-armed bandit with the same two arms on every trial, use a constant stimulus code (all 0 or all 1) and fix `q0 = 0` so both arms start at zero. The worked examples show how to simulate rewards for each arm.

All six models use the Rescorla–Wagner learning rule (Rescorla & Wagner, 1972). After each trial, the value of the chosen action for the current stimulus moves toward the reward received. Learning continues during lapses.

In the independent lapse models, the probability of a lapse is constant across trials. In a hidden Markov model (HMM), it depends on whether the participant was engaged or in a lapse on the previous trial. This distinction follows [Li et al. (2024)](https://doi.org/10.1016/j.jmp.2024.102842).

The choice-only models, including the RL-HMM of [Guo, Zeng and Wang (2025)](https://doi.org/10.1093/biostatistics/kxae033), use a softmax rule to convert learned values into choice probabilities during engagement.

The three drift-diffusion models (DDMs) describe choices and RTs jointly. Evidence accumulates until it reaches one of two response boundaries. During engagement, the drift rate is proportional to the difference between the two learned action values ([Pedersen, Frank and Biele, 2017](https://doi.org/10.3758/s13423-016-1199-y)).

[Bian, Guo and Wang (2025, Sections 2.3–2.4)](https://doi.org/10.1214/25-AOAS2112) show that a centered starting point in RL-HMM-DDM yields the same choice probabilities during engagement as RL-HMM, given the same action values and reward sensitivity `rho = alpha1 * c`. During a lapse, the drift rate is zero and evidence starts midway between the response boundaries. Each action then has probability 0.50, mimicking random guessing.

## Installation

Install the current version from GitHub using R 4.1 or later.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("krisyuanbian/RLHMMDDM")
```

To build the vignette, install [Pandoc](https://pandoc.org/installing.html) if needed. Use `force = TRUE` to rebuild the package even if you already have the current version.

```r
install.packages(c("remotes", "knitr", "rmarkdown"))
remotes::install_github("krisyuanbian/RLHMMDDM",
                        build_vignettes = TRUE, force = TRUE)
vignette("decision-noise", package = "RLHMMDDM")
```

To install a specific [release](https://github.com/krisyuanbian/RLHMMDDM/releases), pass its tag to `install_github()` as the `ref` argument. See the [release notes](NEWS.md) for changes between versions.

### Install from a source archive

To install from `RLHMMDDM_0.2.0.tar.gz`, open R in the folder containing the archive and run the following commands.

```r
install.packages(c("WienR", "digest", "ggplot2"))
install.packages("RLHMMDDM_0.2.0.tar.gz", repos = NULL, type = "source")
```

RLHMMDDM requires WienR 0.3-17 or later. The overview figure and editable plots require ggplot2 3.4.0 or later. Other plots can use base R graphics.

To build the archive with the vignette, install the dependencies above, including `knitr`, `rmarkdown` and Pandoc. Run `R CMD build .` from the repository root in a terminal.

## Fit a switching model

We fit RL-HMM-DDM to 40 simulated participants with 60 trials each. By default, `simulate_rlhmmddm()` generates two groups with different probabilities of switching states. Set `X = NULL` to simulate data without group differences.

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

**Panel A** shows the smoothed probability of engagement on each trial, estimated using participant 1’s full sequence of responses. **Panels B and C** compare observed choices and RTs with predictions based on the current stimulus and earlier trials. All three panels use parameters estimated from the same 40 participants.

To assess whether a lapse state improves the fit, use AIC and BIC to compare RL-HMM-DDM with RL-DDM on the same data.

```r
baseline <- fit_rlddm(d)
if (baseline$converged && fit$converged) {
  compare_models(RL_DDM = baseline, RL_HMM_DDM = fit)
}
```

## Predict choices for new participants

We use RL-HMM-DDM to simulate 80 trials for each of 80 participants. During engagement, evidence starts closer to the boundary for action 1 (`b = 0.80`). When both actions have equal value, the probability of choosing action 1 is 0.80 during engagement and 0.50 during a lapse.

In each of five cross-validation folds, `cv_rl()` fits all six models to 64 participants and predicts choices for the remaining 16, one trial at a time. Each prediction uses the current stimulus and the participant’s earlier stimuli, choices and rewards.

All three DDMs use choices and RTs from the 64 training participants to estimate their parameters. With `history = "joint"`, RL-HMM-DDM also uses **the new participant’s earlier RTs** to estimate how likely they are to be engaged on the next trial.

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

Each row summarizes 6,400 held-out choices. **Accuracy** is the percentage of choices predicted correctly. **Log loss** also reflects the probability assigned to each choice. For example, 0.55 and 0.90 both favor action 1. If the participant chooses action 0, the more confident prediction incurs a larger penalty. Lower log loss indicates better probability forecasts.

| Model | Accuracy | Log loss |
| --- | ---: | ---: |
| RL | 66.03% | 0.6092 |
| RL-lapse | 66.03% | 0.6092 |
| RL-HMM | 66.03% | 0.5965 |
| RL-DDM | 68.69% | 0.5923 |
| RL-lapse-DDM | 68.67% | 0.5898 |
| **RL-HMM-DDM** | **68.66%** | **0.5514** |

In this simulation, RL-HMM-DDM correctly predicted **168 more choices** than RL-HMM (68.66% versus 66.03%). All three DDMs achieved about 68.7% accuracy. RL-HMM-DDM had the lowest log loss (0.5514).

The calibration plot groups trials with similar predicted probabilities and shows how often participants chose action 1 in each group. Check `cv$fits` for convergence warnings. Only models that complete all five folds appear in the summary.

## Predict response times for new participants

Each DDM also predicts the mean RT before the participant responds. The code below converts the mean absolute errors (`rt_mae`) from seconds to milliseconds.

```r
with(subset(cv$summary, !is.na(rt_mae)),
     data.frame(model, MAE_ms = round(1000 * rt_mae)))
plot(cv, "rt")
```

Across the same 6,400 trials, mean absolute RT error was **191 ms** for RL-DDM, **189 ms** for RL-lapse-DDM and **182 ms** for RL-HMM-DDM. The plot compares predicted and observed mean RTs across participants at each trial.

The vignette [*Predicting choices from rewards and response times*](vignettes/decision-noise.Rmd) compares RL-HMM and RL-HMM-DDM with a centered starting point (`b = 0.50`). It also shows how to assess the contribution of earlier RTs by comparing `history = "choice"` and `history = "joint"` on the same folds. If you installed the rendered vignette, you can open it in R.

```r
vignette("decision-noise", package = "RLHMMDDM")
```

## Prepare your data

Use a data frame named `records` with one row per participant per trial. Here `group` predicts transitions between engagement and lapses. Omit `X = group` if you have no transition predictors.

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

All participants must have the same trial indices. If trial numbers restart in each block, renumber them across blocks. The model treats all blocks as one continuous sequence. It requires complete responses and does not handle omissions or censored RTs. Reserve action 0 for an observed response.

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
