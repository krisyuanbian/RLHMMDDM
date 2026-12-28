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

On trial 9, the model assigned a 92% probability to action 1 for participant 1, who chose action 0. How did that response change the model's estimate of engagement?

| Information available for trial 9 | Estimated probability of engagement |
| --- | ---: |
| Earlier trials only | 84.7% |
| Through trial 9, including its choice and RT | 1.5% |
| All 60 trials | 0.3% |

Panel A shows the last of these estimates, the **smoothed** probability. Panels B and C predict the choice and RT using the current stimulus and earlier trials. All three panels use parameters estimated from the same 40 participants.

To fit the same data without a lapse state, use `fit_rlddm()`. Both fits use the same choices and RTs, so you can compare their AIC and BIC.

```r
baseline <- fit_rlddm(d)
if (baseline$converged && fit$converged) {
  compare_models(RL_DDM = baseline, RL_HMM_DDM = fit)
}
```

## Predict choices for new participants

Use `cv_rl()` to hold out entire participants. Here we compare three models using only choices, stimuli and rewards.

```r
library(RLHMMDDM)
set.seed(82)
panel <- simulate_rl(40, 50, "RL-HMM")
comparison <- cv_rl(panel, c("RL", "RL-lapse", "RL-HMM"), folds = 4)
comparison$fits
comparison$summary
plot(comparison, "calibration")
```

Across 2,000 held-out choices, all three models achieved 73.75% accuracy. RL-HMM had a slightly lower mean log loss (0.5690) than RL and RL-lapse (both 0.5753). Log loss captures differences in the probabilities assigned to the observed actions, even when accuracy is identical.

Check `comparison$fits` for convergence warnings. Only models that finish every fold receive a pooled score. Lower log loss and Brier scores indicate better probability forecasts. The calibration plot shows how often participants chose action 1 at each predicted probability level.

The drift-diffusion models use RTs to estimate their parameters. By default, all six models predict from the same history of choices and rewards. To see what earlier RTs add, run `cv_rl()` with `"RL-HMM-DDM"` on a panel with RTs. Repeat the call with `history = "joint"` and the same folds. The vignette [*Predicting choices from rewards and response times*](vignettes/decision-noise.Rmd) compares a starting bias toward action 1 with a centered start. It shows when the RL-HMM and RL-HMM-DDM choice rules coincide and how earlier RTs help track engagement. If you installed the rendered vignette, open it in R.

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

Bian, Y., Guo, X., & Wang, Y. (2025). [Joint modeling for learning decision-making dynamics in behavioral experiments](https://doi.org/10.1214/25-AOAS2112). *The Annals of Applied Statistics, 19*(4), 3372–3393.

Guo, X., Zeng, D., & Wang, Y. (2025). [HMM for discovering decision-making dynamics using reinforcement learning experiments](https://doi.org/10.1093/biostatistics/kxae033). *Biostatistics, 26*(1), kxae033.

Li, J.-J., Shi, C., Li, L., & Collins, A. G. E. (2024). [Dynamic noise estimation: A generalized method for modeling noise fluctuations in decision-making](https://doi.org/10.1016/j.jmp.2024.102842). *Journal of Mathematical Psychology, 119*, 102842.

Pedersen, M. L., Frank, M. J., & Biele, G. (2017). [The drift diffusion model as the choice rule in reinforcement learning](https://doi.org/10.3758/s13423-016-1199-y). *Psychonomic Bulletin & Review, 24*(4), 1234–1251.

Rescorla, R. A., & Wagner, A. R. (1972). A theory of Pavlovian conditioning: Variations in the effectiveness of reinforcement and nonreinforcement. In A. H. Black & W. F. Prokasy (Eds.), *Classical conditioning II: Current theory and research* (pp. 64–99). Appleton-Century-Crofts.

Run `citation("RLHMMDDM")` for the methods paper and software citation. RLHMMDDM 0.2.0 is licensed under the [GNU General Public License version 3](LICENSE).
