# Validation and replication

[Overview](README.md) · [Worked examples](inst/TUTORIALS.md) · [Release notes](NEWS.md)

## Parameters of the joint models

In the single-state RL-DDM, the drift rate is `c` times the difference between the current values of actions 1 and 0 for the presented stimulus ([Pedersen, Frank and Biele (2017)](https://doi.org/10.3758/s13423-016-1199-y), equation 5). The same rule applies during engagement in RL-HMM-DDM.

The basic model in that paper initializes both action values at zero. In this package, the action-value table starts with `q0` on the diagonal and zero elsewhere. Use `fit_rlddm(d, q0 = 0)` for equal initial values. The default is `q0 = 2`. After the response, only the chosen cell moves toward the observed reward, with learning rate `beta`. Learning continues after a lapse. The model conditions on the observed stimulus and reward history.

| Parameter | Interpretation |
|---|---|
| `alpha1`, `b` | Engaged boundary separation and relative starting point |
| `c`, `beta` | Drift multiplier and learning rate |
| `tau` | Shared nondecision time in seconds, strictly below the minimum RT |
| `alpha0` | Lapse boundary separation, with zero drift and midpoint start |
| `pi1` | Probability of engagement at the first trial |
| `zeta00`, `zeta01` | Intercept and slope for log odds of engagement after a lapse |
| `zeta10`, `zeta11` | Intercept and slope for log odds of remaining engaged |

With no predictors or one constant column, the coefficient vector retains two zero slopes for compatibility. With multiple predictors, column `k` uses coefficients `zeta0k` and `zeta1k`. Use `transition_coef()` for an annotated table. The single-state fit estimates `alpha1`, `b`, `c`, `beta` and `tau`, plus `q0` if requested. The model pools participants and estimates a common set of parameters. Participant predictors can affect transitions. The model has no participant-specific random effects.

## Compatibility with earlier analyses

- `RLHMMDDM::RL_DDM()` accepts the original RLDDM arguments and returns `alpha`, `b`, `c`, `tau` and `beta`. The legacy name `alpha0` means the initial value of the single boundary separation. The corresponding fitted coefficient under `fit_rlddm()` is `alpha1`.
- `RLHMMDDM::EM_RL_HMM_DDM()` accepts the two-state script arguments and returns the eleven estimates and `gamma`. The second slice `gamma[, , 2]` gives engagement probabilities recomputed at the final estimates. Its default thread count is one.
- Both compatibility calls use numerical differences. For convergence details and analytic gradients use `fit_rlddm()` or `fit_rlhmmddm()`. Explicit namespace prefixes avoid conflicts if RLDDM is also attached.

For the normal intervals in the paper, use `bootstrap_rlhmmddm()` with `interval = "normal"`. The default is a percentile interval. Set `start = "fitted"` for a refit from the original estimates or `start = "original"` for a refit from the original starting values. The default uses the fitter's usual starting values.

## Estimation

If the initial diagonal value is free, the optimizer uses its logarithm. Its derivative on the original scale starts at one on the diagonal and zero elsewhere. For a chosen cell the derivative is multiplied by one minus the learning rate. All other cells retain their derivatives. The gradient uses the pre-response contrast and multiplies by the current initial value to obtain the log-scale score. The fit counts this parameter once. Simulation and posterior scoring accept `coef(fit)` with that estimated value. A separate `q0` argument takes precedence.

The joint models share the Rescorla–Wagner update (Rescorla & Wagner, 1972), parameter transformations and Wiener density calls. Each state uses one vectorized density evaluation across the full panel per objective evaluation. The Q table updates in chronological order, with each trial processed jointly across participants. The derivative with respect to the learning rate follows that same sequence.

The forward pass normalizes log probabilities at each trial. A reverse recursion produces smoothed probabilities and four expected transition totals per participant. For changing predictors it also keeps four expected counts at each transition and uses the time-specific design rows in the two logistic regressions. The default BFGS updates use Wiener density derivatives and the derivative of the Q recursion. If densities underflow in derivative evaluation, the analytic engine can fall back to differences of the log objective. The numerical option provides a way to compare derivatives.

The final posterior probabilities and likelihood use the same accepted parameter vector. To compare implementations, evaluate the likelihood and smoothed probabilities at the same coefficients.

## Model verification

The tests in [tests](tests) enumerate hidden-state paths for short panels, compare analytic gradients with numerical differences, and exercise both fixed and estimated initial action values. The bootstrap test compares coefficient estimates with a direct refit of resampled participant histories. The model comparison test checks the additional degree of freedom when estimating the initial value.

## Reproduce the examples

Install [RLHMMDDM](README.md#installation) and run the following from the source directory.

```sh
Rscript replication/quickstart.R
Rscript replication/overview.R
Rscript replication/q0-recovery.R 10 60 80
```

The second script writes simulated figures to `out/`. The last script uses multiple generating values of `q0`, a fixed fitting start of 2 and free initial-value estimation. It prints convergence, bias and root mean squared error. Increase the number of replicates before drawing conclusions.

## Comparing implementations

For a direct comparison, provide the original trusted functions in a separate folder. The benchmark loads `help_funcs.R`, `simulation_funcs.R` (also accepts `simulation_funcs(5).R`) and `RL_HMM_DDM_algo.R`. Their dependencies include Matrix and WienR. The optional second path should contain the original RLDDM package's R directory. The benchmark does not run the original simulation driver.

```sh
Rscript benchmarks/compare.R /path/to/paper_scripts /path/to/RLDDM
Rscript benchmarks/repeat.R /path/to/paper_scripts
```

## Case I and participant bootstrap

The driver preserves the simulation seed 1234 plus the replicate ID and the original bootstrap seed formula. One process handles one replicate. The default is one WienR thread, numerical gradients and 50 participant bootstrap resamples. To run a single replicate without resampling, use

```sh
Rscript replication/case1.R 0
```

To run replicate 2 with analytic derivatives and 50 resamples, use

```sh
SLURM_ARRAY_TASK_ID=2 RLHMMDDM_ENGINE=analytic Rscript replication/case1.R 50
```

The Case I replication script keeps its original limit of 100 EM iterations. The package fitter defaults to 2,000. Set `RLHMMDDM_MAXIT=2000` to give the replication script the same limit. Raising the limit cannot resolve poor identification. Inspect estimates near the boundaries as well as the convergence flag.

The default output folder is `out/`. Choose a new location with `RLHMMDDM_OUT`. Set `RLHMMDDM_SAVE_GAMMA=1` to retain the bootstrap engagement matrices. Each RDS file contains the main fit, simulated truth, resampling indices, successful count, validity mask, bootstrap coefficient matrix, statuses, flags, engine, seed and software versions. Only successful draws have coefficient rows. The optional engagement matrices use resampled order. Inspect every status before using the estimates. The driver saves one RDS file per replicate.

## Numerical and bootstrap checks

Run these checks from the repository root after installation.

```sh
Rscript tests/numerics.R
Rscript tests/metrics.R
Rscript benchmarks/bootstrap-parity.R
```

The numerical tests compare the densities at both response boundaries against the image
and spectral series, differentiate the fitted objective by finite
differences, and stress the smoother with extreme emission log odds.
The test case with decision time 1.0105, boundary separation 2.9369,
drift 5.6608 and starting fraction 0.86398 now gives a lower-boundary
log density of -33.8817. In the persistent-state panel with 40 participants
and 200 trials, all 8,000 smoothed probabilities were in range. Compute
engagement from the returned log odds, which remain finite even when a
displayed probability rounds to one.

The bootstrap comparison runs outside the package tests so a second
worker is optional for users installing the package. It checks seeded
draws, estimates, intervals, state summaries and the caller's random state.

## Predictive diagnostics in 0.2.0

Run these commands from the repository root with the package installed.
Use new output directories. The calibration plot requires ggplot2.

```sh
Rscript benchmarks/predictive.R comparison.rds
Rscript benchmarks/calibration.R comparison.rds Choice-calibration.png
Rscript benchmarks/compare-bias.R 2 bias-results
```

We simulate 80 participants with 80 trials each under two engaged starting
fractions, 0.50 and 0.80. Both runs use the same stimuli and five participant
folds. Lapses have zero drift and a centered start. The DDM models use RTs
for estimation. At prediction time only RL-HMM-DDM can also use previous
RTs to update engagement. Each cell below averages 6,400 forecasts of
choice for the example seed 20261228.

| Model | Earlier RTs at prediction | Choice log loss, b = 0.50 | Choice log loss, b = 0.80 |
| --- | --- | ---: | ---: |
| RL | No | 0.5883 | 0.6092 |
| RL-lapse | No | 0.5840 | 0.6092 |
| RL-HMM | No | 0.5547 | 0.5965 |
| RL-DDM | No | 0.5896 | 0.5923 |
| RL-lapse-DDM | No | 0.5842 | 0.5898 |
| RL-HMM-DDM | No | 0.5544 | 0.5687 |
| RL-HMM-DDM | Yes | 0.5361 | 0.5514 |

For a centered start, the engaged choice rule matches the softmax rule
when `rho = alpha1 * c` ([Bian, Guo and Wang, 2025, Sections 2.3–2.4](https://doi.org/10.1214/25-AOAS2112)).
With matched learning and switching parameters and the same history
excluding RTs, both models give the same choice probabilities.
Fitting the models separately can give slightly different results.

The script `compare-bias.R` uses one split into 64 training participants
and 16 test participants for each dataset. It includes the example seed
in the trial and panel files. Only the 20 additional seeds per setting
contribute to the summaries. The script saves RT forecasts in seconds,
reports errors in milliseconds and compares the same joint fit with and
without earlier test RTs. The column `difference` gives joint minus
choice-only performance. The column `mae_reduction_ms` gives the decrease
in mean absolute RT error from using the joint model instead of the row
model. A positive value favors the joint model. Each Monte Carlo standard
error uses the 20 paired differences.

For smaller checks, `check-folds.R` fits the two switching models using the
same five folds as the full comparison. The script `sensitivity.R` evaluates
choice and pre-response engagement forecasts on the additional seeds.
For state classification, Equation (7) of Bian, Guo and Wang (2025)
uses a smoothed engagement probability of at least 0.50. A choice or RT
forecast uses information available before that response.

### Initial engagement and decision noise

The choice-only RL-HMM follows [Guo, Zeng and Wang (2025)](https://doi.org/10.1093/biostatistics/kxae033).
The joint model of [Bian, Guo and Wang (2025)](https://doi.org/10.1214/25-AOAS2112)
uses a drift-diffusion model for the choice and response time in each state.

For the choice policy, [Li et al. (2024)](https://doi.org/10.1016/j.jmp.2024.102842)
set the initial probability of engagement equal to the engaged-to-engaged
transition probability. Use `initial_state = "stay"` without transition
predictors to fit this specification. We offer the same constraint for
the joint choice and RT likelihood. With predictors, use the default
`initial_state = "estimate"`. See Section 4 of the installed
`TUTORIALS.md` for a worked example.

The constrained choice score adds the first-trial engagement residual
to the score for `zeta10`. For the joint model, the EM step adds expected
first-trial engagement and lapse masses to the two destination counts
for the engaged row. The reported transition totals still count only
the observed trial boundaries. Both fits retain `pi1` as a derived
coefficient, including in bootstrap samples. They exclude it from the
number of free parameters.

### Local validation

The source package passed all 23 test scripts, examples and vignette checks with R 4.6.0,
WienR 0.3-17 and ggplot2 4.0.3 on Apple Silicon. The command was
`R CMD check --as-cran --no-manual` with incoming and system clock checks
disabled. The GitHub Actions workflow `RLHMMDDM package checks` runs
online checks on Linux and Windows and builds the PDF manual on Linux.
Check the workflow results for the commit you plan to release.

- `tests/static-dynamic.R` independently reproduces the forward filter
  and verifies that matching transition rows recover static lapse forecasts.
- `tests/stay-choice.R` checks the constrained analytic gradient against
  finite differences and verifies refitting in cross-validation and bootstrap samples.
- `tests/stay-joint.R` enumerates the hidden paths to check the shared
  probability update in both derivative engines.
- `tests/cv.R` reproduces one fold from a separate fit on training participants.
- `tests/plots.R` checks that both wide and narrow panels contain the
  entire legend below the data, in either panel order. Adding a layer
  leaves the active panel unchanged.
- `tests/predictive.R` changes current and future responses and verifies
  that predictions through the current trial stay unchanged for fixed fits.
  It tests all six models under both histories.
- In a seeded regression check, both original joint models reproduced
  the 0.1.1 candidate's coefficients, log likelihoods, engagement estimates
  and predictions exactly. Five bootstrap resamples for each new model
  gave identical estimates with one or two workers.
- The six-model benchmark reproduced all displayed scores after the
  optimizer changes. The largest absolute difference in mean choice log
  loss was below 0.000000014. Four constrained bootstrap draws per
  switching model matched across one and two workers.

### Regression checks for rare lapses and fast responses

These checks use simulated binary reward tasks with 30 participants.
They assess numerical behavior on the specified panels. They do not
establish that a rarely visited state is well identified.

| Simulation | Seeds and design | Result |
| --- | --- | --- |
| RL-HMM on RL data | Seeds 1001 through 1060, 60 trials, both initial-state options | 120 of 120 fits converged |
| Choice-only comparison | Seeds 1001 through 1024, 60 trials, five folds | All three models completed all 24 comparisons |
| RL-HMM-DDM on RL-DDM data | Seeds 5001 through 5012, 50 trials, five folds | 60 of 60 folds converged |
| RL-HMM-DDM on RL-DDM data with a transition predictor | Seed 530006, 50 trials, five folds | All five folds converged, up from three. Mean choice log loss was 0.11294 across 1,500 predictions |
| Rare lapses | Seeds 8001 through 8004, 60 trials, 60 bootstrap draws per panel using seed 1 | 240 usable draws, up from 231 |
| One fast RT | Seeds 4001 through 4009, 40 trials, one observed RT set to 0.06 seconds | All nine five-fold runs completed and flagged the original participant and trial |

To reproduce the transition predictor check, use the same fold assignment
for every fit. Inspect the flags even when all folds converge.

```r
library(RLHMMDDM)
set.seed(530006)
panel <- simulate_rl(30, 50, "RL-DDM")
panel$X <- rnorm(30)
result <- cv_rl(panel, "RL-HMM-DDM", folds = rep_len(1:5, 30))
stopifnot(all(result$fits$status == "converged"), nrow(result$predictions) == 1500L)
result$fits
result$summary
```

We also compared the 1% and 2% occupancy cutoffs with the same limit of
2,000 iterations. In 16 simulated panels with 1% to 2% realized lapses,
the 2% rule stopped six fits earlier. The largest absolute difference in
log likelihood was below 0.000155. On 12 new participants per panel, the
largest absolute difference in mean choice log loss was below 0.000012
across both history settings. With seed 1062, both fits reached the
iteration limit at 2.06% estimated lapse occupancy. That fit remains
flagged as incomplete.

To generate these panels, reset the seed for each training set, then
simulate the test set without resetting it.

```r
seeds <- c(1041, 1043, 1044, 1045, 1050, 1052, 1053, 1054,
           1057, 1058, 1059, 1062, 1063, 1064, 1066, 1068)
rare_panel <- function(n) {
  simulate_rl(n, 50, "RL-HMM-DDM", X = rnorm(n),
              parameters = c(pi1 = .985, zeta00 = qlogis(.5), zeta01 = .2,
                             zeta10 = qlogis(.9925), zeta11 = .35))
}
set.seed(seeds[1])
train <- rare_panel(30)
test <- rare_panel(12)
```

For the rare-lapse panels use `simulate_rl(30, 60, "RL-HMM", c(rho = 2,
pi1 = .97, zeta00 = 0, zeta10 = 3.5))` after setting each seed.
On seed 8002 the bootstrap standard error of `zeta10` rose from 0.61
to 1.49 when all 60 draws were retained. This transition logit can be
unstable near a boundary. Examine the flags, occupancy, transition
probabilities and bootstrap distribution before interpreting its interval.

For fast-response panels use `simulate_rl(30, 40, "RL-HMM-DDM")`, draw
the participant with `sample(30, 1)` and trial with `sample(2:39, 1)`,
then replace that RT. Use `history = "joint"`. The filter uses the
observed choice alone for the affected update. Strict likelihood and
direct prediction support checks are unchanged.

The following scripts run against an installed copy from the source
directory. They cover optimizer stopping rules, validation failures,
participant indices, data identity and worker parity.

```sh
Rscript tests/choice-edge.R
Rscript tests/joint-edge.R
Rscript tests/cv-failures.R
Rscript tests/fast-rt.R
Rscript tests/panel-identity.R
Rscript tests/parallel.R
```

The data identity test deliberately submits equal-sized panels with
different records. The expected behavior is a rejection from
`compare_models()`, `AIC()` and `BIC()`. Older fits without a panel
fingerprint need refitting for multi-model comparison.
