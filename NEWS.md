# RLHMMDDM 0.2.0

## Models

- Fit reinforcement learning models to choices alone with `fit_rl()`
  and `fit_rlhmm()`. Response times are optional for these models.
- Add independent lapses to `fit_rl()` or `fit_rlddm()` with `lapse = TRUE`.
  Compare these models with Markov switching to study whether lapses persist.
- Set `initial_state = "stay"` in a switching model without transition
  predictors to equate initial engagement with the probability of staying
  engaged. The default estimates both probabilities separately.

## Prediction and simulation

- Use `cv_rl()` to compare models on the same held-out participants.
  Check calibration, choice probabilities, stimulus matching and mean
  response times. The `decision-noise` vignette shows what earlier response
  times can add to a forecast.
- If a fold fails, `cv_rl()` keeps the successful folds for inspection and
  reports pooled scores only for models that completed every fold.
- When a response time is too short for the fitted drift-diffusion model,
  predictive diagnostics flag the trial and use the choice alone to update
  the state. The recorded time still contributes to prediction errors.
- Simulate and bootstrap all six models. Use `replicate_rl()` to check
  whether simulated tasks reproduce patterns in the observed data.

## Fitting and graphics

- Allow up to 2,000 EM iterations for RL-HMM-DDM. Flag states with less
  than 2% mean occupancy and check for stable estimates across three
  consecutive updates before applying the alternative stopping rule.
- Report participant log likelihoods for all six models. Check that fits
  use the same outcomes and records before comparing AIC or BIC.
- Treat a single constant transition predictor as an intercept-only design.
- Draw legends below the data and fit them to the width of each panel.
  An overlay requested with `par(new = TRUE)` applies to one plot.

# RLHMMDDM 0.1.1

- Normalize smoothed probabilities on the log scale. Return log odds
  directly to preserve finite engagement scores near the boundaries.
- Improve Wiener log densities and their derivatives in the tails.
- Limit response-time support checks to predictions that need those
  responses and identify the affected participant and trial.
- Add `rlhmm_metrics()` for response-time conditional choices,
  engagement scores and mean response times by state.
- Allow participant bootstrap draws to run on local workers and start
  from the fitted or original coefficients. Add normal intervals alongside
  the default percentile intervals.
- The legacy `RL_DDM()` interface uses one thread by default. An explicit
  `cores` argument still controls parallel computation.
- Clarify how estimating the initial value changes the parameter count.
- Exercise participant resampling in a short, executable help example.

# RLHMMDDM 0.1.0

First public release.

- Fit RL-DDM and RL-HMM-DDM models to binary choices and response times.
- Model switches between engagement and lapses with participant-level or trial-varying predictors.
- Fix the initial diagonal action value at 2 by default, supply a different value, or estimate a positive value with `estimate_q0 = TRUE`.
- Estimate engagement probabilities, predict behavior and reconstruct action values before each response.
- Compare converged fits using AIC and BIC, and quantify uncertainty by resampling participants.
- Explore the worked examples in `TUTORIALS.md` with simulated data.
