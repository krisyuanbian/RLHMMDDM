# RLHMMDDM 0.1.0

First public release.

- Fit RL-DDM and RL-HMM-DDM models to binary choices and response times.
- Model switches between engagement and lapses with participant-level or trial-varying predictors.
- Fix the initial diagonal action value at 2 by default, supply a different value, or estimate a positive value with `estimate_q0 = TRUE`.
- Estimate engagement probabilities, predict behavior and reconstruct action values before each response.
- Compare converged fits using AIC and BIC, and quantify uncertainty by resampling participants.
- Explore the [worked examples](https://github.com/krisyuanbian/RLHMMDDM/blob/main/inst/TUTORIALS.md) with simulated data.
