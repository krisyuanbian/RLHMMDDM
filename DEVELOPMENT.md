# Validation and replication

[Repository](https://github.com/krisyuanbian/RLHMMDDM) · [Worked examples](https://github.com/krisyuanbian/RLHMMDDM/blob/main/inst/TUTORIALS.md) · [Release notes](https://github.com/krisyuanbian/RLHMMDDM/blob/main/NEWS.md)

## Estimation

If the initial diagonal value is free, the optimizer uses its logarithm. Its derivative on the original scale starts at one on the diagonal and zero elsewhere. For a chosen cell the derivative is multiplied by one minus the learning rate. All other cells retain their derivatives. The gradient uses the pre-response contrast and multiplies by the current initial value to obtain the log-scale score. The fit counts this parameter once. Simulation and posterior scoring accept `coef(fit)` with that estimated value. A separate `q0` argument takes precedence.

The single-state and switching models share the learning recursion, parameter transformations and Wiener density calls. Each state uses one vectorized density evaluation across the full panel per objective evaluation. The Q table updates in chronological order, with each trial processed jointly across participants. The derivative with respect to the learning rate follows that same sequence.

The forward pass normalizes log probabilities at each trial. A reverse recursion produces smoothed probabilities and four expected transition totals per participant. For changing predictors it also keeps four expected counts at each transition and uses the time-specific design rows in the two logistic regressions. The default BFGS updates use Wiener density derivatives and the derivative of the Q recursion. If densities underflow in derivative evaluation, the analytic engine can fall back to differences of the log objective. The numerical option provides a way to compare derivatives.

The final posterior probabilities and likelihood use the same accepted parameter vector. To compare implementations, evaluate the likelihood and smoothed probabilities at the same coefficients.

## Model verification

The tests in [tests](https://github.com/krisyuanbian/RLHMMDDM/tree/main/tests) enumerate hidden-state paths for short panels, compare analytic gradients with numerical differences, and exercise both fixed and estimated initial action values. The bootstrap test compares coefficient estimates with a direct refit of resampled participant histories. The model comparison test checks the additional degree of freedom when estimating the initial value.

## Reproduce the examples

Install [RLHMMDDM](https://github.com/krisyuanbian/RLHMMDDM#installation) and run the following from the [repository root](https://github.com/krisyuanbian/RLHMMDDM).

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

The default limit is 100 EM iterations. Set `RLHMMDDM_MAXIT=300` to allow longer fits. Raising the limit cannot resolve poor identification. Inspect estimates near the boundaries as well as the convergence flag.

The default output folder is `out/`. Choose a new location with `RLHMMDDM_OUT`. Set `RLHMMDDM_SAVE_GAMMA=1` to retain the bootstrap engagement matrices. Each RDS file contains the main fit, simulated truth, resampling indices, successful count, validity mask, bootstrap coefficient matrix, statuses, flags, engine, seed and software versions. Only successful draws have coefficient rows. The optional engagement matrices use resampled order. Inspect every status before using the estimates. The driver saves one RDS file per replicate.
