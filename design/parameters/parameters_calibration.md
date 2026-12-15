# Parameter Calibration Function Reference

## 1. Function Descriptions

This directory implements the two calibration steps in Algorithm 1 of the research plan. The caller supplies all calibration scenarios, clinical boundaries, utility weights, search settings, error-rate targets, simulation counts, and borrowing-model controls. The functions assign no numerical values to these settings. `monitoring_calibration.R` simulates two-stage efficacy and toxicity monitoring only; `comprison_calibration.R` simulates the complete two-stage trial, including dose comparison.

### 1.1 `monitoring_thresholds()`

```r
monitoring_thresholds(n, n1, eta, gamma)
```

For cumulative sample size per dose `n`, first-stage sample size per dose `n1`, and monitoring parameters, the thresholds are

$$
c_{T1}=c_{E1}=1-\eta(n_1/n)^\gamma,\qquad
c_{T2}=c_{E2}=1-\eta,\qquad n_2=n-n_1.
$$

**Return:** A one-row data frame with `n`, `n1`, `n2`, `eta`, `gamma`, and the four monitoring thresholds.

### 1.2 `monitoring_calibration()`: Step 1

```r
monitoring_calibration(
  scenarios, hypotheses, trial_args, nsim,
  alpha_M_target, power_M_target, null_en_objective,
  n_start, n_max, n1_candidates, power_tolerance,
  eta_grid, gamma_grid, seed
)
```

| Argument | Meaning |
|---|---|
| `scenarios` | Named list. Each scenario supplies `p_T`, `p_E`, and the shared efficacy-toxicity odds ratio `psi`, aligned with the original dose order. |
| `hypotheses` | Data frame with `scenario` and `hypothesis` columns. The labels are `H0M` and `H1M`; both sets must be represented. |
| `trial_args` | Common inputs including `dose`, `dose_values`, `p_T_star`, `p_E_star`, and `borrowing_args`. The screening cutoffs correspond to the clinical null boundaries. |
| `nsim` | Monte Carlo replications per scenario and grid point. |
| `alpha_M_target`, `power_M_target` | Upper bound on monitoring type I error and lower bound on monitoring power. |
| `null_en_objective` | Function receiving the `H0M` scenario summary table and returning one expected-enrollment objective. The caller specifies aggregation across scenarios. |
| `n_start`, `n_max` | Starting and maximum cumulative sample sizes per dose; consecutive candidate values increase by one. |
| `n1_candidates` | Function of the current `n` returning first-stage sample-size candidates. Each must be positive and smaller than `n`. |
| `power_tolerance` | Allowed difference between an `n1`-specific optimum and the largest monitoring power at the current `n`. |
| `eta_grid`, `gamma_grid` | Explicit vectors of candidate monitoring parameters. |
| `seed` | Explicit master seed; `NULL` uses the current random-number stream. |

Each replication enrolls `n1` patients at every original dose. `.trial_update()` performs first-stage monitoring. Each dose that passes enters the second stage, enrolls another `n2` patients, and undergoes the second monitoring analysis. Step 1 performs no utility comparison. A sole surviving first-stage dose still enters the second stage. Let $A\ne\varnothing$ mean that at least one dose survives the second analysis, and let $K$ be the number entering the second stage. Over the prespecified finite scenario sets, the function estimates

$$
\widehat\alpha_M=\max_{s\in H_0^M}\widehat P_s(A\ne\varnothing),\qquad
\widehat{power}_M=\min_{s\in H_1^M}\widehat P_s(A\ne\varnothing).
$$

Total enrollment in one replication is $N=Jn_1+(n-n_1)K$, where $J$ is the number of original doses. `null_en_objective` specifies how mean enrollment is combined across `H0M` scenarios.

At each `n`, the function retains grid points meeting the type I error constraint. For each feasible `n1`, it selects the `(eta, gamma)` pair with greatest monitoring power. Among `n1` candidates within `power_tolerance` of the largest power, it selects the one minimizing `null_en_objective`. If the selected candidate misses the power target, the search continues at the next `n`, up to `n_max`. Ties follow input grid order.

**Return:** `status`, `message`, and `selected`; all evaluated `candidates`; per-scenario `scenario_results`; and selected points by `n1` and `n` in `by_n1` and `by_n`. Per-scenario results include survival probability, mean `K`, mean total enrollment, and Monte Carlo standard errors. `seeds`, inputs, targets, and `calibration_settings` record the search. On failure, `selected=NULL`.

### 1.3 `comprison_calibration()`: Step 2

```r
comprison_calibration(
  monitoring, scenarios, hypotheses, nsim,
  alpha_target, beta_target, alpha_0_target, p_target,
  delta_0, delta_1, alternative_en_objective,
  trial_args, n_max, lambda_L_grid, lambda_grid, seed
)
```

`monitoring` must be a successful Step 1 result. `trial_args` explicitly supplies the common clinical inputs, `delta`, utility weights named `p1` through `p4`, and `borrowing_args`. The function inserts the selected Step 1 values of `n1`, `n2`, and the four monitoring thresholds, and uses the two-stage design. `delta_0` and `delta_1` are the utility-gap boundaries used to classify hypothesis scenarios before calibration. They must satisfy `delta_0 < delta < delta_1` and `delta > 0`. The function does not derive or reclassify hypothesis memberships from true probabilities.

Each row of `hypotheses` specifies one `(scenario, k, hypothesis)` membership. Boundary `k` follows the **original dose order** and ranges from `0` through `J-1`; `hypothesis` is `H0` or `H1`. Both classes must be represented at every boundary. Boundary `k=0` separates no recommendation from any recommendation. A scenario may belong to multiple boundary sets. `lambda_L_grid` and `lambda_grid` contain the first-stage lower and final comparison thresholds. The first-stage upper threshold is $\lambda_H=1-\lambda_L$. `nsim`, `seed`, and `n_max` must be supplied explicitly; `n_max` must match Step 1.

At each grid point, the function repeatedly calls `single_trial()` under every scenario. Let $D$ be the original index of the recommended dose, with $D=0$ for no recommendation. For each original boundary it estimates $q_k=P(D>k)$, then calculates

$$
\alpha_k=\max_{s\in H_k^0}q_k(s),\qquad
\beta_k=\max_{s\in H_k^1}\{1-q_k(s)\}.
$$

Overall $\alpha$ and $\beta$ are maxima over boundaries with $k\ge1$. The no-acceptable-dose error rate $\alpha_0$ has a separate constraint; $\beta_0$ is reported separately. A grid point must meet `alpha_target`, `beta_target`, `alpha_0_target`, and $\alpha+\beta\le1-p_{target}$. Among feasible points, `alternative_en_objective` receives all `H1` membership rows with their mean total enrollment and returns one value to minimize. A scenario belonging to several alternative sets appears once per membership. The caller determines aggregation across scenarios and boundaries.

**Return:** `status`, `message`, `selected`, parameter vector `xi`, `candidates`, `scenario_results`, `boundary_results`, seeds, and inputs. `candidates` records each constraint decision and feasibility. `scenario_results` includes scenario-specific $q_k$, error probabilities, mean total enrollment, and Monte Carlo standard errors. If no point is feasible below `n_max`, the result has `status="restart_monitoring"` and `next_n=n+1`. At the limit, it returns a failure status.

### 1.4 `parameters_calibration()`: Coordinating Both Steps

```r
parameters_calibration(monitoring_args, comparison_args, n_max)
```

`monitoring_args` and `comparison_args` are named argument lists for the functions above. Omit `n_max` from the former and `monitoring` and `n_max` from the latter; the coordinator supplies them. All scenarios, hypothesis memberships, and remaining inputs must still be provided explicitly. If Step 2 has no feasible point, the coordinator reruns Step 1 from `next_n`, then repeats Step 2. It stops on success or at the sample-size limit.

**Return:** Final `status`, `message`, `selected`, `xi`, and per-attempt `history`. On success, `selected` contains $(n,n_1,\eta,\gamma,\lambda_L,\lambda)$ together with `n2`, the four monitoring thresholds, and `lambda_H`. `history` preserves both steps in every attempt.

## 2. Function Call Relationships

```mermaid
flowchart TD
    A[parameters_calibration] --> B[monitoring_calibration]
    A --> C[comprison_calibration]
    B --> D[monitoring_thresholds]
    B --> E[Patient outcome simulation]
    B --> F[.trial_update: monitoring at both stages]
    C --> G[single_trial: complete two-stage trial]
    G --> H[stage1_behaviour]
    G --> I[stage2_behaviour]
    H --> J[Dose comparison]
    I --> J
```

Load dependencies in order from the project root:

```r
source("data/patients_simulation.R")
source("design/borrowing/dose_borrowing.R")
source("design/borrowing/posterior_estimation.R")
source("design/borrowing/empirical_bayes.R")
source("design/comprison/dose_comprison.R")
source("design/trial/stage_behaviour.R")
source("design/trial/single_trial.R")
source("design/parameters/monitoring_calibration.R")
source("design/parameters/comprison_calibration.R")
```

Sourcing these files only defines functions. Calling a calibration function simulates patient outcomes, estimates the between-dose borrowing model, and samples from the posterior. Both steps repeat these operations for every grid point and scenario. Computational cost depends on the supplied grids, replication counts, and posterior-sampling settings. A failed replication raises an error; it is not counted as no recommendation.

