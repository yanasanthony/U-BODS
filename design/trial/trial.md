# Trial Workflow Function Reference

## 1. Function Descriptions

### 1.1 `.trial_update()` and `.trial_comparison_fit()`

File: `stage_behaviour.R`. Both are internal helpers.

```r
.trial_update(patients, prob, candidate_doses, dose_values,
  borrowing_args, p_T_star, p_E_star, c_T, c_E)
.trial_comparison_fit(fit, doses)
```

`.trial_update()` summarizes cumulative patient data, fits `dose_borrowing()` to **all original doses**, and screens the current candidate doses for toxicity and insufficient efficacy. `borrowing_args` is a named list of arguments for `dose_borrowing()` and must include `s`, `tau_init`, and `tau_bounds`; the helper supplies `counts` and `dose_values` separately.

**Return:** `counts` and `fit` for all original doses; `posterior_summary` with dose-level posterior means of `p_T` and `p_E`; `borrowing_scales` with `tau_E` and `tau_T`; `screening` with `eligible`, posterior toxicity and inefficacy probabilities, `excluded_T`, `excluded_E`, and `acceptable`; and `acceptable_doses`. A dose outside the candidate set still has posterior exclusion probabilities but has `acceptable=FALSE`.

`.trial_comparison_fit()` extracts posterior probability matrices and identifiers for the specified acceptable doses, preserving their original order. It does not refit the borrowing model.

### 1.2 `stage1_behaviour()`

```r
stage1_behaviour(patients, prob, dose_values, borrowing_args,
  p_T_star, p_E_star, c_T1, c_E1, delta, lambda_L, lambda_U,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40))
```

**Purpose:** Conduct the interim analysis in a two-stage trial. `patients` contains all first-stage patient records; `prob` is the full-dose table from `calculate_outcome_probabilities()`. `delta` is the normalized utility tolerance; `lambda_L < lambda_U` defines the consider region. `utility` is named `p1` through `p4` on the 0–100 scale. `c_T1` and `c_E1` are first-stage posterior exclusion thresholds.

The function screens doses first. If more than one passes, `dose_comprison_with_consider_region()` determines `retained_doses`. Doses judged insufficient at the lower end or unnecessary at the upper end stop enrolling. No comparison is made if zero or one dose passes screening. `stop=TRUE` if zero or one dose remains; otherwise `stop=FALSE`.

**Return:** The fields from `.trial_update()`, plus `comparison`, `retained_doses`, `stop`, `reason`, and `recommended_dose`. `comparison` is present only when multiple doses pass screening. Possible reasons are `no_acceptable_dose`, `one_acceptable_dose`, `one_dose_after_comparison`, and `continue`. No recommendation is coded as `0`.

### 1.3 `stage2_behaviour()`

```r
stage2_behaviour(patients, prob, candidate_doses, dose_values,
  borrowing_args, p_T_star, p_E_star, c_T2, c_E2, delta, lambda,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40))
```

**Purpose:** Conduct the final analysis in a two-stage trial, or the sole decision analysis in a single-stage trial. `candidate_doses` contains the interim retained doses for a two-stage trial or all original doses for a single-stage trial. `patients` includes all accumulated records, including those at doses that stopped enrolling. The function screens candidates with `c_T2` and `c_E2`. If multiple doses pass, it calls `dose_comprision_without_consider_region()` with threshold `lambda`. It recommends `0` if none passes and directly recommends the only dose if one passes.

**Return:** The posterior and screening fields above, plus `comparison`, `retained_doses`, `stop=TRUE`, `reason`, and `recommended_dose`. Here `retained_doses` is the set passing final screening; `reason` is `no_acceptable_dose` or `final_recommendation`.

### 1.4 `single_trial()`

File: `single_trial.R`.

```r
single_trial(p_T, p_E, psi, dose, dose_values, scenario, n1, n2,
  p_T_star, p_E_star, c_T2, c_E2, delta, lambda, borrowing_args,
  design = "two_stage", c_T1 = NULL, c_E1 = NULL,
  lambda_L = NULL, lambda_U = NULL,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40),
  seed = NULL, keep_fits = FALSE)
```

| Argument | Description |
|---|---|
| `p_T`, `p_E`, `psi` | True marginal toxicity and efficacy probabilities and the shared efficacy-toxicity odds ratio for one scenario; vectors follow `dose` order |
| `dose`, `dose_values`, `scenario` | Original dose identifiers, actual dose values, and scenario label |
| `n1`, `n2` | First-stage patients per dose and additional second-stage patients per retained dose |
| `p_T_star`, `p_E_star`, `c_T2`, `c_E2` | Clinical boundaries and final posterior exclusion thresholds |
| `delta`, `lambda`, `utility` | Utility tolerance, final comparison threshold, and four joint-outcome utilities |
| `borrowing_args` | Named arguments for `dose_borrowing()`, excluding `counts` and `dose_values` |
| `design` | `"two_stage"` or `"single_stage"` |
| `c_T1`, `c_E1`, `lambda_L`, `lambda_U` | Interim screening and comparison thresholds required for a two-stage trial |
| `seed`, `keep_fits` | Trial random seed; whether to retain complete BDLM fits in stage results |

A two-stage trial enrolls `n1` patients at every original dose and conducts an interim analysis. If the trial continues, it enrolls `n2` additional patients at each retained dose and conducts a final analysis. A single-stage trial enrolls `n1+n2` patients at every original dose and calls `stage2_behaviour()` directly, without an interim analysis or consider region. Enrollment is generated at fixed per-dose counts; the code does not implement sequential patient-level randomization.

**Return:** `recommended_dose`, `recommended_index` in original dose order (`0` for no recommendation), `enrollment`, `total_n`, `stage2_doses`, `early_stop`, `stop_reason`, `patients`, `counts`, `prob`, `stages`, scenario, design, and seed. `stages$interim` exists only for two-stage trials; `stages$final` exists only when a final analysis occurred. By default, `keep_fits=FALSE` removes the complete `fit` and comparison `utility_draws` from stage results, but retains posterior means, borrowing scales, screening, and boundary summaries. Explicit MCMC seeds in `borrowing_args` are not overridden by `single_trial(seed=...)`.

### 1.5 `multi_trial()` and `.trial_metric_summary()`

File: `multi_trial.R`.

```r
multi_trial(nsim, trial_args, seed = NULL, keep_trials = FALSE,
  keep_fits = FALSE, delta_0 = NULL, delta_1 = NULL)
```

`trial_args` is a named list of arguments to `single_trial()`, excluding `seed` and `keep_fits`; `nsim` is the number of repetitions. The function generates distinct trial seeds and calls `single_trial()` for each repetition. `keep_trials=TRUE` retains complete single-trial results; complete posterior fits are retained only if `keep_fits=TRUE` as well. `delta_0` and `delta_1` are calibration utility margins for boundary null and alternative hypotheses, distinct from the decision tolerance `trial_args$delta`.

For simulation truth, the truly acceptable set $A_*$ contains doses satisfying $p_{Tj}<p_T^*$ and $p_{Ej}>p_E^*$. True utility is $U_j=\sum_{z=1}^4u_zp_{zj}/100$. If $A_*$ is nonempty, the true OBD is the lowest dose in $A_*$ with $U_j\ge\max_{l\in A_*}U_l-\delta$; otherwise it is `0`. This is the project's convention for single-scenario summaries.

| Return element | Contents and statistical definition |
|---|---|
| `truth` | True OBD and original index; true toxicity, efficacy, utility, and acceptability by dose |
| `selection` | Recommendation counts, probabilities, and binomial Monte Carlo standard errors for `0` and every dose |
| `selection_performance` | Means of `correct_selection`, `above_obd`, `below_obd`, and `no_recommendation`; with no true OBD, higher/lower errors are `NA` and correct selection means recommending `0` |
| `enrollment_summary`, `overall` | Mean and SD of enrollment by dose, mean total sample size, early-stop probability, and Monte Carlo standard errors |
| `allocation` | Mean across trials of the within-trial proportions enrolled at the true OBD and above it; `NA` when no true OBD exists |
| `interim_performance` | `early_single_selection`: probability of stopping after selecting one dose at interim; `early_correct_selection`: probability that dose is the true OBD |
| `interim_elimination` | `lower_removed` and `upper_removed`: mean numbers of doses below and above the true OBD that passed interim screening but were removed by comparison; screening exclusions are not counted. `stage2_retained_n`: mean number entering stage 2, with zero for early stops |
| `stage2_entry` | Probability that each original dose enters stage 2 |
| `posterior_estimates` | Mean posterior toxicity and efficacy estimates by analysis time and dose, with true values, number of trials, and Monte Carlo standard errors |
| `borrowing_scales` | Mean empirical-Bayes global scales `tau_E` and `tau_T` by analysis time, with number of trials and Monte Carlo standard errors |
| `boundary_performance` | Empirical boundary crossing rates, hypothesis status, and empirical error or power where applicable |
| `replicates`, `enrollment` | Trial-level decisions and enrollment matrix |
| `posterior_replicates`, `scale_replicates` | Trial-level posterior means and borrowing scales by analysis time |
| `trials`, `seeds`, `trial_args`, `calibration_margins` | Optional complete trials, per-trial seeds, and input parameters |

The `analysis` field in `posterior_estimates` and `borrowing_scales` can be `interim`, `final`, or `terminal`. `terminal` uses each trial's last completed analysis and covers all repetitions. `final` includes only trials that reached the final analysis; interim stops have no `final` row. Interim metrics are `NA` for single-stage trials. The internal `.trial_metric_summary(records, metrics, binary)` helper returns `metric`, nonmissing trial count `n_trials`, mean `estimate`, and `mcse`; binary metrics use a binomial Monte Carlo standard error.

#### Empirical error rates and power by boundary

Let $D_r\in\{0,1,\ldots,J\}$ be the original index of the final recommendation in trial $r$, where `0` means no recommendation. For $k=0,\ldots,J-1$, `boundary_performance$q` is

$$
\widehat q_k=\frac{1}{R}\sum_{r=1}^{R}\mathbf1(D_r>k).
$$

At $k=0$, `alpha = q` if all doses are truly unacceptable; `power = q` if at least one is acceptable. For $k\ge1$, the lower group contains original doses `1:k`, and the upper group contains `(k+1):J`. Each group's maximum utility is computed over all original doses in that group; acceptability is assessed separately. The null holds when the lower group has an acceptable dose and either the upper group has none or the maximum-utility difference does not exceed `delta_0`; then `alpha = q`. The alternative holds when the upper group has an acceptable dose and either the lower group has none or the difference is at least `delta_1`; then `power = q`. If the relevant margin is absent and both groups contain acceptable doses, the corresponding hypothesis status and `alpha` or `power` are `NA`; `q` remains available.

These `alpha` and `power` values are empirical event rates for one scenario. Formal $\alpha_k$ takes a supremum over null scenarios, and formal power takes an infimum over alternative scenarios; this function does not aggregate across scenarios. Boundaries in `boundary_performance` follow the original dose order, rather than the temporary candidate order after screening.

## 2. Function Call Relationships

```mermaid
flowchart TD
    A[multi_trial] --> B[single_trial]
    B --> C[calculate_outcome_probabilities]
    B --> D[simulate_patient_outcomes]
    B --> E[stage1_behaviour: two-stage interim]
    B --> F[stage2_behaviour: final or single-stage]
    E --> G[.trial_update]
    F --> G
    G --> H[summarize_outcome_counts]
    G --> I[dose_borrowing: all original doses]
    E --> L[.trial_comparison_fit: acceptable candidates]
    F --> L
    L --> J[dose_comprison_with_consider_region: interim]
    L --> K[dose_comprision_without_consider_region: final]
    A --> M[.trial_metric_summary]
```

Load dependencies and trial files from the project root:

```r
source("data/patients_simulation.R")
source("design/borrowing/dose_borrowing.R")
source("design/borrowing/posterior_estimation.R")
source("design/borrowing/empirical_bayes.R")
source("design/comprison/dose_comprison.R")
source("design/trial/stage_behaviour.R")
source("design/trial/single_trial.R")
source("design/trial/multi_trial.R")
```

Sourcing these files only defines functions. Data generation, Stan fitting, and simulation begin when `single_trial()` or `multi_trial()` is called. Each repetition in `multi_trial()` runs the required empirical-Bayes estimation and posterior sampling; computational cost depends on repetitions, stages, and MCMC controls. If a trial errors during execution, the error propagates to the caller and that trial is not counted as a no-recommendation outcome.
