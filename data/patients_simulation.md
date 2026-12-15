# patients_simulation.R Function Reference

## 1. Function Descriptions

### 1.1 marginal_efficacy_equation

```r
marginal_efficacy_equation(p_E0, p_T, p_E, psi)
```

**Purpose:** Define the root-finding objective used to recover the probability of efficacy conditional on no toxicity.

All four arguments are numeric scalars. `p_E0` is the unknown conditional efficacy probability; `p_T` and `p_E` are the marginal toxicity and efficacy probabilities at the current dose. `psi` is the fixed positive efficacy-toxicity odds ratio. The objective is:

$$
f(p_{E0})=p_T\operatorname{logit}^{-1}\{\log(\psi)+\operatorname{logit}(p_{E0})\}+(1-p_T)p_{E0}-p_E.
$$

**Return:** A numeric scalar giving the difference between the implied and specified marginal efficacy probabilities. Its zero satisfies the marginal efficacy constraint.

The function evaluates the objective without solving the equation or sampling outcomes. It is called by `stats::uniroot()` within `calculate_outcome_probabilities()`.

### 1.2 calculate_outcome_probabilities

```r
calculate_outcome_probabilities(p_T, p_E, psi, scenario, dose)
```

**Purpose:** Convert externally specified marginal probabilities into conditional efficacy probabilities and four-category joint outcome probabilities at each dose.

| Argument | Type | Description and requirements |
|---|---|---|
| `p_T` | numeric vector | True marginal toxicity probabilities by dose |
| `p_E` | numeric vector | True marginal efficacy probabilities, with the same length and ordering as `p_T` |
| `psi` | numeric scalar | Finite positive true efficacy-toxicity odds ratio shared across doses and stages |
| `scenario` | character scalar | User-defined scenario label; does not determine the probabilities |
| `dose` | numeric or character vector | Explicitly supplied unique original dose identifiers aligned with the probability vectors in dose order |

Probabilities must lie in `[0, 1]`. `psi` is a fixed true parameter shared across all doses.

For each dose, `stats::uniroot()` solves `marginal_efficacy_equation()` on `[0, 1]` with a numerical tolerance of `1e-12` to obtain `p_E0`. The remaining probabilities are calculated as:

$$
\begin{aligned}
p_{E1}&=\operatorname{logit}^{-1}\{\log(\psi)+\operatorname{logit}(p_{E0})\},\\
p_1&=p_Tp_{E1},&p_2&=(1-p_T)p_{E0},\\
p_3&=p_T(1-p_{E1}),&p_4&=(1-p_T)(1-p_{E0}).
\end{aligned}
$$

**Return:** A data.frame with one row per original dose and columns `scenario`, `dose`, `p_T`, `p_E`, `psi`, `p_E0`, `p_E1`, and `p1` through `p4`. This function calculates probabilities without generating patients.

### 1.3 simulate_patient_outcomes

```r
simulate_patient_outcomes(prob, enrollment_doses, sample_size, trial_stage, id_offset)
```

**Purpose:** Generate new patient outcomes for one stage at the specified doses using the probability table. Both trial stages use this sampling function.

| Argument | Type | Description |
|---|---|---|
| `prob` | data.frame | Probability table returned by `calculate_outcome_probabilities()` |
| `enrollment_doses` | numeric or character vector | Original identifiers of doses enrolling patients, drawn from `prob$dose`; may be empty; duplicate identifiers are used only once |
| `sample_size` | numeric scalar | Nonnegative integer number of new patients per enrolling dose |
| `trial_stage` | numeric scalar | Enrollment stage identifier |
| `id_offset` | numeric scalar | Largest previously assigned patient identifier; zero for initial enrollment |

First, sample `Y_T ~ Bernoulli(p_T)`. Then select `p_E1` or `p_E0` according to the sampled toxicity status and sample the conditional efficacy outcome `Y_E`. Sampling toxicity first is a factorization of the joint distribution, not a causal assumption or a statement about event timing.

**Return:** A data.frame with one row per new patient and the following columns:

| Column | Description |
|---|---|
| `id` | Consecutive patient identifier starting at `id_offset + 1` |
| `scenario` | Scenario label |
| `dose` | Original dose identifier |
| `trial_stage` | Enrollment stage |
| `Y_E` | Efficacy outcome: 1 for response and 0 for no response |
| `Y_T` | Toxicity outcome: 1 for toxicity and 0 for no toxicity |
| `z` | Joint outcome category |

The category is determined by `z = 4 - 2 * Y_E - Y_T`:

| `z` | `(Y_E, Y_T)` | Description |
|---|---|---|
| 1 | (1, 1) | Response with toxicity |
| 2 | (1, 0) | Response without toxicity |
| 3 | (0, 1) | No response with toxicity |
| 4 | (0, 0) | No response without toxicity |

An empty dose set or a sample size of zero produces a patient-level data.frame with zero rows.

### 1.4 summarize_outcome_counts

```r
summarize_outcome_counts(patients, prob)
```

**Purpose:** Aggregate patient-level outcomes into sample sizes and outcome counts for each original dose.

`patients` is a data.frame that may have zero rows. `prob` is a data.frame containing all original dose identifiers and scenario labels.

**Return:** A data.frame preserving all doses and their ordering in `prob`, including zero counts for doses without patients. Columns are `scenario`, `dose`, `n`, `x1` through `x4`, `x_T`, and `x_E`, where:

$$
n=x_1+x_2+x_3+x_4,\qquad x_T=x_1+x_3,\qquad x_E=x_1+x_2.
$$

This function summarizes existing outcomes without sampling new data.

### 1.5 simulate_stage1_patients

```r
simulate_stage1_patients(p_T, p_E, psi, n, n1, scenario, dose)
```

**Purpose:** Construct the probability table, generate equal numbers of patients at all doses in the first stage, and summarize outcome counts.

| Argument | Type | Description and requirements |
|---|---|---|
| `p_T` | numeric vector | True marginal toxicity probabilities by dose |
| `p_E` | numeric vector | True marginal efficacy probabilities, with the same length and ordering as `p_T` |
| `psi` | numeric scalar | Finite positive true efficacy-toxicity odds ratio shared across doses and stages |
| `scenario` | character scalar | User-defined scenario label; does not determine the probabilities |
| `dose` | numeric or character vector | Explicitly supplied unique original dose identifiers aligned with the probability vectors in dose order |
| `n` | numeric scalar | Planned cumulative sample size per retained dose; a nonnegative integer |
| `n1` | numeric scalar | First-stage sample size per dose; a nonnegative integer not exceeding `n` |

The function calls `calculate_outcome_probabilities()` to construct the probability table, `simulate_patient_outcomes()` to generate `n1` patients per dose, and `summarize_outcome_counts()` to summarize the data. Patients are assigned stage 1, with identifiers starting at 1.

**Return:** A named list containing the probability table `prob` (data.frame), sample sizes `n` and `n1` (numeric scalars), patient-level data `D1` (data.frame), and dose-level counts `counts_D1` (data.frame).

The function does not perform interim screening. It stores `n` for calculating additional enrollment in the second stage.

### 1.6 simulate_stage2_patients

```r
simulate_stage2_patients(stage1, retained_doses)
```

**Purpose:** Generate second-stage outcomes according to an external interim decision and construct cumulative data across both stages.

| Argument | Type | Description |
|---|---|---|
| `stage1` | list | Complete result returned by `simulate_stage1_patients()` |
| `retained_doses` | numeric or character vector | Doses retained by an external algorithm, drawn from the original first-stage dose set; use `integer(0)` for an empty set |

Using `stage1$prob`, the function generates `n - n1` new patients per retained dose and assigns them stage 2. Patient identifiers continue from the largest first-stage identifier. After calling `simulate_patient_outcomes()`, it combines first-stage and new records using `rbind()` and summarizes counts using `summarize_outcome_counts()`.

**Return:** A named list with the following elements:

| Element | Type | Description |
|---|---|---|
| `prob` | data.frame | Probability table shared across both stages |
| `n`, `n1` | numeric scalar | Planned cumulative and first-stage sample sizes per dose |
| `retained_doses` | numeric or character vector | Retained dose identifiers after removing duplicates |
| `D1` | data.frame | First-stage patient-level data |
| `new_patients` | data.frame | Newly generated second-stage data only |
| `D2` | data.frame | Cumulative data, including first-stage records at discontinued doses |
| `counts_D1` | data.frame | First-stage counts |
| `counts_new` | data.frame | Counts for newly generated second-stage patients |
| `counts_D2` | data.frame | Cumulative counts across both stages |

Original dose identifiers are preserved, and retained doses need not be consecutive. An empty retained set or `n = n1` produces no new records, leaving cumulative data identical to first-stage data. Each call resamples second-stage patients; repeated calls do not append to an existing second-stage result.

## 2. Function Call Relationships

```mermaid
flowchart TD
    A[simulate_stage1_patients] --> B[calculate_outcome_probabilities]
    B --> C[stats::uniroot]
    C --> D[marginal_efficacy_equation]
    A --> E[simulate_patient_outcomes]
    A --> F[summarize_outcome_counts]
    A --> G[First-stage results: prob, D1, counts_D1]
    G --> H[External interim decision algorithm]
    H --> I[retained_doses]
    G --> J[simulate_stage2_patients]
    I --> J
    J --> E
    J --> F
    J --> K[New patients and cumulative D2, counts_D2]
```

An external trial algorithm uses first-stage results to determine which doses to retain before calling the second-stage interface. The data-generation module does not make excessive-toxicity, futility, utility-comparison, or final dose-selection decisions.
