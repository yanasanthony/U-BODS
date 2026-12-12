# Between-Dose Borrowing Function Reference

## 1. Function Descriptions

### 1.1 Shared data conventions

| Argument | Format | Description |
|---|---|---|
| `counts` | data.frame | Dose-level counts for one analysis, with at least `dose`, `x1`, `x2`, `x3`, and `x4`; one row per dose, including doses with no patients |
| `dose_values` | numeric vector | Actual positive, strictly increasing dose values aligned with the rows of `counts`; dose identifiers cannot substitute for actual values |
| `s` | vector of four positive numbers | Researcher-specified Dirichlet calibration parameters ordered as `x1` through `x4` |
| `tau_init` | named numeric vector | `c(E = ..., T = ...)`, the positive initial values of the two global borrowing scales |
| `tau_bounds` | named list | `E` and `T` each contain two increasing positive values that define the numerical search interval |

Joint outcomes are ordered as efficacy followed by toxicity: `x1` is `(1,1)` (response with toxicity), `x2` is `(1,0)` (response without toxicity), `x3` is `(0,1)` (no response with toxicity), and `x4` is `(0,0)` (no response without toxicity). Counts should be nonnegative integers. The code constructs the binomial likelihoods from these four counts; it does not use input columns `n`, `x_T`, or `x_E`. Thus, `counts_D1` or cumulative `counts_D2` from the patient simulation module can be supplied directly. Each call analyzes one trial; it does not group rows by `scenario`.

The adjacent-dose distance is $h_j=\log_2(d_j/d_{j-1})$. The `dose` column is an identifier; only `dose_values` determines the distance. A cumulative analysis retains the original row and observed counts of any dose that has stopped enrolling patients.

### 1.2 `borrowing_prior()`

File: `dose_borrowing.R`.

```r
borrowing_prior(s)
```

**Purpose:** Match the moments of logit-transformed Beta priors to the initial normal priors for toxicity and efficacy conditional on no toxicity.

$$
\begin{aligned}
\mu_T&=\operatorname{digamma}(s_1+s_3)-\operatorname{digamma}(s_2+s_4),\\
\sigma_T^2&=\operatorname{trigamma}(s_1+s_3)+\operatorname{trigamma}(s_2+s_4),\\
\mu_E&=\operatorname{digamma}(s_2)-\operatorname{digamma}(s_4),\\
\sigma_E^2&=\operatorname{trigamma}(s_2)+\operatorname{trigamma}(s_4).
\end{aligned}
$$

**Return:** A list containing `mu_T`, `var_T`, `mu_E`, and `var_E`. The `var_T` and `var_E` entries are variances; their square roots are passed to Stan as standard deviations. The function neither normalizes `s` nor adds independent Dirichlet priors at every dose.

### 1.3 `dose_borrowing()`

File: `dose_borrowing.R`.

```r
dose_borrowing(counts, dose_values, s, tau_init, tau_bounds,
  eb_control = borrowing_mcmc_control(draws = 500L, warmup = 500L),
  posterior_control = borrowing_mcmc_control(), max_iter = 30L,
  tolerance = 0.01, root_tolerance = 1e-6, squarem_control = list())
```

**Purpose:** Estimate the global efficacy and toxicity scales separately, then draw fresh posterior samples at the final scales to obtain joint-outcome and marginal probability distributions at every dose.

| Argument | Description |
|---|---|
| `eb_control` | Stan sampling settings for each Monte Carlo EM mapping evaluation |
| `posterior_control` | Stan sampling settings for the final posterior |
| `max_iter` | SQUAREM fixed-point function evaluation budget per endpoint; internal steps may slightly exceed it |
| `tolerance` | Tolerance for the SQUAREM fixed-point residual on the log scale |
| `root_tolerance` | Log-scale tolerance for solving a scale update with posterior draws held fixed |
| `squarem_control` | Additional SQUAREM settings; explicit `tolerance` and `max_iter` override `tol` and `maxiter` |

**Return:** Everything returned by `dose_borrowing_fixed()`, plus `empirical_bayes` metadata. The final sampling seeds differ from those used in the two empirical-Bayes mappings; see `seeds` for their actual values. The returned `control` retains the caller's `posterior_control`, whose requested seed may differ from the seed actually used.

### 1.4 `borrowing_accuracy()`

File: `dose_borrowing.R`.

```r
borrowing_accuracy(fits, true_p_T, true_p_E)
```

**Purpose:** Calculate Average Bias and Average MSE across doses separately for marginal toxicity and efficacy after each posterior fit.

| Argument | Description |
|---|---|
| `fits` | One result from `dose_borrowing()` or `dose_borrowing_fixed()`, or a nonempty list of such results |
| `true_p_T` | True marginal toxicity probabilities aligned with the original dose order |
| `true_p_E` | True marginal efficacy probabilities aligned with the original dose order, rather than conditional efficacy probabilities |

Every fit must have the same original doses and probability-matrix columns in the same order. Truth vectors are aligned by position, not matched by name. Fits with different true probabilities should be evaluated in separate calls. The function checks dose alignment before calculating the metrics.

For one posterior fit, let $\widehat p_{kj}$ be the mean of all retained posterior draws at dose $j$ for endpoint $k\in\{T,E\}$. With $J$ doses:

$$
\begin{aligned}
\operatorname{AverageBias}_{k}
&=\frac{1}{J}\sum_{j=1}^{J}\left(\widehat p_{kj}-p_{kj}\right),\\
\operatorname{AverageMSE}_{k}
&=\frac{1}{J}\sum_{j=1}^{J}\left(\widehat p_{kj}-p_{kj}\right)^2.
\end{aligned}
$$

The denominator is the number of doses. Every dose has equal weight. When several fits are supplied, the function evaluates each fit separately without averaging across fits. Average MSE uses squared errors of posterior means; it excludes posterior variance and is not the square of Average Bias.

**Return:** A list with two data.frames:

| Element | Columns and interpretation |
|---|---|
| `by_dose` | One row per fit, endpoint, and dose: `fit_index`, `dose`, `endpoint`, `true_probability`, `mean_estimate`, `bias`, `squared_error` |
| `overall` | Two rows per fit, one per endpoint: `fit_index`, `endpoint`, `average_bias`, `average_mse`, `doses` |

Endpoint labels are `p_T` and `p_E`. `fit_index` follows the supplied list order and equals 1 for a single fit. `mean_estimate` is the within-fit posterior mean. Signed errors can cancel across doses in Average Bias. The function does not filter fits by convergence status or remove missing values.

```r
accuracy <- borrowing_accuracy(fit, true_p_T = p_T, true_p_E = p_E)
accuracy$overall
accuracy$by_dose

# Multiple fits are evaluated separately.
accuracy_many <- borrowing_accuracy(fits, true_p_T = p_T, true_p_E = p_E)
accuracy_many$overall
```

### 1.5 `empirical_bayes()`

File: `empirical_bayes.R`.

```r
empirical_bayes(counts, dose_values, s, tau_init, tau_bounds,
  control = borrowing_mcmc_control(draws = 500L, warmup = 500L),
  max_iter = 30L, tolerance = 0.01, root_tolerance = 1e-6,
  squarem_control = list())
```

**Purpose:** Compute dose distances and initial prior parameters, then call `borrowing_estimate_scale()` separately for efficacy `E` and toxicity `T`. Here, `control` corresponds to the main entry point's `eb_control`.

**Return:** `estimates$E` and `estimates$T` contain each endpoint's scale estimate, evaluation history, and status. The remaining entries record `tau_init`, `tau_bounds`, `control`, `max_iter`, `tolerance`, `root_tolerance`, and `squarem_control`. This function does not draw the final fixed-scale posterior.

### 1.6 `borrowing_estimate_scale()`

File: `empirical_bayes.R`.

```r
borrowing_estimate_scale(counts, h, prior, endpoint, tau_init, tau_bounds,
  control, max_iter, tolerance, root_tolerance, squarem_control = list())
```

**Purpose:** Run Monte Carlo EM accelerated by `SQUAREM::squarem()` for one endpoint. `h` is the length-`J-1` vector of log-dose distances; `prior` is the result of `borrowing_prior()`; and `endpoint` is `"E"` or `"T"`. Other arguments have the same meanings as in the main entry point.

Each fixed-point mapping draws from the posterior at the current scale. Holding the local-scale draws fixed, it solves the following equation for the next scale. Here $\ell_j=v_j$ for efficacy, $\ell_j=\omega_j$ for toxicity, and $M$ is the combined number of draws:

$$
\sum_{j=2}^{J}\frac{1}{M}\sum_{m=1}^{M}
\frac{\tau^2}{\tau^2+(\ell_j^{(m)})^2}=\frac{J-1}{2}.
$$

On the log scale, the code evaluates the fraction using `stats::plogis(2 * (log_tau - log_local))` and finds the root with `stats::uniroot()`. If the search interval contains no root, the corresponding boundary is returned. Each endpoint keeps the same Stan seed and `init = 0` throughout SQUAREM so that evaluating the mapping twice at the same input scale is reproducible. Mapping inputs and the final result are projected onto the search interval. No marginal-likelihood objective function is supplied to SQUAREM.

**Return:** `tau`, `seed`, `boundary`, `status`, `convergence`, `fpevals`, `mapping_evaluations`, `residual_evaluations`, `residual`, the complete `squarem` result, and the effective `squarem_control`. The `history` records each evaluation's `evaluation`, unprojected `tau_input`, projected `tau_old`, `tau_new`, `log_change`, and update `boundary`. An additional final residual evaluation is also recorded. The mapping evaluation count is not the SQUAREM iteration count.

| `status` | Meaning |
|---|---|
| `squarem_tolerance` | SQUAREM reports convergence and the additionally evaluated final residual meets the tolerance |
| `residual_above_tolerance` | SQUAREM reports convergence, but the final residual exceeds the tolerance |
| `search_boundary` | The final scale lies on a numerical search boundary |
| `squarem_budget_or_failure` | SQUAREM does not report successful convergence |
| `no_adjacent_doses` | `J=1`; there is no adjacent-dose segment to estimate, so the input scale is retained |

For `J=1`, the result has an empty history, `fpevals=0`, `residual=NA`, and `squarem=NULL`; some evaluation-count fields from the usual path are absent. SQUAREM convergence concerns the approximate fixed-point mapping and does not establish MCMC convergence or a global marginal-likelihood maximum.

### 1.7 `borrowing_stan_model()`

File: `posterior_estimation.R`.

```r
borrowing_stan_model(endpoint, model_dir = "design/borrowing",
  cache_dir = "design/borrowing/stan", recompile = FALSE)
```

**Purpose:** Load or compile the formal Stan source for the requested endpoint.

| Argument | Description |
|---|---|
| `endpoint` | `"E"` selects `posterior_efficacy.stan`; `"T"` selects `posterior_toxicity.stan` |
| `model_dir` | Directory containing the formal Stan source files |
| `cache_dir` | Directory for Stan source copies and compilation artifacts; defaults to `design/borrowing/stan` |
| `recompile` | If `TRUE`, repeat Stan translation and compilation |

**Return:** A `stanmodel` object. The function reuses a model within a process based on the source path, cache directory, and source content; `rstan::stan_model(auto_write = TRUE)` manages the disk compilation cache. Sourcing the three R files alone does not compile a model. Relative paths are resolved from the working directory. Passing a different directory to a direct call does not alter the sampler's default directory for later calls.

### 1.8 `borrowing_mcmc_control()`

File: `posterior_estimation.R`.

```r
borrowing_mcmc_control(draws = 1000L, warmup = 1000L,
  chains = 4L, thin = 1L, cores = 1L, seed = NULL,
  adapt_delta = 0.9, max_treedepth = 12L, refresh = 0L)
```

**Purpose:** Build the Stan NUTS sampling settings. `draws` is the retained number per chain, `warmup` is the warmup count per chain, `chains` is the chain count, `thin` is the retention interval, and `cores` controls parallel chain execution. With `seed=NULL`, a seed is drawn from the caller's R random-number stream. `adapt_delta` and `max_treedepth` control NUTS; `refresh` controls progress output.

**Return:** A named list of these settings. The total number of Stan iterations per chain is `warmup + draws * thin`. Sampling uses `init = 0`, which means zero on the unconstrained parameter scale.

### 1.9 `borrowing_seed()`

File: `posterior_estimation.R`.

```r
borrowing_seed(seed = NULL, offset = 0L)
```

**Purpose:** Map a base seed and nonnegative offset to a positive integer seed accepted by Stan. With `seed=NULL`, `sample.int()` first obtains a base value from the caller's R random-number stream.

**Return:** One integer. The two empirical-Bayes endpoints receive distinct seeds, while repeated mapping evaluations for one endpoint keep the seed fixed. Actual final posterior seeds are recorded in `seeds`.

### 1.10 `borrowing_component()`

File: `posterior_estimation.R`.

```r
borrowing_component(counts, h, prior, tau, endpoint)
```

**Purpose:** Assemble the joint counts, dose distances, initial prior, and current global scale into Stan data for one endpoint. `endpoint` is `"E"` or `"T"`.

**Return:** `list(endpoint, data)`, where `data` contains `J`, `h`, integer-converted `x1` through `x4`, initial mean `mu`, initial standard deviation `sigma`, and scale `tau`. This function prepares data without sampling; `as.integer()` is not a substitute for correct input counts.

### 1.11 `borrowing_sample()`

File: `posterior_estimation.R`.

```r
borrowing_sample(model, control)
```

**Purpose:** Call `rstan::sampling()` with NUTS for one component prepared by `borrowing_component()`. `rstan::extract(permuted = FALSE, inc_warmup = FALSE)` preserves within-chain order, and draws are stacked chain by chain.

| Return element | Description |
|---|---|
| `theta` | $M\times J$ matrix of logit-state draws |
| `log_local` | $M\times(J-1)$ matrix of log local-scale draws |
| `eta` | Draws of the shared $\log\psi$ for efficacy; `NULL` for toxicity |
| `chain`, `draw` | Chain and within-chain draw number for each row |
| `stanfit`, `seed` | Full Stan fit and actual seed |
| `diagnostics` | Parameter summary, per-chain sampler parameters, divergence counts, and maximum-tree-depth hit counts |

Usually $M=\texttt{draws}\times\texttt{chains}$. For `J=1`, `log_local` is a matrix with zero columns. Both `sample_file` and `diagnostic_file` are `NULL`; each call runs new warmup and sampling iterations.

### 1.12 `dose_borrowing_fixed()`

File: `posterior_estimation.R`.

```r
dose_borrowing_fixed(counts, dose_values, s, tau_E, tau_T,
  control = borrowing_mcmc_control())
```

**Purpose:** Given two positive global scales, draw the toxicity and efficacy posteriors separately and convert them to probabilities at each dose. This entry point does not estimate the scales by empirical Bayes.

$$
\begin{aligned}
p_{Tj}&=\operatorname{logit}^{-1}(\theta_{Tj}),&
p_{Ej}^{0}&=\operatorname{logit}^{-1}(\theta_{Ej}),&
p_{Ej}^{1}&=\operatorname{logit}^{-1}(\theta_{Ej}+\eta),\\
p_{1j}&=p_{Tj}p_{Ej}^{1},&
p_{2j}&=(1-p_{Tj})p_{Ej}^{0},\\
p_{3j}&=p_{Tj}(1-p_{Ej}^{1}),&
p_{4j}&=(1-p_{Tj})(1-p_{Ej}^{0}),&
p_{Ej}&=p_{1j}+p_{2j}.
\end{aligned}
$$

**Return:** Original `dose`, `dose_values`, `counts`, and `s`; distances `h`, prior `prior`, and scales `tau_E` and `tau_T`; `probability` matrices for `p_T`, `p_E0`, `p_E1`, `p_E`, and `p1` through `p4`; parameter draws `theta_T`, `theta_E`, `eta`, `psi`, `log_omega`, and `log_v`; row identifiers `chain` and `draw`; and computational outputs `control`, `seeds`, `stanfit`, and `diagnostics`. Each probability-matrix column corresponds to one original dose and is named from `counts$dose`. Local-scale columns follow the adjacent-dose segments in order.

## 2. Function Call Relationships

```mermaid
flowchart TD
    A[dose_borrowing] --> B[empirical_bayes]
    B --> C[borrowing_prior]
    B --> D[borrowing_estimate_scale: E and T]
    D --> E[SQUAREM::squarem]
    E --> F[Fixed-point mapping]
    F --> G[borrowing_component]
    F --> H[borrowing_sample]
    F --> I[stats::uniroot or search boundary]
    A --> J[dose_borrowing_fixed]
    J --> C
    J --> G
    J --> H
    H --> K[borrowing_stan_model]
    K --> L[rstan::stan_model]
    H --> M[rstan::sampling]
    A --> N[Posterior probabilities and diagnostics]
    N --> P[One posterior fit or a list of fits]
    J --> P
    Q[True marginal toxicity and efficacy probabilities] --> R[borrowing_accuracy]
    P --> R
    R --> S[Dose-averaged Bias and MSE for each fit and endpoint]
```

`borrowing_mcmc_control()` provides sampling settings, and `borrowing_seed()` manages random seeds. This module estimates borrowing scales and posterior probabilities and summarizes posterior-mean accuracy across doses separately for each fit; it does not perform utility comparisons, toxicity or futility screening, or final dose selection.

## 3. Stan Models

`posterior_efficacy.stan` uses an unconstrained random walk for the logit of efficacy conditional on no toxicity. `posterior_toxicity.stan` uses a random walk with nonnegative increments for the logit of marginal toxicity. Both models use a noncentered parameterization:

$$
\begin{aligned}
\theta_{Ej}&=\theta_{E,j-1}+\sqrt{h_jv_j}\,z_{Ej},
&z_{Ej}&\sim N(0,1),&v_j&\sim HC(0,\tau_E),\\
\theta_{Tj}&=\theta_{T,j-1}+\sqrt{h_j\omega_j}\,z_{Tj},
&z_{Tj}&\sim HN(1),&\omega_j&\sim HC(0,\tau_T).
\end{aligned}
$$

The initial states follow the normal priors returned by `borrowing_prior()`. The efficacy model also contains a dose-shared $\eta=\log\psi\sim N(0,1)$. Its efficacy likelihood is stratified by toxicity status using `binomial_logit`; the toxicity likelihood uses the total toxicity count with `binomial_logit`. The transition variances are $h_jv_j$ and $h_j\omega_j$; the local scales are not squared again. For `J=1`, local parameter vectors have zero length and the state transition is skipped.
