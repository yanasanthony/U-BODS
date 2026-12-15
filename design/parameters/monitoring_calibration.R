# Parameter calibration, Algorithm 1, Step 1 (research-plan-01.pdf, pp. 15-16).
# Source the dependencies listed at the end of this file before calling functions.

#' Compute the monitoring boundaries for one candidate
#' @param n Maximum cumulative sample size per dose.
#' @param n1 First-stage sample size per original dose.
#' @param eta Monitoring probability parameter.
#' @param gamma Monitoring information-fraction exponent.
#' @return One-row data.frame with sample sizes, parameters and four thresholds.
monitoring_thresholds <- function(n, n1, eta, gamma) {
  c1 <- 1 - eta * (n1 / n)^gamma
  c2 <- 1 - eta
  return(data.frame(n = n, n1 = n1, n2 = n - n1, eta = eta,
      gamma = gamma, c_T1 = c1, c_E1 = c1, c_T2 = c2, c_E2 = c2))
}

#' Generate reproducible simulation seeds shared by all candidate parameters
#' @param scenarios Named list of fixed scenario definitions.
#' @param nsim Number of repetitions per scenario.
#' @param seed Explicit master seed, or NULL to use the current random stream.
#' @return Matrix with scenario rows and repetition columns.
.calibration_seeds <- function(scenarios, nsim, seed) {
  if (!is.null(seed)) set.seed(seed)
  return(matrix(sample.int(.Machine$integer.max - 1L,
      length(scenarios) * nsim, replace = FALSE), nrow = length(scenarios),
      dimnames = list(names(scenarios), NULL)))
}

#' Combine common trial inputs with a fixed scenario
#' @param trial_args Common arguments for single_trial.
#' @param scenario Scenario list with p_T, p_E and psi.
#' @param label Scenario identifier.
#' @return Trial argument list with scenario probabilities and label replaced.
.calibration_args <- function(trial_args, scenario, label) {
  trial_args$p_T <- scenario$p_T
  trial_args$p_E <- scenario$p_E
  trial_args$psi <- scenario$psi
  trial_args$scenario <- label
  trial_args$seed <- NULL
  trial_args$keep_fits <- NULL
  return(trial_args)
}

#' Simulate monitoring alone for one two-stage trial
#' @param trial_args Common clinical and borrowing inputs plus scenario truth.
#' @param parameters One-row output of monitoring_thresholds.
#' @param seed Repetition seed, also governing MCMC controls with NULL seeds.
#' @return Named vector: indicator of final survival, interim retained count K,
#'   and total enrollment. One surviving interim dose still enters stage two.
.monitoring_trial <- function(trial_args, parameters, seed) {
  set.seed(seed)
  prob <- calculate_outcome_probabilities(trial_args$p_T, trial_args$p_E,
      trial_args$psi, trial_args$scenario, trial_args$dose)
  patients <- simulate_patient_outcomes(prob, prob$dose, parameters$n1, 1L, 0L)
  first <- .trial_update(patients, prob, prob$dose, trial_args$dose_values,
      trial_args$borrowing_args, trial_args$p_T_star, trial_args$p_E_star,
      parameters$c_T1, parameters$c_E1)
  retained <- first$acceptable_doses
  K <- length(retained)
  survives <- FALSE
  if (K > 0L) {
    new_patients <- simulate_patient_outcomes(prob, retained, parameters$n2,
        2L, max(c(0L, patients$id)))
    patients <- rbind(patients, new_patients)
    final <- .trial_update(patients, prob, retained, trial_args$dose_values,
        trial_args$borrowing_args, trial_args$p_T_star, trial_args$p_E_star,
        parameters$c_T2, parameters$c_E2)
    survives <- length(final$acceptable_doses) > 0L
  }
  return(c(survives = survives, K = K,
      total_n = length(prob$dose) * parameters$n1 + parameters$n2 * K))
}

#' Calibrate sample size and monitoring thresholds (Algorithm 1, Step 1)
#' @param scenarios Named list; each element contains p_T, p_E and psi, with
#'   probabilities aligned with trial_args$dose. Clinical boundary scenarios
#'   are supplied by the researcher before searching the grid.
#' @param hypotheses Data.frame with scenario (a name in scenarios) and
#'   hypothesis ("H0M" or "H1M"). Both sets must be represented.
#' @param trial_args Common list containing dose, dose_values, p_T_star,
#'   p_E_star and borrowing_args. Clinical boundaries correspond to phi_T0 and
#'   phi_E0; phi_T1 and phi_E1 are used when specifying alternative scenarios.
#'   Set borrowing_args$eb_control$seed and posterior_control$seed to NULL for
#'   MCMC streams governed by repetition seeds; explicit fixed seeds stay fixed.
#'   Supply all borrowing model and numerical controls explicitly in
#'   borrowing_args; calibration does not choose values for these settings.
#' @param nsim Monte Carlo repetitions per scenario and grid point.
#' @param alpha_M_target Maximum monitoring type I error.
#' @param power_M_target Minimum monitoring power.
#' @param null_en_objective Required function of a data.frame with scenario,
#'   hypothesis, mean_total_n, mean_K and MCSE columns; returns the scalar
#'   enrollment objective to minimize across H0M scenarios. The researcher
#'   specifies the aggregation across scenarios.
#' @param n_start First cumulative per-dose sample size; use the
#'   previous selected n plus one when Step 2 has no feasible comparison point.
#' @param n_max Maximum cumulative per-dose sample size allowed in the search.
#' @param n1_candidates Required function of n returning the first-stage
#'   per-dose sample sizes to evaluate. Supply the candidate rule explicitly;
#'   every returned value must be positive and less than n.
#' @param power_tolerance Allowed absolute power loss from the best n1-specific
#'   monitoring power when comparing enrollment objectives.
#' @param eta_grid Explicit vector of candidate monitoring probability parameters.
#' @param gamma_grid Explicit vector of candidate information-fraction exponents.
#' @param seed Explicit master seed, or NULL to use the current random stream.
#'   The same scenario/repetition seeds are used
#'   across candidate parameters; failures propagate without counting as stops.
#' @return List with status, message, selected parameters (NULL on failure),
#'   candidates for every evaluated grid point, scenario_results, by_n1 optimal
#'   points, by_n selected points, simulation seeds, inputs and targets. Search
#'   stops at the first passing n and never exceeds n_max. Ties use grid order.
#'   Sample sizes are increased by one between attempts. calibration_settings
#'   records the explicitly supplied search range, candidate rule and grids.
monitoring_calibration <- function(scenarios, hypotheses, trial_args, nsim,
    alpha_M_target, power_M_target, null_en_objective, n_start, n_max,
    n1_candidates, power_tolerance, eta_grid, gamma_grid, seed) {
  if (!all(c("H0M", "H1M") %in% hypotheses$hypothesis) ||
      any(!hypotheses$scenario %in% names(scenarios))) {
    stop("Specify H0M and H1M memberships using names in scenarios.")
  }
  if (n_start <= 0L || n_start > n_max) {
    stop("Specify positive sample-size bounds with n_start <= n_max.")
  }
  hypotheses <- unique(hypotheses[, c("scenario", "hypothesis")])
  seeds <- .calibration_seeds(scenarios, nsim, seed)
  candidates <- scenario_results <- best_n1 <- best_n <- list()
  selected <- NULL
  grid_id <- 0L
  for (n in seq.int(n_start, n_max)) {
    n1_grid <- unique(n1_candidates(n))
    if (length(n1_grid) == 0L || any(n1_grid <= 0L | n1_grid >= n)) {
      stop("n1_candidates must return positive first-stage sizes less than n.")
    }
    grid <- expand.grid(n1 = n1_grid,
        eta = eta_grid, gamma = gamma_grid, KEEP.OUT.ATTRS = FALSE)
    current <- vector("list", nrow(grid))
    for (g in seq_len(nrow(grid))) {
      grid_id <- grid_id + 1L
      pars <- monitoring_thresholds(n, grid$n1[g], grid$eta[g], grid$gamma[g])
      summaries <- lapply(names(scenarios), function(label) {
        args <- .calibration_args(trial_args, scenarios[[label]], label)
        draws <- vapply(seq_len(nsim), function(r) {
          .monitoring_trial(args, pars, seeds[label, r])
        }, c(survives = 0, K = 0, total_n = 0))
        q <- mean(draws["survives", ])
        data.frame(grid_id = grid_id, scenario = label, nsim = nsim,
            survival_probability = q, survival_mcse = sqrt(q * (1 - q) / nsim),
            mean_K = mean(draws["K", ]),
            mean_total_n = mean(draws["total_n", ]),
            total_n_mcse = stats::sd(draws["total_n", ]) / sqrt(nsim))
      })
      summaries <- do.call(rbind, summaries)
      classified <- merge(hypotheses, summaries, by = "scenario", sort = FALSE)
      null <- classified[classified$hypothesis == "H0M", , drop = FALSE]
      alternative <- classified[classified$hypothesis == "H1M", , drop = FALSE]
      alpha_M <- max(null$survival_probability)
      power_M <- min(alternative$survival_probability)
      current[[g]] <- cbind(data.frame(grid_id = grid_id), pars,
          data.frame(alpha_M = alpha_M, power_M = power_M,
              null_en_objective = null_en_objective(null),
              alpha_pass = alpha_M <= alpha_M_target,
              power_pass = power_M >= power_M_target))
      scenario_results[[grid_id]] <- classified
    }
    current <- do.call(rbind, current)
    current$selected_for_n1 <- FALSE
    current$within_power_tolerance <- FALSE
    current$selected_for_n <- FALSE
    feasible <- current[current$alpha_pass, , drop = FALSE]
    if (nrow(feasible) > 0L) {
      per_n1 <- do.call(rbind, lapply(unique(feasible$n1), function(n1) {
        points <- feasible[feasible$n1 == n1, , drop = FALSE]
        points[which.max(points$power_M), , drop = FALSE]
      }))
      per_n1$within_power_tolerance <-
          per_n1$power_M >= max(per_n1$power_M) - power_tolerance
      eligible <- per_n1[per_n1$within_power_tolerance, , drop = FALSE]
      chosen <- eligible[which.min(eligible$null_en_objective), , drop = FALSE]
      current$selected_for_n1 <- current$grid_id %in% per_n1$grid_id
      current$within_power_tolerance <- current$grid_id %in% eligible$grid_id
      current$selected_for_n <- current$grid_id == chosen$grid_id
      best_n1[[length(best_n1) + 1L]] <-
          current[current$selected_for_n1, , drop = FALSE]
      best_n[[length(best_n) + 1L]] <-
          current[current$selected_for_n, , drop = FALSE]
      if (chosen$power_pass) selected <- current[current$selected_for_n, , drop = FALSE]
    }
    candidates[[length(candidates) + 1L]] <- current
    if (!is.null(selected)) break
  }
  success <- !is.null(selected)
  return(list(status = if (success) "success" else "monitoring_target_not_met",
      message = if (success) "监测目标已达标" else
          sprintf("每剂量最多 %s 例时监测目标未达标", n_max),
      selected = selected, candidates = do.call(rbind, candidates),
      scenario_results = do.call(rbind, scenario_results),
      by_n1 = do.call(rbind, best_n1), by_n = do.call(rbind, best_n),
      seeds = seeds, nsim = nsim, seed = seed, scenarios = scenarios,
      hypotheses = hypotheses, trial_args = trial_args,
      targets = list(alpha_M = alpha_M_target, power_M = power_M_target),
      n_max = n_max,
      calibration_settings = list(n_start = n_start, n_max = n_max,
          n1_candidates = n1_candidates, power_tolerance = power_tolerance,
          eta_grid = eta_grid, gamma_grid = gamma_grid),
      null_en_objective = null_en_objective))
}

# Load from the project root (sourcing defines functions and runs no simulations):
# source("data/patients_simulation.R")
# source("design/borrowing/dose_borrowing.R")
# source("design/borrowing/posterior_estimation.R")
# source("design/borrowing/empirical_bayes.R")
# source("design/trial/stage_behaviour.R")
# source("design/parameters/monitoring_calibration.R")
