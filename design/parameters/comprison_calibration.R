# Parameter calibration, Algorithm 1, Step 2 (research-plan-01.pdf, pp. 15-16).
# Requires monitoring_calibration.R and the complete single_trial dependencies.

#' Calibrate the comparison thresholds for a fixed successful monitoring design
#' @param monitoring Successful result from monitoring_calibration.
#' @param scenarios Named list; each element contains p_T, p_E and psi aligned
#'   with the original dose order. Scenario probabilities stay fixed on the grid.
#' @param hypotheses Data.frame with scenario, k and hypothesis ("H0" or "H1").
#'   Supply both sets at every original boundary k = 0,...,J-1. One scenario may
#'   belong to multiple boundary sets. H0/H1 memberships and boundary truth must
#'   be specified before calibration using delta_0 and delta_1 for utility gaps;
#'   k = 0 represents no acceptable dose versus at least one acceptable dose.
#' @param nsim Monte Carlo repetitions per scenario and comparison grid point.
#' @param alpha_target Overall type I error upper bound for k >= 1.
#' @param beta_target Overall type II error upper bound for k >= 1.
#' @param alpha_0_target No-acceptable-dose error upper bound at k = 0.
#' @param p_target Correct selection probability lower bound enforced through
#'   alpha + beta <= 1 - p_target, as specified in Algorithm 1.
#' @param delta_0 Explicit null utility-gap boundary used to define H0 sets.
#' @param delta_1 Explicit alternative utility-gap boundary used to define H1
#'   sets; supply margins satisfying delta_0 < delta < delta_1 and delta > 0.
#' @param alternative_en_objective Required function of the H1 membership
#'   data.frame containing scenario, k, mean_total_n and total_n_mcse; returns
#'   the scalar enrollment objective to minimize. A scenario assigned to
#'   multiple H1 sets occurs once per membership. The researcher specifies how
#'   to aggregate across scenarios and boundaries, including k = 0.
#' @param trial_args Common single_trial inputs, including clinical cutoffs,
#'   dose, dose_values, borrowing_args, delta and explicitly supplied utility.
#'   Supply all borrowing model and numerical controls in borrowing_args.
#'   Monitoring settings and comparison thresholds are
#'   supplied by this function; all other clinical/model inputs must stay fixed.
#' @param n_max Explicit maximum cumulative per-dose sample size, identical to
#'   the n_max used in monitoring_calibration.
#' @param lambda_L_grid Explicit vector of interim lower comparison thresholds.
#' @param lambda_grid Explicit vector of final comparison thresholds.
#' @param seed Explicit master seed, or NULL to use the current random stream;
#'   scenario/repetition seeds are reused across
#'   candidates. NULL MCMC control seeds are driven by these repetition seeds;
#'   explicitly fixed MCMC seeds retain the existing single_trial semantics.
#' @return List with status, selected parameters and xi, all candidates and
#'   constraint flags, per-scenario boundary rates and MCSEs, worst rates at
#'   each boundary, seeds and inputs. alpha and beta exclude k = 0; alpha_0 and
#'   beta_0 are reported separately. If no point is feasible, next_n specifies
#'   where Step 1 must restart, or is NULL at n_max.
comprison_calibration <- function(monitoring, scenarios, hypotheses, nsim,
    alpha_target, beta_target, alpha_0_target, p_target, delta_0, delta_1,
    alternative_en_objective, trial_args, n_max, lambda_L_grid, lambda_grid,
    seed) {
  if (monitoring$status != "success") stop("Step 1 must meet its monitoring targets first.")
  if (is.null(trial_args$delta) || trial_args$delta <= 0 ||
      trial_args$delta <= delta_0 || trial_args$delta >= delta_1) {
    stop("Specify delta > 0 and clinical margins satisfying delta_0 < delta < delta_1.")
  }
  if (is.null(trial_args$utility)) stop("Supply utility weights explicitly in trial_args.")
  if (n_max != monitoring$n_max) {
    stop("Use the same n_max for monitoring and comparison calibration.")
  }
  J <- length(trial_args$dose)
  boundaries <- seq_len(J) - 1L
  if (J < 2L) stop("Comparison calibration requires at least two original doses.")
  hypotheses <- unique(hypotheses[, c("scenario", "k", "hypothesis")])
  required <- expand.grid(k = boundaries, hypothesis = c("H0", "H1"),
      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  membership <- paste(hypotheses$k, hypotheses$hypothesis)
  if (any(!paste(required$k, required$hypothesis) %in% membership) ||
      any(!hypotheses$k %in% boundaries) ||
      any(!hypotheses$hypothesis %in% c("H0", "H1")) ||
      any(!hypotheses$scenario %in% names(scenarios))) {
    stop("Specify H0 and H1 at every original boundary using names in scenarios.")
  }
  pars <- monitoring$selected
  fixed <- trial_args
  fixed$design <- "two_stage"
  fixed$n1 <- pars$n1
  fixed$n2 <- pars$n2
  fixed$c_T1 <- pars$c_T1
  fixed$c_E1 <- pars$c_E1
  fixed$c_T2 <- pars$c_T2
  fixed$c_E2 <- pars$c_E2
  seeds <- .calibration_seeds(scenarios, nsim, seed)
  grid <- expand.grid(lambda_L = lambda_L_grid, lambda = lambda_grid,
      KEEP.OUT.ATTRS = FALSE)
  candidates <- scenario_results <- boundary_results <- vector("list", nrow(grid))
  for (g in seq_len(nrow(grid))) {
    fixed$lambda_L <- grid$lambda_L[g]
    fixed$lambda_U <- 1 - grid$lambda_L[g]
    fixed$lambda <- grid$lambda[g]
    summaries <- lapply(names(scenarios), function(label) {
      args <- .calibration_args(fixed, scenarios[[label]], label)
      draws <- vapply(seq_len(nsim), function(r) {
        trial <- do.call(single_trial, c(args,
            list(seed = seeds[label, r], keep_fits = FALSE)))
        c(D = trial$recommended_index, total_n = trial$total_n)
      }, c(D = 0, total_n = 0))
      do.call(rbind, lapply(boundaries, function(k) {
        q <- mean(draws["D", ] > k)
        data.frame(grid_id = g, scenario = label, k = k, nsim = nsim,
            q = q, q_mcse = sqrt(q * (1 - q) / nsim),
            mean_total_n = mean(draws["total_n", ]),
            total_n_mcse = stats::sd(draws["total_n", ]) / sqrt(nsim))
      }))
    })
    classified <- merge(hypotheses, do.call(rbind, summaries),
        by = c("scenario", "k"), sort = FALSE)
    classified$error_probability <- ifelse(classified$hypothesis == "H0",
        classified$q, 1 - classified$q)
    classified$error_mcse <- classified$q_mcse
    per_boundary <- do.call(rbind, lapply(boundaries, function(k) {
      rows <- classified[classified$k == k, , drop = FALSE]
      data.frame(grid_id = g, k = k,
          alpha_k = max(rows$q[rows$hypothesis == "H0"]),
          beta_k = max(1 - rows$q[rows$hypothesis == "H1"]))
    }))
    alpha <- max(per_boundary$alpha_k[per_boundary$k > 0L])
    beta <- max(per_boundary$beta_k[per_boundary$k > 0L])
    alpha_0 <- per_boundary$alpha_k[per_boundary$k == 0L]
    beta_0 <- per_boundary$beta_k[per_boundary$k == 0L]
    alternative <- classified[classified$hypothesis == "H1", , drop = FALSE]
    candidates[[g]] <- data.frame(grid_id = g, n = pars$n, n1 = pars$n1,
        lambda_L = grid$lambda_L[g], lambda_H = 1 - grid$lambda_L[g],
        lambda = grid$lambda[g], alpha = alpha, beta = beta,
        alpha_0 = alpha_0, beta_0 = beta_0, pcs_lower_bound = 1 - alpha - beta,
        alternative_en_objective = alternative_en_objective(alternative),
        alpha_pass = alpha <= alpha_target, beta_pass = beta <= beta_target,
        alpha_0_pass = alpha_0 <= alpha_0_target,
        pcs_pass = alpha + beta <= 1 - p_target)
    scenario_results[[g]] <- classified
    boundary_results[[g]] <- per_boundary
  }
  candidates <- do.call(rbind, candidates)
  candidates$feasible <- with(candidates,
      alpha_pass & beta_pass & alpha_0_pass & pcs_pass)
  candidates$selected <- FALSE
  selected <- xi <- NULL
  feasible <- candidates[candidates$feasible, , drop = FALSE]
  success <- nrow(feasible) > 0L
  if (success) {
    chosen <- feasible[which.min(feasible$alternative_en_objective), , drop = FALSE]
    candidates$selected <- candidates$grid_id == chosen$grid_id
    selected <- cbind(pars[, c("n", "n1", "n2", "eta", "gamma", "c_T1",
        "c_E1", "c_T2", "c_E2"), drop = FALSE],
        chosen[, c("lambda_L", "lambda_H", "lambda"), drop = FALSE])
    xi <- unlist(selected[, c("n", "n1", "eta", "gamma", "lambda_L", "lambda")],
        use.names = TRUE)
  }
  next_n <- if (!success && pars$n < n_max) pars$n + 1L else NULL
  status <- if (success) "success" else if (!is.null(next_n)) {
    "restart_monitoring"
  } else "comparison_constraints_not_met"
  message <- if (success) "完整设计参数校准已完成" else if (!is.null(next_n)) {
    "当前比较网格无可行解，须从 next_n 重新校准监测参数"
  } else sprintf("每剂量最多 %s 例时完整设计约束无可行解", n_max)
  return(list(status = status, message = message, selected = selected, xi = xi,
      next_n = next_n, candidates = candidates,
      scenario_results = do.call(rbind, scenario_results),
      boundary_results = do.call(rbind, boundary_results), seeds = seeds,
      nsim = nsim, seed = seed, monitoring = monitoring$selected,
      scenarios = scenarios, hypotheses = hypotheses, trial_args = trial_args,
      delta_0 = delta_0, delta_1 = delta_1, n_max = n_max,
      calibration_settings = list(lambda_L_grid = lambda_L_grid,
          lambda_grid = lambda_grid),
      targets = list(alpha = alpha_target, beta = beta_target,
          alpha_0 = alpha_0_target, p = p_target),
      alternative_en_objective = alternative_en_objective))
}

#' Run both calibration steps with an explicitly supplied sample-size limit
#' @param monitoring_args Named arguments for monitoring_calibration, including
#'   fixed monitoring scenarios, hypotheses, clinical/model inputs, objective,
#'   n_start, n1_candidates, power_tolerance, eta_grid, gamma_grid and seed.
#'   Omit n_max, which is passed through the coordinator's n_max argument.
#' @param comparison_args Named arguments for comprison_calibration, excluding
#'   monitoring and n_max. Include fixed boundary scenarios, hypotheses,
#'   objective, trial_args, delta_0, delta_1, comparison grids and seed.
#' @param n_max Maximum cumulative per-dose sample size, passed to both steps.
#' @return Overall status, message, final selected parameters and xi, and full
#'   monitoring/comparison attempt history. A failed comparison restarts Step 1
#'   at n + 1; a failed Step 1 at n_max terminates calibration immediately.
parameters_calibration <- function(monitoring_args, comparison_args, n_max) {
  monitoring_args$n_max <- n_max
  comparison_args$n_max <- n_max
  history <- list()
  repeat {
    monitoring <- do.call(monitoring_calibration, monitoring_args)
    attempt <- list(monitoring = monitoring, comparison = NULL)
    if (monitoring$status != "success") {
      history[[length(history) + 1L]] <- attempt
      return(list(status = monitoring$status, message = monitoring$message,
          selected = NULL, xi = NULL, history = history))
    }
    comparison_args$monitoring <- monitoring
    comparison <- do.call(comprison_calibration, comparison_args)
    attempt$comparison <- comparison
    history[[length(history) + 1L]] <- attempt
    if (comparison$status != "restart_monitoring") {
      return(list(status = comparison$status, message = comparison$message,
          selected = comparison$selected, xi = comparison$xi, history = history))
    }
    monitoring_args$n_start <- comparison$next_n
  }
}

# After loading the dependencies listed in monitoring_calibration.R:
# source("design/comprison/dose_comprison.R")
# source("design/trial/single_trial.R")
# source("design/parameters/comprison_calibration.R")
#
# Input structure (all probabilities, targets, search settings and objectives
# are supplied by the researcher; no numerical parameter values are preset):
# scenarios <- list(s0 = list(p_T = p_T0, p_E = p_E0, psi = psi),
#                   s1 = list(p_T = p_T1, p_E = p_E1, psi = psi))
# monitoring_hypotheses <- data.frame(scenario = c("s0", "s1"),
#                                     hypothesis = c("H0M", "H1M"))
# comparison_hypotheses has one row per (scenario, k, hypothesis) membership.
# Populate H0/H1 for every k from 0 to J-1 using the prespecified boundary sets.
# result <- parameters_calibration(monitoring_args, comparison_args, n_max)
# result$selected  # xi plus n2, four monitoring thresholds, and lambda_H
