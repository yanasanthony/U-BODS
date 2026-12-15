#' Simulate one trial under one scenario
#' @param p_T True toxicity probabilities in original dose order.
#' @param p_E True efficacy probabilities in original dose order.
#' @param psi Shared true efficacy-toxicity odds ratio.
#' @param dose Original ordered identifiers; reserve 0 for no recommendation.
#' @param dose_values Actual positive increasing dose values, aligned with dose.
#' @param scenario Scenario label.
#' @param n1 First-stage sample size per dose.
#' @param n2 Additional sample size per retained dose; single-stage enrolls n1+n2.
#' @param p_T_star Clinical toxicity boundary.
#' @param p_E_star Clinical efficacy boundary.
#' @param c_T2 Final toxicity exclusion threshold.
#' @param c_E2 Final efficacy exclusion threshold.
#' @param delta Normalized utility tolerance.
#' @param lambda Final comparison threshold.
#' @param borrowing_args Named arguments for dose_borrowing, including s,
#'   tau_init and tau_bounds; optional MCMC and optimization controls.
#' @param design "two_stage" or "single_stage".
#' @param c_T1 First-stage toxicity threshold, required for two_stage.
#' @param c_E1 First-stage efficacy threshold, required for two_stage.
#' @param lambda_L Lower interim comparison threshold, required for two_stage.
#' @param lambda_U Upper interim comparison threshold, required for two_stage.
#' @param utility Named utilities for p1 through p4.
#' @param seed Optional seed controlling patient generation and unseeded MCMC controls.
#' @param keep_fits Retain full posterior fits in stage results when TRUE.
#' @return Scenario and design, recommendation and original index (0 for none),
#'   per-dose and total enrollment, early-stop indicator, patient data, counts,
#'   true probabilities, and stage analyses. Explicit MCMC seeds in borrowing_args
#'   remain fixed; use NULL MCMC seeds for draws governed by seed.
single_trial <- function(p_T, p_E, psi, dose, dose_values, scenario, n1, n2,
    p_T_star, p_E_star, c_T2, c_E2, delta, lambda, borrowing_args,
    design = "two_stage", c_T1 = NULL, c_E1 = NULL, lambda_L = NULL,
    lambda_U = NULL, utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40),
    seed = NULL, keep_fits = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  prob <- calculate_outcome_probabilities(p_T, p_E, psi, scenario, dose)
  stages <- list()
  early_stop <- FALSE
  stage2_doses <- dose[FALSE]
  if (design == "single_stage") {
    patients <- simulate_patient_outcomes(prob, dose, n1 + n2, 1L, 0L)
    final <- stage2_behaviour(patients, prob, dose, dose_values,
        borrowing_args, p_T_star, p_E_star, c_T2, c_E2, delta, lambda, utility)
    stages$final <- final
  } else {
    patients <- simulate_patient_outcomes(prob, dose, n1, 1L, 0L)
    first <- stage1_behaviour(patients, prob, dose_values, borrowing_args,
        p_T_star, p_E_star, c_T1, c_E1, delta, lambda_L, lambda_U, utility)
    stages$interim <- first
    early_stop <- first$stop
    if (early_stop) {
      final <- first
    } else {
      stage2_doses <- first$retained_doses
      new_patients <- simulate_patient_outcomes(prob, first$retained_doses,
          n2, 2L, max(c(0L, patients$id)))
      patients <- rbind(patients, new_patients)
      final <- stage2_behaviour(patients, prob, first$retained_doses,
          dose_values, borrowing_args, p_T_star, p_E_star, c_T2, c_E2,
          delta, lambda, utility)
      stages$final <- final
    }
  }
  recommendation <- final$recommended_dose
  recommended_index <- if (length(final$retained_doses) == 0L) 0L else match(recommendation, dose)
  counts <- summarize_outcome_counts(patients, prob)
  if (!keep_fits) {
    stages <- lapply(stages, function(x) {
      x$fit <- NULL
      if (!is.null(x$comparison)) x$comparison$utility_draws <- NULL
      return(x)
    })
  }
  return(list(scenario = scenario, design = design, seed = seed,
      recommended_dose = recommendation, recommended_index = recommended_index,
      enrollment = data.frame(dose = dose, n = counts$n), total_n = sum(counts$n),
      stage2_doses = stage2_doses,
      early_stop = early_stop, stop_reason = final$reason,
      patients = patients, counts = counts, prob = prob, stages = stages))
}

# Load from the project root before calling single_trial or multi_trial:
# source("data/patients_simulation.R")
# source("design/borrowing/dose_borrowing.R")
# source("design/borrowing/posterior_estimation.R")
# source("design/borrowing/empirical_bayes.R")
# source("design/comprison/dose_comprison.R")
# source("design/trial/stage_behaviour.R")
# source("design/trial/single_trial.R")
# source("design/trial/multi_trial.R")
# All clinical thresholds and borrowing parameters are supplied by the researcher.
