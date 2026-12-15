#' Update the full-dose posterior and screen the current candidates
#' @param patients Cumulative patient records, including eliminated doses.
#' @param prob True probability table containing every original dose in order.
#' @param candidate_doses Original identifiers eligible for the current decision.
#' @param dose_values Actual positive increasing doses aligned with prob.
#' @param borrowing_args Named arguments for dose_borrowing, excluding counts and dose_values.
#' @param p_T_star Clinical upper toxicity boundary.
#' @param p_E_star Clinical lower efficacy boundary.
#' @param c_T Posterior toxicity exclusion threshold.
#' @param c_E Posterior efficacy exclusion threshold.
#' @return Full fit and counts, posterior marginal means and estimated global
#'   scales, screening table for all doses, and acceptable candidates.
.trial_update <- function(patients, prob, candidate_doses, dose_values,
    borrowing_args, p_T_star, p_E_star, c_T, c_E) {
  counts <- summarize_outcome_counts(patients, prob)
  fit <- do.call(dose_borrowing, c(list(counts = counts,
      dose_values = dose_values), borrowing_args))
  toxicity <- colMeans(fit$probability$p_T >= p_T_star)
  inefficacy <- colMeans(fit$probability$p_E <= p_E_star)
  eligible <- prob$dose %in% candidate_doses
  excluded_T <- toxicity > c_T
  excluded_E <- inefficacy > c_E
  acceptable <- eligible & !excluded_T & !excluded_E

  return(list(counts = counts, fit = fit,
      posterior_summary = data.frame(dose = prob$dose,
          p_T = colMeans(fit$probability$p_T),
          p_E = colMeans(fit$probability$p_E), row.names = NULL),
      borrowing_scales = c(tau_E = fit$tau_E, tau_T = fit$tau_T),
      screening = data.frame(dose = prob$dose, eligible = eligible,
          toxicity_probability = toxicity, inefficacy_probability = inefficacy,
          excluded_T = excluded_T, excluded_E = excluded_E,
          acceptable = acceptable, row.names = NULL),
      acceptable_doses = prob$dose[acceptable]))
}

#' Restrict only the comparison inputs to acceptable doses
#' @param fit Full posterior fit over every original dose.
#' @param doses Acceptable original dose identifiers in their original order.
#' @return Dose identifiers and matched posterior matrices for dose comparison.
.trial_comparison_fit <- function(fit, doses) {
  j <- match(doses, fit$dose)
  return(list(dose = fit$dose[j], probability = lapply(fit$probability,
      function(x) x[, j, drop = FALSE])))
}

#' Perform the first-stage analysis of a two-stage trial
#' @param patients First-stage cumulative patient records.
#' @param prob True probability table for all original doses.
#' @param dose_values Actual doses aligned with prob.
#' @param borrowing_args Named arguments for dose_borrowing.
#' @param p_T_star Clinical toxicity boundary.
#' @param p_E_star Clinical efficacy boundary.
#' @param c_T1 First-stage toxicity exclusion probability threshold.
#' @param c_E1 First-stage efficacy exclusion probability threshold.
#' @param delta Clinically acceptable normalized utility difference.
#' @param lambda_L Lower first-stage comparison threshold.
#' @param lambda_U Upper first-stage comparison threshold.
#' @param utility Named utilities p1 through p4 on the 0 to 100 scale.
#' @return Full posterior and screening results, comparison, retained doses,
#'   stop indicator, reason, and recommendation (0 for no recommendation).
stage1_behaviour <- function(patients, prob, dose_values, borrowing_args,
    p_T_star, p_E_star, c_T1, c_E1, delta, lambda_L, lambda_U,
    utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)) {
  result <- .trial_update(patients, prob, prob$dose, dose_values,
      borrowing_args, p_T_star, p_E_star, c_T1, c_E1)
  retained <- result$acceptable_doses
  result$comparison <- NULL
  reason <- if (length(retained) == 0L) "no_acceptable_dose" else "one_acceptable_dose"
  if (length(retained) > 1L) {
    # Use the existing boundary decisions: remove through each superior boundary
    # and retain through the first noninferior boundary.
    result$comparison <- dose_comprison_with_consider_region(
        .trial_comparison_fit(result$fit, retained), delta, lambda_L,
        lambda_U, utility)
    retained <- result$comparison$retained_dose
    reason <- if (length(retained) == 1L) "one_dose_after_comparison" else "continue"
  }
  result$retained_doses <- retained
  result$stop <- length(retained) <= 1L
  result$reason <- reason
  result$recommended_dose <- if (length(retained) == 1L) retained[1L] else 0
  return(result)
}

#' Perform final analysis for either a single-stage or two-stage trial
#' @param patients All cumulative patient records.
#' @param prob True probability table for all original doses.
#' @param candidate_doses Doses entering final analysis; all doses for single-stage trials.
#' @param dose_values Actual doses aligned with prob.
#' @param borrowing_args Named arguments for dose_borrowing.
#' @param p_T_star Clinical toxicity boundary.
#' @param p_E_star Clinical efficacy boundary.
#' @param c_T2 Final toxicity exclusion probability threshold.
#' @param c_E2 Final efficacy exclusion probability threshold.
#' @param delta Clinically acceptable normalized utility difference.
#' @param lambda Final comparison probability threshold.
#' @param utility Named utilities p1 through p4 on the 0 to 100 scale.
#' @return Full posterior, screening, comparison, acceptable doses and final recommendation.
stage2_behaviour <- function(patients, prob, candidate_doses, dose_values,
    borrowing_args, p_T_star, p_E_star, c_T2, c_E2, delta, lambda,
    utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)) {
  result <- .trial_update(patients, prob, candidate_doses, dose_values,
      borrowing_args, p_T_star, p_E_star, c_T2, c_E2)
  acceptable <- result$acceptable_doses
  result$comparison <- NULL
  recommendation <- if (length(acceptable) == 1L) acceptable[1L] else 0
  if (length(acceptable) > 1L) {
    result$comparison <- dose_comprision_without_consider_region(
        .trial_comparison_fit(result$fit, acceptable), delta, lambda, utility)
    recommendation <- result$comparison$recommended_dose
  }
  result$retained_doses <- acceptable
  result$stop <- TRUE
  result$reason <- if (length(acceptable) == 0L) "no_acceptable_dose" else "final_recommendation"
  result$recommended_dose <- recommendation
  return(result)
}
