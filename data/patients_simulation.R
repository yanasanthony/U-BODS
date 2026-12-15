#' Root-finding objective for the conditional efficacy probability
#' @param p_E0 Numeric scalar. Probability of efficacy conditional on no toxicity.
#' @param p_T Numeric scalar. True marginal probability of toxicity at the current dose.
#' @param p_E Numeric scalar. True marginal probability of efficacy at the current dose.
#' @param psi Numeric scalar. Fixed true efficacy-toxicity odds ratio shared across doses.
#' @return Numeric scalar. Difference between the implied and specified marginal efficacy probabilities.
marginal_efficacy_equation <- function(p_E0, p_T, p_E, psi) {
  # Compute psi*p_E0/(1-p_E0+psi*p_E0) on the logit scale to avoid overflow.
  return(p_T * stats::plogis(log(psi) + stats::qlogis(p_E0)) + (1 - p_T) * p_E0 - p_E)
}

#' Calculate outcome probabilities from marginal probabilities and a shared odds ratio
#' @param p_T Numeric vector. Vector of true marginal toxicity probabilities in dose order.
#' @param p_E Numeric vector. Vector of true marginal efficacy probabilities aligned with p_T.
#' @param psi Numeric scalar. Finite positive true efficacy-toxicity odds ratio shared across doses.
#' @param scenario Character scalar. Single scenario label supplied by the caller; does not determine probabilities.
#' @param dose Numeric or character vector. Unique original dose identifiers aligned with the probability vectors; explicitly supplied by the caller.
#' @return A data.frame of marginal, conditional, and four-category joint probabilities by dose.
calculate_outcome_probabilities <- function(p_T, p_E, psi, scenario, dose) {
  prob <- data.frame(scenario = rep(scenario, length(dose)),
      dose = dose, p_T = p_T, p_E = p_E, psi = rep(psi, length(dose)))
  prob$p_E0 <- numeric(length(dose))
  for (j in seq_along(dose)) {
    prob$p_E0[j] <- stats::uniroot(marginal_efficacy_equation,
        interval = c(0, 1), p_T = p_T[j], p_E = p_E[j], psi = psi, tol = 1e-12)$root
  }
  prob$p_E1 <- stats::plogis(log(psi) + stats::qlogis(prob$p_E0))
  prob$p1 <- prob$p_T * prob$p_E1
  prob$p2 <- (1 - prob$p_T) * prob$p_E0
  prob$p3 <- prob$p_T * (1 - prob$p_E1)
  prob$p4 <- (1 - prob$p_T) * (1 - prob$p_E0)
  rownames(prob) <- NULL

  return(prob)
}

#' Simulate new patient outcomes for one trial_stage using conditional Bernoulli sampling
#' @param prob Data.frame. Probability table returned by `calculate_outcome_probabilities` and shared across stages.
#' @param enrollment_doses Numeric or character vector. Original identifiers of doses enrolling patients; may be empty.
#' @param sample_size Numeric scalar. Nonnegative integer number of new patients per enrolling dose.
#' @param trial_stage Numeric scalar. Enrollment stage identifier.
#' @param id_offset Numeric scalar. Largest previously assigned patient identifier; zero if no patients have enrolled.
#' @return A patient-level data.frame containing id, scenario, dose, trial_stage, Y_E, Y_T, and z.
simulate_patient_outcomes <- function(prob, enrollment_doses, sample_size, trial_stage, id_offset) {
  dose <- rep(unique(enrollment_doses), each = sample_size)
  j <- match(dose, prob$dose)
  total <- length(dose)
  Y_T <- stats::rbinom(total, size = 1, prob = prob$p_T[j])
  p_E <- ifelse(Y_T == 1, prob$p_E1[j], prob$p_E0[j])
  Y_E <- stats::rbinom(total, size = 1, prob = p_E)
  # Categories z = 1,2,3,4 correspond to (E,T) = (1,1),(1,0),(0,1),(0,0), respectively.

  return(data.frame(id = id_offset + seq_len(total), scenario = prob$scenario[j],
      dose = dose, trial_stage = rep(trial_stage, total), Y_E = Y_E, Y_T = Y_T, z = 4L - 2L * Y_E - Y_T))
}

#' Summarize outcome counts for all original doses
#' @param patients Data.frame. Patient-level data frame, possibly with zero rows.
#' @param prob Data.frame. Probability table containing all original doses and their scenario labels.
#' @return A data.frame of n, x1 through x4, x_T, and x_E by dose, including zero counts for doses without patients.
summarize_outcome_counts <- function(patients, prob) {
  counts <- table(factor(patients$dose, levels = prob$dose), factor(patients$z, levels = seq_len(4)))

  return(data.frame(scenario = prob$scenario, dose = prob$dose, n = rowSums(counts), x1 = as.vector(counts[, 1]), x2 = as.vector(counts[, 2]),
      x3 = as.vector(counts[, 3]), x4 = as.vector(counts[, 4]), x_T = as.vector(counts[, 1] + counts[, 3]), x_E = as.vector(counts[, 1] + counts[, 2]), row.names = NULL))
}

#' Simulate first-stage patient data
#' @param p_T Numeric vector. Vector of true marginal toxicity probabilities in dose order.
#' @param p_E Numeric vector. Vector of true marginal efficacy probabilities aligned with p_T.
#' @param psi Numeric scalar. Fixed true odds ratio shared across all doses and both stages.
#' @param n Numeric scalar. Planned cumulative sample size per retained dose.
#' @param n1 Numeric scalar. First-stage sample size per dose.
#' @param scenario Character scalar. Single scenario label supplied by the caller.
#' @param dose Numeric or character vector. Unique original dose identifiers aligned with the probability vectors; explicitly supplied by the caller.
#' @return A named list containing prob, n, n1, patient-level D1, and dose-level counts_D1.
simulate_stage1_patients <- function(p_T, p_E, psi, n, n1, scenario, dose) {
  prob <- calculate_outcome_probabilities(p_T = p_T, p_E = p_E, psi = psi, scenario = scenario, dose = dose)
  D1 <- simulate_patient_outcomes(prob, prob$dose, n1, 1L, 0L)

  return(list(prob = prob, n = n, n1 = n1, D1 = D1, counts_D1 = summarize_outcome_counts(D1, prob)))
}

#' Simulate second-stage patients at retained doses and accumulate trial data
#' @param stage1 List. Complete first-stage result returned by `simulate_stage1_patients`.
#' @param retained_doses Numeric or character vector. Original dose identifiers retained by an external decision algorithm, e.g., c(1, 3).
#'   Use integer(0) for an empty set. Original dose identifiers are preserved.
#' @return A named list containing prob, sample sizes, retained doses, D1, new_patients, cumulative D2,
#'   and counts_D1, counts_new, and counts_D2. Patient identifiers are unique within a trial.
simulate_stage2_patients <- function(stage1, retained_doses) {
  prob <- stage1$prob
  D1 <- stage1$D1
  retained_doses <- unique(retained_doses)
  new_patients <- simulate_patient_outcomes(prob, retained_doses, stage1$n - stage1$n1, 2L, max(c(0, D1$id)))
  D2 <- rbind(D1, new_patients)

  return(list(prob = prob, n = stage1$n, n1 = stage1$n1, retained_doses = retained_doses, D1 = D1, new_patients = new_patients, D2 = D2,
      counts_D1 = stage1$counts_D1, counts_new = summarize_outcome_counts(new_patients, prob), counts_D2 = summarize_outcome_counts(D2, prob)))
}

# Example usage (parameters are specified by the researcher; sourcing only defines functions):
# Specify p_T, p_E, psi, n, n1, and dose_ids externally; align probabilities with dose_ids.
# first <- simulate_stage1_patients(p_T = p_T, p_E = p_E, psi = psi, n = n, n1 = n1, scenario = "custom_scenario", dose = dose_ids)
# retained_doses <- dose_ids[c(1, 3)]  # Example for at least three doses; determined by an external algorithm.
# second <- simulate_stage2_patients(first, retained_doses)
# second$D2
# second$counts_D2
# stopped <- simulate_stage2_patients(first, integer(0))
