#' Simulate repeated trials for one scenario and one design
#' @param nsim Positive number of independent trial repetitions.
#' @param trial_args Named arguments to single_trial, excluding seed and keep_fits.
#' @param seed Optional master seed used to generate distinct per-trial seeds.
#' @param keep_trials Retain complete single-trial results when TRUE.
#' @param keep_fits Retain full posterior fits when keep_trials is also TRUE.
#' @param delta_0 Optional noninferiority margin defining boundary null scenarios.
#' @param delta_1 Optional superiority margin defining boundary alternative scenarios.
#'   These calibration margins are distinct from trial_args$delta. Supply
#'   delta_0 < delta_1 to separate null and alternative utility regions.
#' @return Replicate records and seeds, recommendation frequency including 0,
#'   dose-level enrollment means and SDs, overall enrollment and early-stop
#'   summaries with Monte Carlo standard errors, truth, selection performance,
#'   patient allocation, interim dose elimination, posterior estimates and scales,
#'   and optional trial results. Truth uses p_T < p_T_star and p_E > p_E_star;
#'   the true OBD is the lowest acceptable dose within delta of the largest
#'   acceptable utility. Higher/lower errors exclude no recommendation and are
#'   NA when no true OBD exists. Allocation is the mean within-trial proportion.
#'   Interim summaries are unconditional across two-stage repetitions; early
#'   stops contribute zero second-stage doses. Single-stage interim metrics are NA.
#'   boundary_performance reports q_k = Pr(D > k), k = 0,...,J-1, with D the
#'   original recommended index and D = 0 for no recommendation. alpha and power
#'   are scenario-specific empirical rates only where the corresponding null or
#'   alternative holds. Formal worst-case alpha and power require maxima/minima
#'   across prespecified scenario classes and are not estimated from one scenario.
#'   Boundary utility differences use all original doses in each group; true
#'   acceptability is evaluated separately. Without calibration margins, only
#'   hypotheses established by a group having no acceptable dose are classified.
#'   posterior_estimates and borrowing_scales use terminal analyses for all trials;
#'   final rows are conditional on reaching final analysis, with n_trials reported.
#'   Errors propagate to the caller; failed trials are not counted as no recommendation.
multi_trial <- function(nsim, trial_args, seed = NULL, keep_trials = FALSE,
    keep_fits = FALSE, delta_0 = NULL, delta_1 = NULL) {
  if (!is.null(seed)) set.seed(seed)
  seeds <- sample.int(.Machine$integer.max - 1L, nsim, replace = FALSE)
  dose <- trial_args$dose
  J <- length(dose)
  design <- if (is.null(trial_args$design)) "two_stage" else trial_args$design
  utility <- trial_args$utility
  if (is.null(utility)) utility <- c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)
  prob <- calculate_outcome_probabilities(trial_args$p_T, trial_args$p_E,
      trial_args$psi, trial_args$scenario, dose)
  true_utility <- as.vector(as.matrix(prob[, c("p1", "p2", "p3", "p4")]) %*%
      utility[c("p1", "p2", "p3", "p4")] / 100)
  true_acceptable <- prob$p_T < trial_args$p_T_star & prob$p_E > trial_args$p_E_star
  acceptable_index <- which(true_acceptable)
  true_obd_index <- if (length(acceptable_index)) {
    acceptable_index[which(true_utility[acceptable_index] >=
        max(true_utility[acceptable_index]) - trial_args$delta)[1L]]
  } else 0L
  true_obd <- if (true_obd_index > 0L) dose[true_obd_index] else 0
  records <- vector("list", nsim)
  posterior_records <- scale_records <- vector("list", nsim)
  enrollment <- matrix(0, nrow = nsim, ncol = length(dose),
      dimnames = list(NULL, as.character(dose)))
  stage2_entry <- matrix(FALSE, nrow = nsim, ncol = length(dose),
      dimnames = list(NULL, as.character(dose)))
  trials <- if (keep_trials) vector("list", nsim) else NULL
  for (i in seq_len(nsim)) {
    trial <- do.call(single_trial, c(trial_args,
        list(seed = seeds[i], keep_fits = keep_trials && keep_fits)))
    selected <- trial$recommended_index
    has_obd <- true_obd_index > 0L
    lower_removed <- upper_removed <- retained_n <- NA_real_
    early_selected <- early_correct <- NA
    if (design == "two_stage") {
      interim <- trial$stages$interim
      removed <- which(dose %in% setdiff(interim$acceptable_doses, interim$retained_doses))
      lower_removed <- if (has_obd) sum(removed < true_obd_index) else NA_real_
      upper_removed <- if (has_obd) sum(removed > true_obd_index) else NA_real_
      retained_n <- length(trial$stage2_doses)
      early_selected <- trial$early_stop && selected > 0L
      early_correct <- if (has_obd) early_selected && selected == true_obd_index else NA
    }
    terminal <- if (is.null(trial$stages$final)) trial$stages$interim else trial$stages$final
    analyses <- c(trial$stages, list(terminal = terminal))
    posterior_records[[i]] <- do.call(rbind, lapply(names(analyses), function(stage) {
      estimates <- analyses[[stage]]$posterior_summary
      return(data.frame(replicate = i, analysis = stage, dose = estimates$dose,
          p_T = estimates$p_T, p_E = estimates$p_E, row.names = NULL))
    }))
    scale_records[[i]] <- do.call(rbind, lapply(names(analyses), function(stage) {
      scales <- analyses[[stage]]$borrowing_scales
      return(data.frame(replicate = i, analysis = stage,
          tau_E = unname(scales["tau_E"]), tau_T = unname(scales["tau_T"])))
    }))
    records[[i]] <- data.frame(replicate = i, seed = seeds[i],
        recommended_index = trial$recommended_index,
        recommended_dose = trial$recommended_dose, total_n = trial$total_n,
        early_stop = trial$early_stop, stop_reason = trial$stop_reason,
        correct_selection = selected == true_obd_index,
        above_obd = if (has_obd) selected > true_obd_index else NA,
        below_obd = if (has_obd) selected > 0L && selected < true_obd_index else NA,
        no_recommendation = selected == 0L,
        obd_allocation = if (has_obd) trial$enrollment$n[true_obd_index] / trial$total_n else NA_real_,
        above_obd_allocation = if (has_obd) sum(trial$enrollment$n[seq_len(J) > true_obd_index]) / trial$total_n else NA_real_,
        early_single_selection = early_selected, early_correct_selection = early_correct,
        lower_removed = lower_removed, upper_removed = upper_removed,
        stage2_retained_n = retained_n)
    enrollment[i, ] <- trial$enrollment$n
    stage2_entry[i, ] <- dose %in% trial$stage2_doses
    if (keep_trials) trials[[i]] <- trial
  }
  records <- do.call(rbind, records)
  posterior_records <- do.call(rbind, posterior_records)
  scale_records <- do.call(rbind, scale_records)
  frequencies <- tabulate(records$recommended_index + 1L, nbins = length(dose) + 1L)
  selection <- frequencies / nsim
  early_stop_probability <- mean(records$early_stop)
  posterior_summary <- do.call(rbind, lapply(unique(posterior_records$analysis), function(stage) {
    do.call(rbind, lapply(seq_len(J), function(j) {
      rows <- posterior_records[posterior_records$analysis == stage & posterior_records$dose == dose[j], ]
      data.frame(analysis = stage, dose = dose[j], n_trials = nrow(rows),
          true_p_T = prob$p_T[j], true_p_E = prob$p_E[j],
          mean_p_T = mean(rows$p_T), mean_p_E = mean(rows$p_E),
          mcse_p_T = stats::sd(rows$p_T) / sqrt(nrow(rows)),
          mcse_p_E = stats::sd(rows$p_E) / sqrt(nrow(rows)))
    }))
  }))
  scale_summary <- do.call(rbind, lapply(unique(scale_records$analysis), function(stage) {
    rows <- scale_records[scale_records$analysis == stage, ]
    data.frame(analysis = stage, n_trials = nrow(rows),
        mean_tau_E = mean(rows$tau_E), mean_tau_T = mean(rows$tau_T),
        mcse_tau_E = stats::sd(rows$tau_E) / sqrt(nrow(rows)),
        mcse_tau_T = stats::sd(rows$tau_T) / sqrt(nrow(rows)))
  }))
  boundary_performance <- do.call(rbind, lapply(0:(J - 1L), function(k) {
    event <- records$recommended_index > k
    q <- mean(event)
    gap <- NA_real_
    if (k == 0L) {
      null <- !any(true_acceptable)
      alternative <- any(true_acceptable)
      low_acceptable <- NA
      high_acceptable <- any(true_acceptable)
    } else {
      low <- seq_len(k)
      high <- (k + 1L):J
      low_acceptable <- any(true_acceptable[low])
      high_acceptable <- any(true_acceptable[high])
      gap <- max(true_utility[high]) - max(true_utility[low])
      null <- if (!low_acceptable) FALSE else if (!high_acceptable) TRUE else {
        if (is.null(delta_0)) NA else gap <= delta_0
      }
      alternative <- if (!high_acceptable) FALSE else if (!low_acceptable) TRUE else {
        if (is.null(delta_1)) NA else gap >= delta_1
      }
    }
    standard_error <- sqrt(q * (1 - q) / nsim)
    data.frame(k = k, q = q, mcse = standard_error,
        utility_gap = gap, low_has_acceptable = low_acceptable,
        high_has_acceptable = high_acceptable, null_holds = null,
        alternative_holds = alternative,
        alpha = if (isTRUE(null)) q else NA_real_,
        alpha_mcse = if (isTRUE(null)) standard_error else NA_real_,
        power = if (isTRUE(alternative)) q else NA_real_,
        power_mcse = if (isTRUE(alternative)) standard_error else NA_real_)
  }))
  return(list(scenario = trial_args$scenario,
      design = design,
      nsim = nsim, seed = seed, seeds = seeds, trial_args = trial_args,
      replicates = records, enrollment = enrollment,
      truth = list(obd = true_obd, obd_index = true_obd_index,
          by_dose = data.frame(dose = dose, p_T = prob$p_T, p_E = prob$p_E,
              utility = true_utility, acceptable = true_acceptable)),
      selection_performance = .trial_metric_summary(records,
          c("correct_selection", "above_obd", "below_obd", "no_recommendation"), TRUE),
      allocation = .trial_metric_summary(records,
          c("obd_allocation", "above_obd_allocation")),
      interim_performance = .trial_metric_summary(records,
          c("early_single_selection", "early_correct_selection"), TRUE),
      interim_elimination = .trial_metric_summary(records,
          c("lower_removed", "upper_removed", "stage2_retained_n")),
      posterior_estimates = posterior_summary, borrowing_scales = scale_summary,
      posterior_replicates = posterior_records, scale_replicates = scale_records,
      calibration_margins = list(delta_0 = delta_0, delta_1 = delta_1),
      boundary_performance = boundary_performance,
      selection = data.frame(dose_index = 0:length(dose),
          dose = c(0, dose), frequency = frequencies, probability = selection,
          mcse = sqrt(selection * (1 - selection) / nsim)),
      enrollment_summary = data.frame(dose = dose, mean_n = colMeans(enrollment),
          sd_n = apply(enrollment, 2L, stats::sd),
          mcse = apply(enrollment, 2L, stats::sd) / sqrt(nsim)),
      stage2_entry = data.frame(dose = dose, probability = colMeans(stage2_entry),
          mcse = sqrt(colMeans(stage2_entry) * (1 - colMeans(stage2_entry)) / nsim)),
      overall = data.frame(mean_total_n = mean(records$total_n),
          sd_total_n = stats::sd(records$total_n),
          total_n_mcse = stats::sd(records$total_n) / sqrt(nsim),
          early_stop_probability = early_stop_probability,
          early_stop_mcse = sqrt(early_stop_probability * (1 - early_stop_probability) / nsim)),
      trials = trials))
}

#' Summarize per-trial operating characteristics
#' @param records Replicate-level data frame.
#' @param metrics Names of numeric or logical operating-characteristic columns.
#' @param binary Use binomial Monte Carlo standard errors when TRUE.
#' @return Metric names, number of defined observations, means, and MCSEs.
.trial_metric_summary <- function(records, metrics, binary = FALSE) {
  return(do.call(rbind, lapply(metrics, function(metric) {
    values <- records[[metric]]
    values <- values[!is.na(values)]
    n <- length(values)
    estimate <- if (n) mean(values) else NA_real_
    mcse <- if (n == 0L) NA_real_ else if (binary) {
      sqrt(estimate * (1 - estimate) / n)
    } else stats::sd(values) / sqrt(n)
    data.frame(metric = metric, n_trials = n, estimate = estimate, mcse = mcse)
  })))
}
