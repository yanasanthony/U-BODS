#' Match initial logit-normal priors to Beta logit moments
#' @param s Four positive Dirichlet parameters in outcome order x1,...,x4.
#' @return Initial means and variances for toxicity and efficacy.
borrowing_prior <- function(s) {
  a <- s[1] + s[3]
  b <- s[2] + s[4]

  return(list(mu_T = digamma(a) - digamma(b), var_T = trigamma(a) + trigamma(b), mu_E = digamma(s[2]) - digamma(s[4]),
      var_E = trigamma(s[2]) + trigamma(s[4])))
}

#' Fit the empirical-Bayes between-dose borrowing model
#' @param counts All original dose rows with dose and x1,...,x4.
#' @param dose_values Actual positive increasing doses aligned with counts.
#' @param s Four positive Dirichlet calibration parameters.
#' @param tau_init Named initial scales c(E = ..., T = ...).
#' @param tau_bounds List of numerical search bounds for E and T.
#' @param eb_control Stan controls for empirical-Bayes expectations.
#' @param posterior_control Stan controls for fresh final posterior sampling.
#' @param max_iter SQUAREM fixed-point evaluation budget per endpoint.
#' @param tolerance SQUAREM fixed-point residual tolerance.
#' @param root_tolerance Numerical root tolerance on the log scale.
#' @param squarem_control Additional SQUAREM controls; max_iter/tolerance take precedence.
#' @return Final posterior output with empirical-Bayes histories and package results.
#'   Package convergence concerns the bounded approximate mapping, not MCMC
#'   convergence or global maximum likelihood. Final posterior seeds are distinct
#'   from the two fixed seeds used by empirical-Bayes mappings.
dose_borrowing <- function(counts, dose_values, s, tau_init, tau_bounds,
    eb_control = borrowing_mcmc_control(draws = 500L, warmup = 500L),
    posterior_control = borrowing_mcmc_control(), max_iter = 30L,
    tolerance = 0.01, root_tolerance = 1e-6, squarem_control = list()) {
  eb <- empirical_bayes(counts, dose_values, s, tau_init, tau_bounds,
      control = eb_control, max_iter = max_iter, tolerance = tolerance,
      root_tolerance = root_tolerance, squarem_control = squarem_control)
  final_control <- posterior_control
  seed <- borrowing_seed(final_control$seed)
  em_seeds <- c(eb$estimates$E$seed, eb$estimates$T$seed)
  while (any(c(seed, borrowing_seed(seed, 1L)) %in% em_seeds)) {
    seed <- borrowing_seed(seed, 2L)
  }
  final_control$seed <- seed
  result <- dose_borrowing_fixed(counts, dose_values, s, eb$estimates$E$tau, eb$estimates$T$tau, final_control)
  result$control <- posterior_control
  result$empirical_bayes <- eb

  return(result)
}

#' Calculate dose-averaged accuracy separately for each posterior fit
#' @param fits One result from dose_borrowing() or dose_borrowing_fixed(), or a
#'   nonempty list of such results with identical original dose order.
#' @param true_p_T True marginal toxicity probabilities aligned with fit$dose.
#' @param true_p_E True marginal efficacy probabilities aligned with fit$dose.
#' @return List of by_dose and overall data.frames indexed by fit_index. For each
#'   fit and endpoint, average_bias and average_mse average posterior-mean errors
#'   and squared errors across doses. Multiple fits are evaluated separately.
borrowing_accuracy <- function(fits, true_p_T, true_p_E) {
  if (!is.null(fits$probability)) fits <- list(fits)
  dose <- fits[[1]]$dose
  J <- length(dose)
  if (length(true_p_T) != J || length(true_p_E) != J) stop("Truth vectors must align with fit$dose.")
  truth <- cbind(p_T = true_p_T, p_E = true_p_E)
  by_dose <- overall <- vector("list", length(fits))
  for (r in seq_along(fits)) {
    fit <- fits[[r]]
    if (!identical(fit$dose, dose) ||
        !identical(colnames(fit$probability$p_T), as.character(dose)) ||
        !identical(colnames(fit$probability$p_E), as.character(dose))) {
      stop("Every fit must have the same dose order and probability columns.")
    }
    estimate <- cbind(colMeans(fit$probability$p_T), colMeans(fit$probability$p_E))
    error <- estimate - truth
    by_dose[[r]] <- data.frame(fit_index = r, dose = rep(dose, times = 2L),
        endpoint = rep(c("p_T", "p_E"), each = J), true_probability = as.vector(truth),
        mean_estimate = as.vector(estimate), bias = as.vector(error),
        squared_error = as.vector(error^2), row.names = NULL)
    overall[[r]] <- data.frame(fit_index = r, endpoint = c("p_T", "p_E"),
        average_bias = colMeans(error), average_mse = colMeans(error^2), doses = J, row.names = NULL)
  }

  return(list(by_dose = do.call(rbind, by_dose), overall = do.call(rbind, overall)))
}

# Requires preinstalled SQUAREM, rstan and a working C++ toolchain.
# source("design/borrowing/dose_borrowing.R")
# source("design/borrowing/posterior_estimation.R")
# source("design/borrowing/empirical_bayes.R")
# Stan models compile lazily; copied sources and caches use design/borrowing/stan.
# Optional precompilation: borrowing_stan_model("E"); borrowing_stan_model("T")
# fit <- dose_borrowing(first$counts_D1, dose_values, s,
#     tau_init = tau_init, tau_bounds = tau_bounds)
# fit$probability$p_E
# fit$empirical_bayes$estimates
# fit$diagnostics
