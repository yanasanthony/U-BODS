#' Estimate one borrowing scale using SQUAREM-accelerated Monte Carlo EM
#' @param counts Joint counts in original dose order.
#' @param h Positive log2 dose gaps.
#' @param prior Initial logit-normal prior moments.
#' @param endpoint Either "E" or "T".
#' @param tau_init Positive initial scale.
#' @param tau_bounds Positive increasing numerical search bounds.
#' @param control Stan controls. One fixed seed and init=0 define the entire mapping.
#' @param max_iter SQUAREM fixed-point evaluation budget; internal steps may exceed it.
#' @param tolerance SQUAREM tolerance on the log-scale fixed-point residual.
#' @param root_tolerance Root tolerance on the log scale.
#' @param squarem_control Additional SQUAREM controls; tolerance and max_iter take precedence.
#' @return Scale, evaluation history, seed, boundary, package result and residual.
#'   Common random numbers reduce mapping noise. Finite MCMC and projection give
#'   an approximate bounded fixed point, without exact EM likelihood guarantees.
#'   SQUAREM convergence does not establish MCMC convergence or an ML optimum.
borrowing_estimate_scale <- function(counts, h, prior, endpoint, tau_init,
    tau_bounds, control, max_iter, tolerance, root_tolerance, squarem_control = list()) {
  K <- nrow(counts) - 1L
  history <- list()
  seed <- borrowing_seed(control$seed)
  control$seed <- seed
  empty_history <- data.frame(evaluation = integer(), tau_input = numeric(),
      tau_old = numeric(), tau_new = numeric(), log_change = numeric(), boundary = character())
  if (K == 0L) {

    return(list(tau = tau_init, history = empty_history, seed = seed, boundary = "none", status = "no_adjacent_doses",
        convergence = NA, fpevals = 0L, residual = NA_real_, squarem = NULL))
  }
  bounds <- log(tau_bounds)
  project <- function(x) pmin(bounds[2], pmax(bounds[1], x))
  fixpt <- function(par) {
    old <- project(par)
    sampled <- borrowing_sample( borrowing_component(counts, h, prior, exp(old), endpoint), control)
    log_local <- sampled$log_local
    objective <- function(log_tau) {
      sum(colMeans(stats::plogis(2 * (log_tau - log_local)))) - K / 2
    }
    boundary <- "none"
    if (objective(bounds[1]) >= 0) {
      updated <- bounds[1]
      boundary <- "lower"
    } else if (objective(bounds[2]) <= 0) {
      updated <- bounds[2]
      boundary <- "upper"
    } else {
      updated <- stats::uniroot(objective, interval = bounds, tol = root_tolerance)$root
    }
    evaluation <- length(history) + 1L
    history[[evaluation]] <<- data.frame(evaluation = evaluation,
        tau_input = exp(par), tau_old = exp(old), tau_new = exp(updated),
        log_change = abs(updated - old), boundary = boundary)

    return(updated)
  }
  settings <- utils::modifyList(squarem_control, list(tol = tolerance, maxiter = max_iter))
  accelerated <- SQUAREM::squarem(par = project(log(tau_init)), fixptfn = fixpt, control = settings)
  final <- project(accelerated$par)
  # One additional evaluation reports the residual at the actual returned scale.
  package_evaluations <- length(history)
  residual <- fixpt(final) - final
  boundary <- if (final <= bounds[1]) "lower" else if (final >= bounds[2]) "upper" else "none"
  convergence <- accelerated$convergence
  converged <- if (is.logical(convergence)) {
    isTRUE(convergence)
  } else {
    isTRUE(convergence == 0)
  }
  status <- if (boundary != "none") {
    "search_boundary"
  } else if (converged && abs(residual) <= tolerance) {
    "squarem_tolerance"
  } else if (converged) {
    "residual_above_tolerance"
  } else {
    "squarem_budget_or_failure"
  }

  return(list(tau = exp(final), history = do.call(rbind, history), seed = seed,
      boundary = boundary, status = status, convergence = convergence,
      fpevals = accelerated$fpevals, mapping_evaluations = package_evaluations,
      residual_evaluations = 1L, residual = residual, squarem = accelerated, squarem_control = settings))
}

#' Estimate efficacy and toxicity borrowing scales
#' @param counts All original dose rows with x1,...,x4.
#' @param dose_values Actual positive increasing doses aligned with counts.
#' @param s Four positive Dirichlet calibration parameters.
#' @param tau_init Named initial scales with E and T entries.
#' @param tau_bounds List of positive increasing bounds for E and T.
#' @param control Stan controls for Monte Carlo expectations.
#' @param max_iter SQUAREM fixed-point evaluation budget per component.
#' @param tolerance SQUAREM fixed-point residual tolerance.
#' @param root_tolerance Log-scale root tolerance.
#' @param squarem_control Additional SQUAREM controls.
#' @return Estimates and numerical controls, preserving the existing metadata layout.
empirical_bayes <- function(counts, dose_values, s, tau_init, tau_bounds,
    control = borrowing_mcmc_control(draws = 500L, warmup = 500L),
    max_iter = 30L, tolerance = 0.01, root_tolerance = 1e-6, squarem_control = list()) {
  h <- diff(log2(dose_values))
  prior <- borrowing_prior(s)
  base_seed <- borrowing_seed(control$seed)
  estimates <- lapply(c("E", "T"), function(endpoint) {
    endpoint_control <- control
    endpoint_control$seed <- borrowing_seed(base_seed, if (endpoint == "E") 0L else 1L)
    borrowing_estimate_scale(counts, h, prior, endpoint, tau_init[[endpoint]], tau_bounds[[endpoint]], endpoint_control,
        max_iter, tolerance, root_tolerance, squarem_control)
  })
  names(estimates) <- c("E", "T")

  return(list(estimates = estimates, tau_init = tau_init, tau_bounds = tau_bounds,
      control = control, max_iter = max_iter, tolerance = tolerance,
      root_tolerance = root_tolerance, squarem_control = squarem_control))
}
