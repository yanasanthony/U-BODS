#' Calculate posterior utility and dose-boundary probabilities
#' @param fit Posterior fit with the currently compared doses in increasing
#'   order. fit$probability$p1 through p4 are matched draw-by-dose matrices.
#' @param delta Clinically acceptable utility difference on the 0 to 1 scale.
#' @param utility Named utilities for p1 (toxic, effective), p2 (nontoxic,
#'   effective), p3 (toxic, ineffective), and p4 (nontoxic, ineffective).
#' @return Posterior utility draws and a probability for each internal
#'   boundary k = 1,...,J-1. pi[k] estimates Pr(max(U[(k+1):J]) -
#'   max(U[1:k]) <= delta | data). With one dose, pi is empty.
.dose_comprison_posterior <- function(fit, delta, utility) {
  outcomes <- c("p1", "p2", "p3", "p4")
  utility_draws <- Reduce(`+`, Map(`*`, fit$probability[outcomes], utility[outcomes])) / 100
  J <- length(fit$dose)
  pi <- vapply(seq_len(J - 1L), function(k) {
    lower <- apply(utility_draws[, seq_len(k), drop = FALSE], 1L, max)
    upper <- apply(utility_draws[, (k + 1L):J, drop = FALSE], 1L, max)
    mean(upper - lower <= delta)
  }, numeric(1))

  return(list(utility_draws = utility_draws, pi = pi))
}

#' Compare ordered doses with a consider region
#' @param fit Posterior fit with the currently compared doses in increasing
#'   order and matched p1 through p4 posterior matrices.
#' @param delta Clinically acceptable utility difference on the 0 to 1 scale.
#' @param lambda_L Lower posterior threshold for superiority.
#' @param lambda_U Upper posterior threshold for noninferiority; lambda_L < lambda_U.
#' @param utility Named utilities for p1, p2, p3, p4; defaults to the
#'   research-plan example.
#' @return Dose order, posterior utility draws, and a boundary data.frame
#'   containing k, pi and decision for every internal boundary. Also returns
#'   retained interval indices k_L:k_H and the corresponding doses. Indices
#'   refer to the currently compared dose set. With one dose, boundary is empty.
dose_comprison_with_consider_region <- function(fit, delta, lambda_L, lambda_U,
    utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)) {
  posterior <- .dose_comprison_posterior(fit, delta, utility)
  J <- length(fit$dose)
  k <- seq_len(J - 1L)
  pi <- posterior$pi
  superior <- pi <= lambda_L
  noninferior <- pi >= lambda_U
  decision <- ifelse(superior, "superiority",
      ifelse(noninferior, "noninferiority", "consider"))
  k_L <- max(c(0L, k[superior])) + 1L
  k_H <- min(c(J, k[noninferior]))

  return(list(dose = fit$dose, utility = utility, delta = delta,
      utility_draws = posterior$utility_draws,
      boundary = data.frame(k = k, pi = pi, decision = decision),
      k_L = k_L, k_H = k_H, retained_dose = fit$dose[k_L:k_H]))
}

#' Compare ordered doses without a consider region
#' @param fit Posterior fit with the currently compared doses in increasing
#'   order and matched p1 through p4 posterior matrices.
#' @param delta Clinically acceptable utility difference on the 0 to 1 scale.
#' @param lambda Single posterior threshold. pi = lambda is noninferiority.
#' @param utility Named utilities for p1, p2, p3, p4; defaults to the
#'   research-plan example.
#' @return Dose order, posterior utility draws, and a boundary data.frame
#'   containing k, pi and decision for every internal boundary. Also returns
#'   singleton indices k_L = k_H, its dose, and recommended_index and
#'   recommended_dose. Indices refer to the currently compared dose set.
#'   With one dose, boundary is empty and that dose is recommended.
dose_comprision_without_consider_region <- function(fit, delta, lambda,
    utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)) {
  posterior <- .dose_comprison_posterior(fit, delta, utility)
  J <- length(fit$dose)
  k <- seq_len(J - 1L)
  pi <- posterior$pi
  superior <- pi < lambda
  noninferior <- pi >= lambda
  decision <- ifelse(superior, "superiority", "noninferiority")
  k_L <- max(c(0L, k[superior])) + 1L
  k_H <- min(c(J, k[noninferior]))

  return(list(dose = fit$dose, utility = utility, delta = delta,
      utility_draws = posterior$utility_draws,
      boundary = data.frame(k = k, pi = pi, decision = decision),
      k_L = k_L, k_H = k_H, retained_dose = fit$dose[k_L:k_H],
      recommended_index = k_L, recommended_dose = fit$dose[k_L]))
}
