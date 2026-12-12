#' Load a Stan model with process-local and disk compilation caches
#' @param endpoint Either "E" or "T".
#' @param model_dir Directory of the two formal Stan sources.
#' @param cache_dir Directory for copied sources and Stan compilation artifacts.
#' @param recompile Force recompilation when TRUE.
#' @return Compiled stanmodel. Requires an installed rstan and C++ toolchain.
borrowing_stan_model <- local({
  cached <- new.env(parent = emptyenv())
  function(endpoint, model_dir = "design/borrowing", cache_dir = "design/borrowing/stan", recompile = FALSE) {
    filename <- if (endpoint == "E") "posterior_efficacy.stan" else "posterior_toxicity.stan"
    source_file <- normalizePath(file.path(model_dir, filename), mustWork = TRUE)
    code <- paste(readLines(source_file, warn = FALSE), collapse = "\n")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    cache_dir <- normalizePath(cache_dir, mustWork = TRUE)
    key <- paste(source_file, cache_dir, sep = "\n")
    previous <- cached[[key]]
    if (!recompile && !is.null(previous) && identical(previous$code, code)) {

      return(previous$model)
    }
    cache_file <- file.path(cache_dir, filename)
    old_code <- if (file.exists(cache_file)) {
      paste(readLines(cache_file, warn = FALSE), collapse = "\n")
    } else NULL
    if (!identical(old_code, code)) writeLines(code, cache_file)
    model <- if (recompile) {
      translated <- rstan::stanc(file = cache_file)
      rstan::stan_model(file = cache_file, stanc_ret = translated, auto_write = TRUE)
    } else {
      rstan::stan_model(file = cache_file, auto_write = TRUE)
    }
    cached[[key]] <- list(code = code, model = model)

    return(model)
  }
})

#' Set numerical controls for Stan NUTS sampling
#' @param draws Retained draws per chain.
#' @param warmup Discarded warmup iterations per chain.
#' @param chains Number of chains.
#' @param thin Iterations between retained draws.
#' @param cores Maximum parallel chains.
#' @param seed Optional integer seed; NULL draws a seed from the caller's R RNG.
#' @param adapt_delta NUTS target acceptance probability.
#' @param max_treedepth Maximum NUTS tree depth.
#' @param refresh Stan progress refresh interval.
#' @return Sampling controls. Initialization is fixed at zero on unconstrained scales.
borrowing_mcmc_control <- function(draws = 1000L, warmup = 1000L, chains = 4L, thin = 1L, cores = 1L, seed = NULL,
    adapt_delta = 0.9, max_treedepth = 12L, refresh = 0L) {

  return(list(draws = draws, warmup = warmup, chains = chains, thin = thin,
      cores = cores, seed = seed, adapt_delta = adapt_delta, max_treedepth = max_treedepth, refresh = refresh))
}

#' Obtain a reproducible seed for a specified sampling stream
#' @param seed Optional base seed.
#' @param offset Nonnegative stream offset.
#' @return Positive seed supported by Stan.
borrowing_seed <- function(seed = NULL, offset = 0L) {
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max - 1L, 1L)

  return(as.integer((as.double(seed) - 1 + offset) %% (.Machine$integer.max - 1) + 1))
}

#' Prepare an independent posterior component for Stan
#' @param counts Joint counts x1,...,x4 in original dose order.
#' @param h Positive log2 dose gaps.
#' @param prior Initial logit-normal prior moments.
#' @param tau Positive half-Cauchy scale.
#' @param endpoint Either "E" or "T".
#' @return Component name and Stan data.
borrowing_component <- function(counts, h, prior, tau, endpoint) {
  mu <- if (endpoint == "T") prior$mu_T else prior$mu_E
  variance <- if (endpoint == "T") prior$var_T else prior$var_E

  return(list(endpoint = endpoint, data = list(J = nrow(counts), h = h,
      x1 = as.integer(counts$x1), x2 = as.integer(counts$x2), x3 = as.integer(counts$x3), x4 = as.integer(counts$x4),
      mu = mu, sigma = sqrt(variance), tau = tau)))
}

#' Draw an independent posterior component with Stan NUTS
#' @param model Output of borrowing_component.
#' @param control Output of borrowing_mcmc_control.
#' @return Theta and local-scale draws in chain-major order, chain/draw identifiers,
#'   efficacy eta when applicable, stanfit, seed and sampler diagnostics.
borrowing_sample <- function(model, control) {
  seed <- borrowing_seed(control$seed)
  fit <- rstan::sampling(borrowing_stan_model(model$endpoint),
      data = model$data, chains = control$chains, cores = control$cores,
      iter = control$warmup + control$draws * control$thin,
      warmup = control$warmup, thin = control$thin, seed = seed, init = 0,
      refresh = control$refresh, sample_file = NULL, diagnostic_file = NULL,
      control = list(adapt_delta = control$adapt_delta, max_treedepth = control$max_treedepth))
  array <- rstan::extract(fit, permuted = FALSE, inc_warmup = FALSE)
  parameter_names <- dimnames(array)[[3]]
  samples <- matrix(array, nrow = dim(array)[1] * dim(array)[2],
      ncol = dim(array)[3], dimnames = list(NULL, parameter_names))
  J <- model$data$J
  theta <- samples[, paste0("theta[", seq_len(J), "]"), drop = FALSE]
  local_name <- if (model$endpoint == "T") "omega" else "v"
  local_columns <- if (J > 1L) paste0(local_name, "[", seq_len(J - 1L), "]") else character()
  log_local <- log(samples[, local_columns, drop = FALSE])
  eta <- if (model$endpoint == "E") samples[, "eta"] else NULL
  sampler <- rstan::get_sampler_params(fit, inc_warmup = FALSE)

  return(list(theta = theta, log_local = log_local, eta = eta,
      chain = rep(seq_len(dim(array)[2]), each = dim(array)[1]),
      draw = rep(seq_len(dim(array)[1]), times = dim(array)[2]), stanfit = fit, seed = seed,
      diagnostics = list(summary = rstan::summary(fit)$summary, sampler_params = sampler,
          divergences = vapply(sampler, function(x) sum(x[, "divergent__"]), numeric(1)),
          treedepth_hits = vapply(sampler, function(x) {
            sum(x[, "treedepth__"] >= control$max_treedepth)
          }, numeric(1)))))
}

#' Fit borrowing posteriors at fixed global scales
#' @param counts All original dose rows with dose and x1,...,x4.
#' @param dose_values Actual positive increasing doses aligned with counts.
#' @param s Four positive Dirichlet calibration parameters.
#' @param tau_E Positive efficacy half-Cauchy scale.
#' @param tau_T Positive toxicity half-Cauchy scale.
#' @param control Stan sampling controls; endpoint streams use distinct seeds.
#' @return Probability and latent draws, identifiers, scales, controls, fits and diagnostics.
dose_borrowing_fixed <- function(counts, dose_values, s, tau_E, tau_T, control = borrowing_mcmc_control()) {
  h <- diff(log2(dose_values))
  prior <- borrowing_prior(s)
  base_seed <- borrowing_seed(control$seed)
  control_T <- control_E <- control
  control_T$seed <- base_seed
  control_E$seed <- borrowing_seed(base_seed, 1L)
  T <- borrowing_sample(borrowing_component(counts, h, prior, tau_T, "T"), control_T)
  E <- borrowing_sample(borrowing_component(counts, h, prior, tau_E, "E"), control_E)
  p_T <- stats::plogis(T$theta)
  p_E0 <- stats::plogis(E$theta)
  p_E1 <- stats::plogis(E$theta + E$eta)
  p1 <- p_T * p_E1
  p2 <- (1 - p_T) * p_E0
  probability <- list(p_T = p_T, p_E0 = p_E0, p_E1 = p_E1, p_E = p1 + p2, p1 = p1, p2 = p2,
      p3 = p_T * (1 - p_E1), p4 = (1 - p_T) * (1 - p_E0))
  probability <- lapply(probability, function(x) {
    colnames(x) <- as.character(counts$dose)

    return(x)
  })

  return(list(dose = counts$dose, dose_values = dose_values, counts = counts,
      h = h, prior = prior, s = s, tau_E = tau_E, tau_T = tau_T,
      probability = probability, theta_T = T$theta, theta_E = E$theta,
      eta = E$eta, psi = exp(E$eta), log_omega = T$log_local,
      log_v = E$log_local, chain = T$chain, draw = T$draw, control = control, seeds = c(T = T$seed, E = E$seed),
      stanfit = list(T = T$stanfit, E = E$stanfit), diagnostics = list(T = T$diagnostics, E = E$diagnostics)))
}
