# Process one pair group at a time and return the same named list as the pool.
fit_communication <- function(pairs, counts, libsize, celltype, batch = NULL, group = NULL,
                              chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                              iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                              refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                              posterior_draws = NULL, kappa = 4,
                              method = "advi", advi_iter = 10000L, advi_draws = 2000L) {
  check_kappa(kappa)
  method <- check_inference_method(method)
  check_posterior_draws(posterior_draws, method, advi_draws, chains, iter_sampling)
  controls <- communication_fit_controls(method, advi_iter, advi_draws, chains, parallel_chains,
                                         threads_per_chain, iter_warmup, iter_sampling, seed,
                                         refresh, adapt_delta, max_treedepth)
  controls$kappa <- kappa
  prepare_data(pairs, counts, libsize, celltype, batch, group, seed = controls$seed,
               FUN = batch_group_runner(controls, posterior_draws))
}

group_seed <- function(seed, index) {
  as.integer((as.double(seed) + index - 1) %% (.Machine$integer.max + 1.0))
}

# Both serial and parallel fits use the same validated, group-specific input.
fit_prepared <- function(object, controls, posterior_draws) {
  object <- do.call(stan_fit, c(list(object = object), controls))
  posterior_communication(object, n_draws = posterior_draws, seed = controls$seed)
}

check_posterior_draws <- function(posterior_draws, method, advi_draws, chains, iter_sampling) {
  if (!is.null(posterior_draws)) {
    valid_count <- function(x) {
      is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x) &&
        x >= 1 && x <= .Machine$integer.max && x == floor(x)
    }
    if (!valid_count(posterior_draws)) {
      stop("posterior_draws must be NULL or a positive whole number.", call. = FALSE)
    }
    if (method == "advi") {
      if (valid_count(advi_draws) && posterior_draws > advi_draws) {
        stop("posterior_draws exceeds advi_draws.", call. = FALSE)
      }
    } else if (valid_count(chains) && valid_count(iter_sampling) &&
               posterior_draws > as.double(chains) * iter_sampling) {
      stop("posterior_draws exceeds chains * iter_sampling.", call. = FALSE)
    }
  }
  invisible(NULL)
}
