# Public entry point. The fitted object retains all global draws, even when
# the caller limits the number used to recover cell-level communication.
fit_communication <- function(pairs, counts, cell_info,
                              chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                              iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                              refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                              posterior_draws = NULL, kappa = 4,
                              method = "advi", advi_iter = 10000L, advi_draws = 2000L) {
  check_kappa(kappa)
  method <- check_inference_method(method)
  check_posterior_draws(posterior_draws, method, advi_draws, chains, iter_sampling)
  object <- prepare_data(pairs, counts, cell_info)
  object <- stan_fit(object, chains = chains, parallel_chains = parallel_chains,
                     threads_per_chain = threads_per_chain, iter_warmup = iter_warmup,
                     iter_sampling = iter_sampling, seed = seed, refresh = refresh,
                     adapt_delta = adapt_delta, max_treedepth = max_treedepth,
                     kappa = kappa, method = method,
                     advi_iter = advi_iter, advi_draws = advi_draws)
  posterior_communication(object, n_draws = posterior_draws, seed = seed)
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
