# Fixed prior settings for the joint model.
gene_priors <- list(log_B_loc = log(0.015), log_B_sd = 1,
                    log_eta_loc = log(0.15), log_eta_sd = 1.5,
                    log_phi_loc = log(8), log_phi_sd = 0.65, delta_sd = 0.5)
hierarchy_priors <- list(mu_nu_loc = 0, mu_nu_sd = 1, s_omega_sd = 0.5,
                         s_tau_sd = 1, nu_sd = 0.5)

gauss_legendre_01 <- function(n) {
  i <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  ev <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  ord <- order(ev$values)
  list(nodes = (1 + ev$values[ord]) / 2, weights = ev$vectors[1L, ord]^2)
}

make_stan_data <- function(prep) {
  rule <- gauss_legendre_01(48L)
  # The likelihood uses every cell and includes each unique gene exactly once.
  data <- list(N = prep$N, G = prep$G, K = prep$K, H = prep$H, C = prep$C,
               y = unname(prep$y), size_factor = prep$size_factor,
               type_id = prep$type, batch_id = prep$batch, component = prep$component,
               role = match(prep$role, c("L", "R")),
               T_L = unname(prep$T_L), T_R = unname(prep$T_R),
               Q = length(rule$nodes), grainsize = 1L)
  c(data, rule, lapply(gene_priors, rep.int, times = prep$G), hierarchy_priors)
}

communication_stan_model <- function(stan_file = system.file("stan", "communication.stan",
                                                              package = "scLRcomm", mustWork = TRUE)) {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    stop("Fitting requires the cmdstanr package and a configured CmdStan installation.", call. = FALSE)
  }
  shared <- getOption("scLRcomm.batch_model")
  if (!is.null(shared)) {
    # A local batch worker uses the executable compiled by the coordinating R session.
    path <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)
    if (!identical(path, shared$cmdstan_path)) cmdstanr::set_cmdstan_path(shared$cmdstan_path)
    # The cache hit also records stan_threads for CmdStanR's sampling checks.
    # CmdStanR 0.8's compile = FALSE path loses the lowercase option.
    return(cmdstanr::cmdstan_model(shared$stan_file, exe_file = shared$exe_file,
                                   cpp_options = list(stan_threads = TRUE), force_recompile = FALSE))
  }
  version <- as.character(cmdstanr::cmdstan_version(error_on_NA = TRUE))
  source_file <- cmdstanr::write_stan_file(readLines(stan_file, warn = FALSE),
                                           hash_salt = paste("scLRcomm-threaded", version))
  cmdstanr::cmdstan_model(source_file, cpp_options = list(stan_threads = TRUE))
}

communication_sampling_controls <- function(chains, parallel_chains, threads_per_chain,
                                            iter_warmup, iter_sampling, seed, refresh,
                                            adapt_delta, max_treedepth) {
  sampling <- list(chains = chains, parallel_chains = parallel_chains,
                   threads_per_chain = threads_per_chain, iter_warmup = iter_warmup,
                   iter_sampling = iter_sampling, seed = seed, refresh = refresh,
                   max_treedepth = max_treedepth)
  for (field in names(sampling)) {
    x <- sampling[[field]]
    lower <- if (field %in% c("iter_warmup", "seed", "refresh")) 0L else 1L
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != floor(x) ||
        x < lower || x > .Machine$integer.max) {
      stop(sprintf("%s must be a single whole number from %d to %d.",
                   field, lower, .Machine$integer.max), call. = FALSE)
    }
    sampling[[field]] <- as.integer(x)
  }
  if (!is.numeric(adapt_delta) || length(adapt_delta) != 1L || !is.finite(adapt_delta) ||
      adapt_delta <= 0 || adapt_delta >= 1) {
    stop("adapt_delta must lie strictly between 0 and 1.", call. = FALSE)
  }
  sampling$parallel_chains <- min(sampling$parallel_chains, sampling$chains)
  sampling$adapt_delta <- adapt_delta
  sampling$adapt_engaged <- sampling$iter_warmup > 0L
  sampling$init <- 0.5
  sampling$sig_figs <- 14L
  sampling
}

# Fit a prepared object and materialize the results before CmdStan's temporary
# output files expire. Columns of object$draws use Stan names such as a[1,2].
stan_fit <- function(object, chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                     iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                     refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L) {
  if (!inherits(object, "scLRcomm") || !is.list(object$prep)) {
    stop("object must be a prepared scLRcomm object.", call. = FALSE)
  }
  sampling <- communication_sampling_controls(chains, parallel_chains, threads_per_chain,
                                              iter_warmup, iter_sampling, seed, refresh,
                                              adapt_delta, max_treedepth)
  stan_file <- system.file("stan", "communication.stan", package = "scLRcomm", mustWork = TRUE)
  model <- communication_stan_model(stan_file)
  data <- make_stan_data(object$prep)
  run <- do.call(model$sample, c(list(data = data, show_messages = TRUE, diagnostics = NULL), sampling))
  codes <- run$return_codes()
  if (length(codes) != sampling$chains || anyNA(codes) || any(codes != 0L)) {
    stop("Sampling did not complete for every chain. See the CmdStan console output.", call. = FALSE)
  }
  result <- read_stan_chains(run$output_files(), sampling$iter_sampling, sampling$max_treedepth)
  object$parameter_summary <- posterior::summarise_draws(result$draws)
  object$diagnostic_summary <- result$diagnostics
  object$draws <- unclass(posterior::as_draws_matrix(result$draws))
  object$config <- c(sampling, list(q = data$Q, grainsize = data$grainsize, priors = gene_priors,
                                    hierarchy = hierarchy_priors,
                                    cmdstan_version = as.character(cmdstanr::cmdstan_version()),
                                    stan_md5 = unname(tools::md5sum(stan_file))))
  # On a refit any derived communication scores belonged to the previous draws.
  object$communication <- NULL
  object
}

# Retain the chain dimension for R-hat and ESS. CmdStan CSV stores a[1,2] as a.1.2.
read_stan_chains <- function(files, n_draws, max_treedepth) {
  chains <- lapply(files, utils::read.csv, comment.char = "#", check.names = FALSE)
  if (!length(chains)) stop("No CmdStan chain files supplied.", call. = FALSE)
  cols <- names(chains[[1L]])
  required <- c("lp__", "energy__", "treedepth__", "divergent__")
  if (!all(required %in% cols)) stop("Incomplete CmdStan diagnostic columns.", call. = FALSE)
  keep <- cols == "lp__" | !endsWith(cols, "__")
  labels <- cols[keep]
  indexed <- grepl("\\.[0-9]", labels)
  labels[indexed] <- vapply(strsplit(labels[indexed], ".", fixed = TRUE), function(parts) {
    sprintf("%s[%s]", parts[1L], paste(parts[-1L], collapse = ","))
  }, character(1L))
  draws <- array(NA_real_, dim = c(n_draws, length(chains), length(labels)),
                 dimnames = list(iteration = NULL, chain = seq_along(chains), variable = labels))
  diagnostics <- vector("list", length(chains))
  for (i in seq_along(chains)) {
    ch <- chains[[i]]
    if (nrow(ch) != n_draws || !identical(names(ch), cols) ||
        !all(vapply(ch, is.numeric, logical(1))) || any(!is.finite(as.matrix(ch)))) {
      stop("Incomplete or mismatched CmdStan chain output: ", files[i], call. = FALSE)
    }
    draws[, i, ] <- as.matrix(ch[, keep, drop = FALSE])
    energy_var <- stats::var(ch$energy__)
    diagnostics[[i]] <- data.frame(
      chain = i, num_divergent = sum(ch$divergent__),
      num_max_treedepth = sum(ch$treedepth__ >= max_treedepth),
      ebfmi = if (is.finite(energy_var) && energy_var > 0) mean(diff(ch$energy__)^2) / energy_var else NA_real_)
  }
  list(draws = posterior::as_draws_array(draws), diagnostics = do.call(rbind, diagnostics))
}
