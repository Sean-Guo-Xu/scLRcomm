# Priors for log mu = log(size_factor) + delta + alpha + log(Z).
gene_priors <- list(alpha_loc = log(0.15), alpha_sd = 1.5, log_phi_sd = 0.65)
# One mean log precision per fit, and one mean shift per non-reference batch.
hierarchy_priors <- list(s_tau_sd = 1, mu_phi_loc = log(8), mu_phi_sd = 0.3,
                         mu_delta_sd = 0.3, delta_sd = 0.5)

# log_lambda, tau and the full batch effects are deterministic quantities.
free_parameter_counts <- function(prep) {
  g <- prep$G
  b <- prep$H - 1L
  c(s_tau = 1L, tau_std = g, xi = (prep$K - 1L) * g,
    alpha = g, mu_phi = 1L, log_phi = g, mu_delta = b, z_delta = b * g)
}

gauss_legendre_01 <- function(n) {
  i <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  ev <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  ord <- order(ev$values)
  list(nodes = (1 + ev$values[ord]) / 2, weights = ev$vectors[1L, ord]^2)
}

check_kappa <- function(kappa) {
  if (!is.numeric(kappa) || !is.null(dim(kappa)) || length(kappa) != 1L ||
      !is.finite(kappa) || kappa <= 0 || !is.finite(8 / kappa)) {
    stop("kappa must be one positive, finite Gamma shape with finite 8 / kappa.", call. = FALSE)
  }
}

make_stan_data <- function(prep, kappa = 4) {
  check_kappa(kappa)
  rule <- gauss_legendre_01(48L)
  basis <- prep$type_basis
  if (is.null(basis)) basis <- type_contrasts(prep$type_levels)
  data <- list(N = prep$N, G = prep$G, K = prep$K, H = prep$H,
               y = unname(prep$y), size_factor = prep$size_factor,
               batch_id = prep$batch, type_id = prep$type, type_basis = unname(basis),
               Q = length(rule$nodes), grainsize = 1L, kappa = as.numeric(kappa))
  priors <- gene_priors
  for (field in c("alpha_loc", "alpha_sd")) {
    priors[[field]] <- rep.int(priors[[field]], prep$G)
  }
  c(data, rule, priors, hierarchy_priors)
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

check_inference_method <- function(method) {
  if (!is.character(method) || length(method) != 1L || !is.null(dim(method)) ||
      is.na(method) || !tolower(method) %in% c("advi", "mcmc")) {
    stop("method must be either 'advi' or 'mcmc'.", call. = FALSE)
  }
  unname(tolower(method))
}

# Keep only active public controls so batch workers and single fits agree.
communication_fit_controls <- function(method, advi_iter, advi_draws, chains, parallel_chains,
                                       threads_per_chain, iter_warmup, iter_sampling, seed,
                                       refresh, adapt_delta, max_treedepth) {
  method <- check_inference_method(method)
  controls <- list(threads_per_chain = threads_per_chain, seed = seed, refresh = refresh)
  if (method == "advi") {
    controls <- c(controls, list(advi_iter = advi_iter, advi_draws = advi_draws))
  } else {
    controls <- c(controls, list(chains = chains, parallel_chains = parallel_chains,
                                 iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                                 max_treedepth = max_treedepth))
  }
  for (field in names(controls)) {
    x <- controls[[field]]
    lower <- if (field %in% c("iter_warmup", "seed", "refresh")) 0L else 1L
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) ||
        x != floor(x) || x < lower || x > .Machine$integer.max) {
      stop(sprintf("%s must be a single whole number from %d to %d.",
                   field, lower, .Machine$integer.max), call. = FALSE)
    }
    controls[[field]] <- as.integer(x)
  }
  if (method == "mcmc") {
    if (!is.numeric(adapt_delta) || !is.null(dim(adapt_delta)) || length(adapt_delta) != 1L ||
        !is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
      stop("adapt_delta must lie strictly between 0 and 1.", call. = FALSE)
    }
    controls$parallel_chains <- min(controls$parallel_chains, controls$chains)
    controls$adapt_delta <- adapt_delta
  }
  controls$method <- method
  controls
}

# Fit a prepared object and materialize the results before CmdStan's temporary
# output files expire. Both methods use the same model and parameter labels.
stan_fit <- function(object, chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                     iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                     refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                     kappa = 4, method = "advi", advi_iter = 10000L, advi_draws = 2000L) {
  if (!inherits(object, "scLRcomm") || !is.list(object$prep)) {
    stop("object must be a prepared scLRcomm object.", call. = FALSE)
  }
  controls <- communication_fit_controls(method, advi_iter, advi_draws, chains, parallel_chains,
                                          threads_per_chain, iter_warmup, iter_sampling, seed,
                                          refresh, adapt_delta, max_treedepth)
  data <- make_stan_data(object$prep, kappa)
  stan_file <- system.file("stan", "communication.stan", package = "scLRcomm", mustWork = TRUE)
  model <- communication_stan_model(stan_file)
  controls <- stan_run_controls(controls)
  result <- if (controls$method == "advi") run_advi(model, data, controls) else run_mcmc(model, data, controls)
  assemble_stan_fit(object, data, controls, result)
}

stan_run_controls <- function(controls) {
  controls$init <- 0.5
  controls$sig_figs <- 14L
  if (controls$method == "advi") {
    controls$algorithm <- "meanfield"
    controls$tol_rel_obj <- 0.01
  } else {
    controls$adapt_engaged <- controls$iter_warmup > 0L
    controls$algorithm <- "nuts"
  }
  controls
}

# Compute diagnostics and summaries only after all chains are in chain-ID order.
assemble_stan_fit <- function(object, data, controls, result) {
  stan_file <- system.file("stan", "communication.stan", package = "scLRcomm", mustWork = TRUE)
  counts <- free_parameter_counts(object$prep)
  blocks <- sub("\\[.*$", "", posterior::variables(result$draws))
  sampled <- blocks[!blocks %in% c("lp__", "tau", "log_lambda", "delta")]
  if (length(sampled) != sum(counts) ||
      sum(blocks == "log_lambda") != data$K * data$G ||
      any(tabulate(match(sampled, names(counts)), nbins = length(counts)) != counts)) {
    stop("The fitted Stan parameter blocks do not match the prepared model.", call. = FALSE)
  }
  object$parameter_summary <- if (controls$method == "advi") {
    posterior::summarise_draws(result$draws, posterior::default_summary_measures())
  } else {
    posterior::summarise_draws(result$draws)
  }
  object$diagnostic_summary <- result$diagnostics
  object$draws <- unclass(posterior::as_draws_matrix(result$draws))
  object$config <- c(controls, list(q = data$Q, grainsize = data$grainsize,
                                    model = "gamma_type_mean", kappa = data$kappa,
                                    n_parameters = sum(counts), parameter_counts = counts,
                                    priors = gene_priors, hierarchy = hierarchy_priors,
                                    cmdstan_version = as.character(cmdstanr::cmdstan_version()),
                                    stan_md5 = unname(tools::md5sum(stan_file))))
  # On a refit any derived communication scores belonged to the previous draws.
  object$communication <- NULL
  object
}

run_mcmc <- function(model, data, controls) {
  path <- tempfile("scLRcomm-fit-")
  if (!dir.create(path)) stop("Cannot create a temporary fit directory.", call. = FALSE)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  files <- sample_mcmc_files(model, data, controls, seq_len(controls$chains), path)
  read_stan_chains(files, controls$iter_sampling, controls$max_treedepth)
}

sample_mcmc_files <- function(model, data, controls, ids, path) {
  sampling <- controls
  sampling$method <- sampling$algorithm <- NULL
  sampling$chains <- length(ids)
  sampling$parallel_chains <- min(sampling$chains, controls$parallel_chains)
  sampling$chain_ids <- ids
  # Each invocation owns a unique prefix, including auxiliary CmdStan files.
  prefix <- paste0("draws-", ids[1L])
  args <- c(list(data = data, show_messages = controls$refresh > 0L, diagnostics = NULL,
                 output_dir = path, output_basename = prefix), sampling)
  run <- tryCatch(do.call(model$sample, args), error = function(e) {
    # CmdStanR on Windows can fail to read metadata with external grep after
    # sampling. Only accept this run's completed CSVs, still validated below.
    if (.Platform$OS.type != "windows" ||
        !grepl("External command failed.*fread", conditionMessage(e))) stop(e)
    files <- file.path(path, paste0(prefix, "-", ids, ".csv"))
    if (!all(vapply(files, complete_chain_file, logical(1)))) stop(e)
    files
  })
  if (is.character(run)) return(run)
  codes <- run$return_codes()
  files <- run$output_files()
  if (length(codes) != sampling$chains || anyNA(codes) || any(codes != 0L) ||
      length(files) != sampling$chains || !all(file.exists(files))) {
    stop("Sampling did not complete for every chain. See the CmdStan console output.", call. = FALSE)
  }
  files
}

complete_chain_file <- function(path) {
  if (!file.exists(path)) return(FALSE)
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, max(0, file.size(path) - 1024L))
  grepl("seconds (Total)", rawToChar(readBin(con, "raw", 1024L)), fixed = TRUE)
}

run_advi <- function(model, data, controls) {
  run <- model$variational(
    data = data, algorithm = controls$algorithm, seed = controls$seed, init = controls$init,
    iter = controls$advi_iter, output_samples = controls$advi_draws,
    grad_samples = 1L, elbo_samples = 100L, eval_elbo = 100L,
    tol_rel_obj = controls$tol_rel_obj, threads = controls$threads_per_chain,
    refresh = controls$refresh, sig_figs = controls$sig_figs, show_messages = controls$refresh > 0L
  )
  codes <- run$return_codes()
  if (length(codes) != 1L || is.na(codes) || codes != 0L) {
    stop("ADVI did not complete. See the CmdStan console output.", call. = FALSE)
  }
  result <- read_advi_draws(run$output_files(), controls$advi_draws)
  # CmdStan can return success even when optimisation hit its iteration cap.
  output <- utils::capture.output(run$output())
  progress <- advi_progress(output, controls$advi_iter)
  if (identical(progress$elbo_converged, FALSE)) {
    warning("ADVI reached advi_iter without ELBO convergence. Review this fit.", call. = FALSE)
  }
  result$diagnostics <- data.frame(progress, importance_ess = result$importance_ess,
                                   max_weight = result$max_weight)
  result
}

advi_progress <- function(output, advi_iter) {
  converged <- any(grepl("ELBO CONVERGED", output, ignore.case = TRUE))
  capped <- any(grepl("maximum number of iterations", output, ignore.case = TRUE))
  iterations <- NA_integer_
  if (converged) {
    rows <- grep("^\\s*[0-9]+\\s+[-+0-9.]", output, value = TRUE)
    if (length(rows)) iterations <- as.integer(sub("^\\s*([0-9]+).*", "\\1", rows[length(rows)]))
  } else if (capped) {
    iterations <- advi_iter
  } else {
    converged <- NA
  }
  list(elbo_converged = converged, iterations = iterations)
}

# CmdStan CSV uses dot indices, while downstream code uses bracket indices.
stan_labels <- function(labels) {
  indexed <- grepl("\\.[0-9]", labels)
  labels[indexed] <- vapply(strsplit(labels[indexed], ".", fixed = TRUE), function(parts) {
    sprintf("%s[%s]", parts[1L], paste(parts[-1L], collapse = ","))
  }, character(1L))
  labels
}

read_advi_draws <- function(file, advi_draws) {
  if (length(file) != 1L) stop("Expected one CmdStan ADVI output file.", call. = FALSE)
  csv <- utils::read.csv(file, comment.char = "#", check.names = FALSE)
  keep <- !endsWith(names(csv), "__")
  # CmdStan writes the variational location first, followed by random draws.
  if (nrow(csv) != as.double(advi_draws) + 1 || !any(keep) || anyDuplicated(names(csv)) ||
      !"lp__" %in% names(csv)) {
    stop("Incomplete or mismatched CmdStan ADVI output.", call. = FALSE)
  }
  draws <- as.matrix(csv[-1L, keep, drop = FALSE])
  if (!is.numeric(draws) || any(!is.finite(draws))) {
    stop("Invalid parameter values in CmdStan ADVI output.", call. = FALSE)
  }
  colnames(draws) <- stan_labels(colnames(draws))
  # Raw importance weights are diagnostic only. Scores use unweighted ADVI draws.
  importance_ess <- max_weight <- NA_real_
  if (all(c("log_p__", "log_g__") %in% names(csv))) {
    log_w <- csv$log_p__[-1L] - csv$log_g__[-1L]
    if (all(is.finite(log_w))) {
      w <- exp(log_w - max(log_w))
      w <- w / sum(w)
      importance_ess <- 1 / sum(w^2)
      max_weight <- max(w)
    }
  }
  list(draws = posterior::as_draws_matrix(draws), importance_ess = importance_ess,
       max_weight = max_weight)
}

# Retain the chain dimension for R-hat and ESS. CmdStan CSV uses dot indices.
read_stan_chains <- function(files, n_draws, max_treedepth) {
  chains <- lapply(files, utils::read.csv, comment.char = "#", check.names = FALSE)
  if (!length(chains)) stop("No CmdStan chain files supplied.", call. = FALSE)
  cols <- names(chains[[1L]])
  required <- c("lp__", "energy__", "treedepth__", "divergent__")
  if (!all(required %in% cols)) stop("Incomplete CmdStan diagnostic columns.", call. = FALSE)
  keep <- cols == "lp__" | !endsWith(cols, "__")
  labels <- stan_labels(cols[keep])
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
