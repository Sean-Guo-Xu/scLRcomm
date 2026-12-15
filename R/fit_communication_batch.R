fit_communication_batch <- function(pairs, counts, cell_info,
                                    chains = 4L, parallel_chains = NULL, threads_per_chain = 1L,
                                    iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                                    refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                                    posterior_draws = NULL, cores = 2L, output = NULL,
                                    kappa = 4, method = "advi",
                                    advi_iter = 10000L, advi_draws = 2000L) {
  if (missing(pairs)) {
    stop("Supply pairs with ligand, receptor and optional group columns.", call. = FALSE)
  }
  check_kappa(kappa)
  if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) ||
      cores < 1 || cores > .Machine$integer.max || cores != floor(cores)) {
    stop("cores must be a positive whole number.", call. = FALSE)
  }
  controls <- communication_fit_controls(method, advi_iter, advi_draws, chains,
                                          if (is.null(parallel_chains)) chains else parallel_chains,
                                          threads_per_chain, iter_warmup, iter_sampling, seed,
                                          refresh, adapt_delta, max_treedepth)
  check_posterior_draws(posterior_draws, controls$method, advi_draws, chains, iter_sampling)
  slots <- as.integer(floor(cores / controls$threads_per_chain))
  if (slots < 1L) stop("threads_per_chain exceeds cores.", call. = FALSE)
  mcmc <- controls$method == "mcmc"
  if (mcmc) {
    if (!is.null(parallel_chains) && controls$parallel_chains > slots) {
      stop("The requested parallel chains and threads exceed cores.", call. = FALSE)
    }
    controls$parallel_chains <- min(controls$parallel_chains, slots)
  }
  if (!is.null(output)) {
    if (!is.character(output) || length(output) != 1L || is.na(output) ||
        !nzchar(trimws(output)) || dir.exists(output) || grepl("[/\\\\]$", output)) {
      stop("output must be NULL or a path to an RDS file.", call. = FALSE)
    }
    output <- path.expand(output)
    parent <- dirname(output)
    if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(parent) || file.access(parent, 2L) != 0L) {
      stop("Cannot write to the output directory: ", parent, call. = FALSE)
    }
  }

  groups <- batch_pair_groups(pairs)
  original_names <- names(groups)
  input <- prepare_count_input(counts, cell_info)
  groups <- match_pair_groups(groups, rownames(input$counts))
  group_names <- names(groups)
  # Filtering out an earlier group must not change a later group's seed.
  original_index <- match(group_names, original_names)
  # Each job uses its own genes and the same user-supplied whole-RNA depths.
  jobs <- lapply(seq_along(groups), function(i) {
    p <- groups[[i]]
    genes <- unique(c(p$ligand, p$receptor))
    group_seed <- (as.double(controls$seed) + (original_index[i] - 1)) %% (.Machine$integer.max + 1.0)
    list(group = group_names[i], pairs = p, counts = input$counts[genes, , drop = FALSE],
         seed = as.integer(group_seed))
  })
  per_group <- if (mcmc) controls$parallel_chains else 1L
  workers <- as.integer(min(slots, length(jobs) * as.double(per_group)))
  fits <- stats::setNames(vector("list", length(groups)), group_names)
  collect <- function(group, fit) {
    fits[[group]] <<- fit
    if (!is.null(output)) {
      completed <- !vapply(fits, is.null, logical(1))
      save_batch_results(fits[completed], output)
      message("Saved group ", group, " (", sum(completed), "/", length(fits), ")")
    } else {
      message("Finished group ", group)
    }
  }
  if (mcmc && workers > 1L) {
    message(sprintf("Scheduling %d groups (%g MCMC chains) on %d workers, %d thread(s) per chain.",
                    length(jobs), length(jobs) * as.double(controls$chains), workers,
                    controls$threads_per_chain))
    fit_batch_chains(jobs, input$cell_info, controls, workers, kappa, posterior_draws, collect)
  } else {
    message(sprintf("Fitting %d groups by %s with %d local worker(s).",
                    length(jobs), toupper(controls$method), workers))
    controls$posterior_draws <- posterior_draws
    controls$kappa <- kappa
    fit_job <- batch_group_runner(input$cell_info, controls)
    if (workers == 1L) {
      for (job in jobs) collect(job$group, fit_job(job))
    } else {
      # ADVI optimises one approximation per group. Start larger groups first.
      schedule <- order(vapply(groups, nrow, integer(1)), decreasing = TRUE, method = "radix")
      cluster <- batch_cluster(workers, fit_job)
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      dispatch_batch_groups(cluster, jobs[schedule], collect)
    }
  }
  fits
}

save_batch_results <- function(fits, output) {
  pending <- tempfile(".scLRcomm-", tmpdir = dirname(output))
  on.exit(unlink(pending), add = TRUE)
  saveRDS(fits, pending)
  if (!file.rename(pending, output)) stop("Cannot save batch RDS to ", output, call. = FALSE)
}

batch_pair_groups <- function(pairs) {
  lr <- read_lr_pairs(pairs)
  label <- if ("group" %in% names(pairs)) label_column(pairs, "group", "pairs") else rep("group_1", nrow(pairs))
  split(lr, factor(label, levels = unique(label)))
}

# Export only these shared arguments to each worker, once per batch.
batch_group_runner <- function(cell_info, controls) {
  force(cell_info)
  force(controls)
  function(job) {
    args <- c(list(pairs = job$pairs, counts = job$counts, cell_info = cell_info), controls)
    args$seed <- job$seed
    message("Fitting group ", job$group)
    tryCatch(do.call(fit_communication, args), error = function(e) {
      stop("Group ", job$group, ": ", conditionMessage(e), call. = FALSE)
    })
  }
}

batch_cluster <- function(workers, fit_job) {
  force(fit_job)
  model <- communication_stan_model()
  shared <- list(stan_file = model$stan_file(), exe_file = model$exe_file(),
                 cmdstan_path = cmdstanr::cmdstan_path())
  cluster <- parallel::makePSOCKcluster(workers, outfile = "")
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cluster))
  # Resolve .libPaths in each worker so its live package search path is updated.
  parallel::clusterCall(cluster, ".libPaths", .libPaths())
  parallel::clusterEvalQ(cluster, {
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
               MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
    loadNamespace("scLRcomm")
    NULL
  })
  parallel::clusterCall(cluster, options, scLRcomm.batch_model = shared)
  parallel::clusterExport(cluster, "fit_job", envir = environment())
  ready <- TRUE
  cluster
}

send_batch_job <- function(node, job, tag) {
  task <- list(fun = "fit_job", args = list(job), return = TRUE, tag = tag)
  parallel::sendData(node, list(type = "EXEC", data = task, tag = NULL))
}

# Receive each PSOCK result on the coordinator while the other groups keep running.
dispatch_batch_groups <- function(cluster, jobs, collect) {
  submit <- function(node, index) {
    send_batch_job(cluster[[node]], jobs[[index]], index)
  }
  active <- min(length(cluster), length(jobs))
  for (i in seq_len(active)) submit(i, i)
  errors <- character()
  for (i in seq_along(jobs)) {
    reply <- parallel::recvOneData(cluster)
    next_job <- active + i
    if (next_job <= length(jobs)) submit(reply$node, next_job)
    result <- reply$value
    if (result$success) {
      collect(jobs[[result$tag]]$group, result$value)
    } else {
      errors <- c(errors, as.character(result$value))
    }
  }
  if (length(errors)) stop(paste(errors, collapse = "\n"), call. = FALSE)
  invisible(NULL)
}
