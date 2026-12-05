fit_communication_batch <- function(pairs = scLRcomm::fly_lr_pairs, counts, cell_info,
                                    chains = 4L, parallel_chains = 1L, threads_per_chain = 1L,
                                    iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                                    refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                                    posterior_draws = NULL, cores = 2L, output = NULL) {
  if (!is.numeric(cores) || length(cores) != 1L || !is.finite(cores) ||
      cores < 1 || cores > .Machine$integer.max || cores != floor(cores)) {
    stop("cores must be a positive whole number.", call. = FALSE)
  }
  controls <- communication_sampling_controls(chains, parallel_chains, threads_per_chain,
                                               iter_warmup, iter_sampling, seed, refresh,
                                               adapt_delta, max_treedepth)
  check_posterior_draws(posterior_draws, chains, iter_sampling)
  cores_per_group <- as.double(controls$parallel_chains) * controls$threads_per_chain
  if (cores_per_group > cores) {
    stop("The concurrent chains and threads for one group exceed cores.", call. = FALSE)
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
  group_names <- names(groups)
  genes <- unique(unlist(lapply(groups, function(x) c(x$ligand, x$receptor)), use.names = FALSE))
  input <- prepare_count_input(counts, cell_info, genes)
  # Compute whole-RNA depth once. Each dispatched job carries only its own genes.
  jobs <- lapply(seq_along(groups), function(i) {
    p <- groups[[i]]
    genes <- unique(c(p$ligand, p$receptor))
    group_seed <- (as.double(controls$seed) + (i - 1)) %% (.Machine$integer.max + 1.0)
    list(group = group_names[i], pairs = p, counts = input$counts[genes, , drop = FALSE],
         seed = as.integer(group_seed))
  })
  controls[c("init", "adapt_engaged", "sig_figs")] <- NULL
  controls$posterior_draws <- posterior_draws
  fit_job <- batch_group_runner(input$cell_info, controls)
  workers <- min(length(jobs), floor(cores / cores_per_group))
  message(sprintf("Fitting %d groups with %d local worker(s).", length(jobs), workers))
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
  if (workers == 1L) {
    for (job in jobs) collect(job$group, fit_job(job))
  } else {
    # Start larger groups early, then hand one job to each newly available worker.
    schedule <- order(vapply(groups, nrow, integer(1)), decreasing = TRUE, method = "radix")
    fit_groups_in_parallel(jobs[schedule], fit_job, workers, collect)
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
  check_columns(pairs, c("ligand", "receptor"), "pairs")
  if (!nrow(pairs)) stop("Supply at least one ligand-receptor pair.", call. = FALSE)
  label <- if ("group" %in% names(pairs)) label_column(pairs, "group", "pairs") else rep("group_1", nrow(pairs))
  pairs <- data.frame(ligand = label_column(pairs, "ligand", "pairs"),
                      receptor = label_column(pairs, "receptor", "pairs"))
  if (anyDuplicated(pairs)) stop("Remove duplicate ligand-receptor rows from pairs.", call. = FALSE)
  groups <- split(pairs, factor(label, levels = unique(label)))
  for (id in names(groups)) {
    groups[[id]] <- tryCatch(read_lr_pairs(groups[[id]]), error = function(e) {
      stop("Group ", id, ": ", conditionMessage(e), call. = FALSE)
    })
  }
  groups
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

fit_groups_in_parallel <- function(jobs, fit_job, workers, collect) {
  model <- communication_stan_model()
  shared <- list(stan_file = model$stan_file(), exe_file = model$exe_file(),
                 cmdstan_path = cmdstanr::cmdstan_path())
  cluster <- parallel::makePSOCKcluster(workers, outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  # Resolve .libPaths in each worker so its live package search path is updated.
  parallel::clusterCall(cluster, ".libPaths", .libPaths())
  parallel::clusterEvalQ(cluster, { loadNamespace("scLRcomm"); NULL })
  parallel::clusterCall(cluster, options, scLRcomm.batch_model = shared)
  parallel::clusterExport(cluster, "fit_job", envir = environment())
  dispatch_batch_groups(cluster, jobs, collect)
}

# Receive each PSOCK result on the coordinator while the other groups keep running.
dispatch_batch_groups <- function(cluster, jobs, collect) {
  submit <- function(node, index) {
    task <- list(fun = "fit_job", args = list(jobs[[index]]), return = TRUE, tag = index)
    parallel::sendData(cluster[[node]], list(type = "EXEC", data = task, tag = NULL))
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
