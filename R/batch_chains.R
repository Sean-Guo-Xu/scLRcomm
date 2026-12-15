# Unlike ADVI, MCMC has independent chains that can move between local workers.
# Prepare each active group once. Only the worker combining its chains needs
# the prepared object, while all the samplers read the same immutable JSON.
fit_batch_chains <- function(jobs, cell_info, controls, workers, kappa, posterior_draws, collect) {
  controls <- stan_run_controls(controls)
  root <- tempfile("scLRcomm-chains-")
  if (!dir.create(root)) stop("Cannot create a temporary batch directory.", call. = FALSE)
  cluster <- NULL
  on.exit({
    tryCatch(if (!is.null(cluster)) parallel::stopCluster(cluster),
             finally = unlink(root, recursive = TRUE))
  })
  cluster <- batch_cluster(workers, batch_chain_runner(controls, posterior_draws))
  groups <- vapply(jobs, function(x) x$group, character(1))
  paths <- file.path(root, seq_along(jobs))
  plans <- vector("list", length(jobs))

  send <- function(node, i, chain, files = NULL) {
    job <- jobs[[i]]
    task <- list(group = job$group, seed = job$seed, chain = chain, path = paths[i])
    if (chain == 1L) {
      if (!dir.create(paths[i])) stop("Cannot prepare group ", job$group, call. = FALSE)
      object <- prepare_data(job$pairs, job$counts, cell_info)
      data <- make_stan_data(object$prep, kappa)
      cmdstanr::write_stan_json(data, file.path(paths[i], "data.json"))
      plans[[i]] <<- list(object = object, data = data[c("G", "K", "Q", "grainsize", "kappa")])
    } else if (chain == 0L) {
      task$plan <- plans[[i]]
      task$files <- files
      plans[i] <<- list(NULL)
    }
    send_batch_job(cluster[[node]], task, c(i, chain))
  }
  receive <- function() parallel::recvOneData(cluster)
  finish <- function(i, fit) {
    unlink(paths[i], recursive = TRUE)
    collect(groups[i], fit)
  }
  dispatch_chain_queue(groups, controls$chains, controls$parallel_chains, workers,
                       send, receive, finish)
}

# Each worker has a single slot. A positive chain ID runs one sampler and
# zero schedules recovery as soon as a group's final chain returns.
dispatch_chain_queue <- function(groups, chains, limit, workers, send, receive, finish) {
  n <- length(groups)
  started <- active <- integer(n)
  files <- matrix(NA_character_, nrow = chains, ncol = n)
  failed <- logical(n)
  errors <- character()
  busy <- 0L
  submit <- function(node) {
    # Pick the first eligible group. A capped group never blocks other groups.
    i <- which(!failed & started < chains & active < limit)[1L]
    if (is.na(i)) return(invisible(NULL))
    started[i] <<- started[i] + 1L
    active[i] <<- active[i] + 1L
    send(node, i, started[i])
    busy <<- busy + 1L
  }
  for (node in seq_len(workers)) submit(node)
  while (busy > 0L) {
    reply <- receive()
    result <- reply$value
    i <- result$tag[1L]
    k <- result$tag[2L]
    if (k > 0L) active[i] <- active[i] - 1L
    if (!result$success) {
      failed[i] <- TRUE
      stage <- if (k == 0L) "recovery" else paste("chain", k)
      errors <- c(errors, paste0("Group ", groups[i], ", ", stage, ": ", result$value))
    } else if (k > 0L) {
      files[k, i] <- result$value
      if (!failed[i] && started[i] == chains && active[i] == 0L) {
        # Reuse this slot for recovery. Other workers continue sampling.
        send(reply$node, i, 0L, files[, i])
        next
      }
    }
    busy <- busy - 1L
    # Refill the worker before the coordinator writes a growing checkpoint.
    submit(reply$node)
    if (result$success && k == 0L) finish(i, result$value)
  }
  if (length(errors)) stop(paste(errors, collapse = "\n"), call. = FALSE)
  invisible(NULL)
}

batch_chain_runner <- function(controls, posterior_draws) {
  force(controls)
  force(posterior_draws)
  model <- NULL
  function(task) {
    config <- controls
    config$seed <- task$seed
    if (task$chain == 0L) {
      message("Combining chains for group ", task$group)
      result <- read_stan_chains(task$files, config$iter_sampling, config$max_treedepth)
      fit <- assemble_stan_fit(task$plan$object, task$plan$data, config, result)
      return(posterior_communication(fit, n_draws = posterior_draws, seed = config$seed))
    }
    if (is.null(model)) model <<- communication_stan_model()
    prefix <- sprintf("[%s] Chain %d/%d", task$group, task$chain, config$chains)
    message(prefix, " started")
    file <- chain_console(prefix, config$refresh, sample_mcmc_files(
      model, file.path(task$path, "data.json"), config, task$chain, task$path
    ))
    message(prefix, " finished")
    file
  }
}

# A one-chain CmdStanR call prints "Chain 1" regardless of the actual ID.
# Forward iteration lines and warnings to the console without creating log files.
chain_console <- function(prefix, refresh, expr) {
  emit <- function(line) {
    line <- trimws(line)
    if (!nzchar(line) || grepl("^(Running MCMC|Chain [0-9]+ finished|Total execution time|Mean chain execution time)", line)) {
      return(invisible(NULL))
    }
    cat(paste0(prefix, " ", sub("^Chain [0-9]+ ", "", line), "\n"), file = stderr())
  }
  if (refresh > 0L) {
    makeActiveBinding("progress_lines", function(lines) {
      if (missing(lines)) return(character())
      if (length(lines)) emit(lines[length(lines)])
    }, environment())
    con <- textConnection("progress_lines", "w", local = TRUE)
    sink(con)
    on.exit({ sink(); close(con) })
  }
  withCallingHandlers(expr, message = function(m) {
    emit(conditionMessage(m))
    invokeRestart("muffleMessage")
  })
}
