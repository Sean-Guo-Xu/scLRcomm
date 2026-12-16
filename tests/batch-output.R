library(scLRcomm)

# Exercise the normal serial batch path, including the collector and actual
# files. Only the sampler is replaced, using synthetic per-fit diagnostics.
local({
  ns <- new.env(parent = asNamespace("scLRcomm"))
  for (nm in c("fit_communication", "fit_communication_batch", "batch_group_runner")) {
    fun <- get(nm, envir = ns)
    environment(fun) <- ns
    ns[[nm]] <- fun
  }
  ns$fit_prepared <- function(object, controls, posterior_draws) {
    object$config <- controls
    object$config$parameter_counts <- c(s_tau = 1L)
    object$parameter_summary <- data.frame(variable = "s_tau", rhat = 1.01,
                                           ess_bulk = controls$seed, ess_tail = 123)
    object$diagnostic_summary <- data.frame(num_divergent = 0L, num_max_treedepth = 0L, ebfmi = 0.7)
    object
  }
  folder <- tempfile("scLRcomm-output-")
  path <- file.path(folder, "results.v1.RDS")
  csv <- file.path(folder, "results.v1_convergence.csv")
  counts <- matrix(1L, nrow = 4, ncol = 5,
                   dimnames = list(c("L", "R1", "R2", "R3"), letters[1:5]))
  pairs <- data.frame(sendor = "L", receptor = c("R1", "R2", "R3"))
  labels <- c(7L, 2L, 7L)
  args <- list(counts = counts, libsize = 10:14, celltype = c("A", "B", "A", "B", "A"))
  run <- function(rows = 1:3, group = labels, seed = 20L, method = "mcmc", output = path) {
    do.call(ns$fit_communication_batch,
            c(args, list(pairs = pairs[rows, , drop = FALSE], group = group[rows],
                         method = method, cores = 1L, seed = seed, output = output)))
  }
  diagnostics <- function() {
    read.csv(csv, row.names = 1L, colClasses = c(X = "character", group = "character"))
  }

  # Check the first snapshot as well as the full list. Each job uses all cells.
  n <- 0L
  original <- withCallingHandlers(run(), message = function(m) {
    if (startsWith(conditionMessage(m), "Saved group ")) {
      n <<- n + 1L
      staged <- readRDS(path)
      stopifnot(length(staged) == n, identical(rownames(diagnostics()), names(staged)))
    }
  })
  d <- diagnostics()
  stopifnot(n == 2L, identical(original, readRDS(path)), identical(names(original), c("7", "2")),
            identical(d$group, names(original)), !("pair_group" %in% names(d)),
            identical(d$pairs, c("L -> R1 | L -> R3", "L -> R2")), all(d$n_cells == 5L),
            original[["7"]]$prep$P == 2L, original[["7"]]$prep$G == 3L,
            all(vapply(original, function(x) identical(x$prep$cells$cell_id, colnames(counts)), logical(1))))
  direct <- do.call(ns$fit_communication, c(args, list(pairs = pairs, group = labels, seed = 20L,
                                                       method = "mcmc", parallel_chains = 1L)))
  stopifnot(identical(original, direct))

  # Exercise the parallel collector with the second job finishing first.
  ns$fit_batch_chains <- function(jobs, controls, workers, kappa, posterior_draws, collect) {
    stopifnot(workers == 2L, length(jobs) == 2L)
    for (i in rev(seq_along(jobs))) {
      controls$seed <- jobs[[i]]$seed
      collect(i, ns$fit_prepared(scLRcomm:::prepare_job(jobs[[i]]), controls, posterior_draws))
    }
  }
  parallel_path <- file.path(folder, "scheduled.rds")
  parallel_csv <- file.path(folder, "scheduled_convergence.csv")
  scheduled <- do.call(ns$fit_communication_batch,
                       c(args, list(pairs = pairs, group = labels, method = "mcmc", cores = 2L,
                                    seed = 20L, output = parallel_path)))
  stopifnot(identical(names(scheduled), names(original)), identical(readRDS(parallel_path), scheduled),
            identical(rownames(read.csv(parallel_csv, row.names = 1L)), names(original)),
            identical(lapply(scheduled, "[[", "prep"), lapply(direct, "[[", "prep")))
  partial <- run(c(1L, 3L), seed = 90L)
  stopifnot(identical(partial, readRDS(path)), identical(partial[["2"]], original[["2"]]),
            partial[["7"]]$config$seed == 90L, identical(diagnostics()$min_ess_bulk, c(90L, 21L)))

  # Replace one whole fit, append an ID, then remove stale MCMC diagnostics.
  added <- run(1L, group = rep(4L, 3))
  stopifnot(identical(names(added), c("7", "2", "4")), nrow(diagnostics()) == 3L)
  mixed <- run(2L, method = "advi")
  stopifnot(identical(rownames(diagnostics()), c("7", "4")), mixed[["2"]]$config$method == "advi")
  invisible(run(c(1L, 3L), method = "advi"))
  invisible(run(1L, group = rep(4L, 3), method = "advi"))
  stopifnot(nrow(diagnostics()) == 0L)

  # Incompatible files must fail before any result is written.
  legacy <- original
  legacy[[1L]]$prep$cells$group <- 7L
  for (bad in list("unrelated", list(old = original), legacy)) {
    saveRDS(bad, path)
    before <- tools::md5sum(c(path, csv))
    err <- try(run(), silent = TRUE)
    stopifnot(inherits(err, "try-error"), identical(before, tools::md5sum(c(path, csv))))
  }

  path <- file.path(folder, "individual.rds")
  csv <- file.path(folder, "individual_convergence.csv")
  first <- run(group = NULL, method = "advi")
  ids <- c("L -> R1", "L -> R2", "L -> R3")
  stopifnot(identical(names(first), ids), !file.exists(csv),
            all(vapply(first, function(x) x$prep$P == 1L && x$prep$G == 2L, logical(1))))
  direct <- do.call(ns$fit_communication, c(args, list(pairs = pairs, seed = 20L)))
  stopifnot(identical(names(direct), ids), identical(lapply(direct, "[[", "prep"), lapply(first, "[[", "prep")))
  partial <- run(2L, group = NULL, seed = 51L)
  d <- diagnostics()
  stopifnot(identical(rownames(d), ids[2L]), identical(names(partial), ids),
            identical(partial[-2L], first[-2L]), partial[[2L]]$config$seed == 51L,
            identical(d$min_ess_bulk, 51L), identical(partial, readRDS(path)))

  path <- file.path(folder, "named.rds")
  csv <- file.path(folder, "named_convergence.csv")
  rownames(pairs) <- c("signal, 1", "signal / 2", "signal 3")
  first <- run(group = NULL)
  partial <- run(2L, group = NULL, seed = 52L)
  stopifnot(identical(names(partial), rownames(pairs)), identical(first[-2L], partial[-2L]),
            identical(rownames(diagnostics()), names(partial)), partial[[2L]]$config$seed == 52L)

  # Group labels take precedence over pair names, including numeric-looking IDs.
  path <- file.path(folder, "labels.rds")
  csv <- file.path(folder, "labels_convergence.csv")
  codes <- c("007", "7", "007")
  first <- run(group = codes)
  partial <- run(2L, group = factor(codes), seed = 55L)
  d <- diagnostics()
  stopifnot(identical(names(first), unique(codes)), identical(rownames(d), names(partial)),
            identical(d$group, unique(codes)), identical(first[["007"]], partial[["007"]]),
            partial[["7"]]$config$seed == 55L, partial[["007"]]$prep$P == 2L)
  unlink(folder, recursive = TRUE)
})
