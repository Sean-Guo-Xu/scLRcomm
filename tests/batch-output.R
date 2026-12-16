library(scLRcomm)

# Compare serial fits with reverse-order parallel collection without invoking Stan.
local({
  ns <- new.env(parent = asNamespace("scLRcomm"))
  for (nm in c("fit_communication", "batch_group_runner")) {
    fun <- get(nm, envir = ns)
    environment(fun) <- ns
    ns[[nm]] <- fun
  }
  ns$fit_prepared <- function(object, controls, posterior_draws) {
    object$config <- controls
    object$config$parameter_counts <- c(s_tau = 1L)
    object$parameter_summary <- data.frame(variable = c("lp__", "s_tau"), rhat = c(10, 1.01),
                                           ess_bulk = controls$seed, ess_tail = 123)
    object$diagnostic_summary <- if (controls$method == "mcmc") {
      data.frame(num_divergent = 0L, num_max_treedepth = 0L, ebfmi = 0.7)
    } else {
      data.frame(elbo_converged = FALSE, iterations = 100L, importance_ess = 8, max_weight = 0.3)
    }
    object$draws <- matrix(1, 5L, 1L)
    object$communication <- list(draw_ids = 1:5, theta = object$prep$pairs,
                                  lambda = 1, type_means = 2, cell_state = 3, gene_activity = 4,
                                  cell_endpoints = 5, cell_directions = 6, type_activity = 1)
    object
  }
  ns$fit_batch_chains <- function(jobs, controls, workers, kappa, posterior_draws, collect) {
    stopifnot(workers == 2L, controls$parallel_chains == 2L, length(jobs) %in% 1:2)
    controls$kappa <- kappa
    runner <- ns$batch_group_runner(controls, posterior_draws)
    for (i in rev(seq_along(jobs))) collect(i, runner(jobs[[i]]))
  }
  counts <- matrix(1L, nrow = 4, ncol = 5,
                   dimnames = list(c("L", "R1", "R2", "R3"), letters[1:5]))
  pairs <- data.frame(sendor = "L", receptor = c("R1", "R2", "R3"))
  labels <- c("007", "7", "007")
  args <- list(pairs = pairs, counts = counts, libsize = 10:14, celltype = c("A", "B", "A", "B", "A"),
               group = labels, method = "mcmc", seed = 20L, chains = 4L,
               iter_warmup = 100L, iter_sampling = 50L)
  direct <- do.call(ns$fit_communication, c(args, list(cores = 1L)))
  stopifnot(identical(names(direct), c("activity", "diagnostics")),
            identical(names(direct$activity), unique(labels)),
            identical(rownames(direct$diagnostics), unique(labels)),
            identical(direct$diagnostics$group, unique(labels)),
            identical(direct$diagnostics$pairs, c("L -> R1 | L -> R3", "L -> R2")),
            identical(direct$diagnostics$min_ess_bulk, c(20, 21)),
            all(direct$diagnostics$chains == 4L), all(direct$diagnostics$iter_warmup == 100L),
            all(direct$diagnostics$iter_sampling == 50L),
            all(direct$diagnostics$n_cells == 5L), all(direct$diagnostics$max_rhat == 1.01))
  for (x in direct$activity) {
    stopifnot(setequal(names(x), c("theta", "lambda", "type_means", "cell_state", "gene_activity",
                                    "cell_endpoints", "cell_directions", "parameter_summary", "metadata")),
              identical(x$parameter_summary$variable, "s_tau"), x$metadata$method == "mcmc",
              identical(x$metadata$type_levels, c("A", "B")), x$metadata$reference_depth == 12)
  }
  parallel_fit <- do.call(ns$fit_communication, args)
  stopifnot(identical(parallel_fit, direct))

  # A single group can still run several chains at once.
  args$group <- rep("joint", nrow(pairs))
  joint <- do.call(ns$fit_communication, args)
  stopifnot(identical(names(joint$activity), "joint"), nrow(joint$activity$joint$theta) == 3L,
            identical(rownames(joint$diagnostics), "joint"),
            identical(joint, do.call(ns$fit_communication, c(args, list(cores = 1L)))))

  args$method <- "advi"
  args$group <- NULL
  rownames(args$pairs) <- c("signal, 1", "deparse.level", "signal / 2")
  vi <- do.call(ns$fit_communication, c(args, list(cores = 1L)))
  stopifnot(identical(names(vi$activity), rownames(args$pairs)),
            identical(rownames(vi$diagnostics), names(vi$activity)),
            identical(vi$diagnostics$group, names(vi$activity)),
            all(!vi$diagnostics$elbo_converged), all(vi$diagnostics$importance_ess == 8),
            !("max_rhat" %in% names(vi$diagnostics)))
  args$pairs <- args$pairs[2L, , drop = FALSE]
  one <- do.call(ns$fit_communication, args)
  stopifnot(identical(names(one$activity), "deparse.level"), nrow(one$diagnostics) == 1L)
})
