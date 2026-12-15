library(scLRcomm)

counts <- rbind(L1 = c(1L, 0L, 2L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(3L, 0L, 1L, 2L), R3 = c(2L, 3L, 0L, 1L),
                other = c(10L, 8L, 15L, 4L))
colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
cells <- data.frame(cell_type = c("A", "B", "A", "B"), row.names = colnames(counts))
cells$libsize <- c(100L, 250L, 200L, 75L)
# R1 and R2 legitimately switch roles between groups. The first group's
# two rows are separated in the input, and the labels are out of order.
pairs <- data.frame(ligand = c("L1", "R1", "L1", "R2"),
                    receptor = c("R1", "R3", "R2", "R3"),
                    group = c("zeta", "beta", "zeta", "alpha"))

defaults <- formals(fit_communication_batch)
stopifnot(all(names(formals(fit_communication)) %in% names(defaults)),
          identical(defaults$pairs, quote(expr = )),
          identical(defaults$output, NULL),
          identical(defaults$parallel_chains, NULL), eval(defaults$threads_per_chain) == 1L)
for (f in list(fit_communication, fit_communication_batch, scLRcomm:::stan_fit)) {
  args <- formals(f)
  stopifnot(identical(args$method, "advi"), args$advi_iter == 10000L, args$advi_draws == 2000L)
}

expect_error <- function(expr, label = NULL) {
  result <- tryCatch(expr, error = identity)
  stopifnot(inherits(result, "error"))
  if (!is.null(label)) stopifnot(grepl(label, conditionMessage(result), fixed = TRUE))
}
expect_error(fit_communication_batch(counts = counts, cell_info = cells), "pairs")
expect_error(fit_communication_batch(NULL, counts, cells), "pairs")
for (n in list(0L, 1.5, NA_integer_)) {
  expect_error(fit_communication_batch(pairs, counts, cells, cores = n), "cores")
  expect_error(fit_communication_batch(pairs, counts, cells, method = "mcmc",
                                       parallel_chains = n), "parallel_chains")
}
expect_error(fit_communication_batch(pairs, counts, cells, method = "mcmc",
                                     cores = 1L, threads_per_chain = 2L), "cores")
expect_error(fit_communication_batch(pairs, counts, cells, method = "mcmc", cores = 2L,
                                     parallel_chains = 2L, threads_per_chain = 2L), "cores")
expect_error(fit_communication_batch(pairs, counts, cells, cores = 1L,
                                     threads_per_chain = 2L), "cores")
# ADVI budgets one fit per group, even with more parallel chains requested.
expect_error(fit_communication_batch(pairs, counts, cells, cores = 1L, parallel_chains = 4L,
                                     output = TRUE), "output")
for (f in list(fit_communication, fit_communication_batch)) {
  for (method in list("m", "ad", "other", NA_character_, c("advi", "mcmc"))) {
    expect_error(f(pairs[1L, ], counts, cells, method = method), "method")
  }
  expect_error(f(pairs[1L, ], counts, cells, advi_iter = 0L), "advi_iter")
  expect_error(f(pairs[1L, ], counts, cells, advi_draws = 1.5), "advi_draws")
  expect_error(f(pairs[1L, ], counts, cells, method = "ADVI", advi_draws = 3L,
                 posterior_draws = 4L), "posterior_draws")
  expect_error(f(pairs[1L, ], counts, cells, method = "MCMC", chains = 2L,
                 iter_sampling = 3L, posterior_draws = 7L), "posterior_draws")
}
for (k in list(NULL, NA, TRUE, "2", 0, -1, Inf, numeric(0), c(1, 2), matrix(2))) {
  expect_error(fit_communication_batch(pairs, counts, cells, kappa = k), "kappa")
  expect_error(fit_communication(pairs[1L, ], counts, cells, kappa = k), "kappa")
}
empty_label <- pairs
empty_label$group[1L] <- " "
expect_error(fit_communication_batch(empty_label, counts, cells), "group")
duplicated_pair <- rbind(pairs, transform(pairs[1L, ], group = "duplicate"))
expect_error(fit_communication_batch(duplicated_pair, counts, cells))
missing_gene <- pairs
missing_gene$receptor <- paste0("absent", seq_len(nrow(pairs)))
previous <- tempfile(fileext = ".rds")
saveRDS("previous result", previous)
expect_error(fit_communication_batch(missing_gene, counts, cells, output = previous), "No complete")
expect_error(fit_communication_batch(pairs, counts, cells["cell_type"], output = previous), "libsize")
stopifnot(identical(readRDS(previous), "previous result"))
unlink(previous)
self <- data.frame(ligand = "L1", receptor = "L1", group = "self_group")
expect_error(fit_communication_batch(self, counts, cells), "self_group")

# Drop one pair in zeta and the whole beta group without renaming alpha.
groups <- scLRcomm:::batch_pair_groups(pairs)
stopifnot(identical(names(groups), unique(pairs$group)),
          identical(names(scLRcomm:::batch_pair_groups(pairs[1:2])), "group_1"))
reduced <- counts[rownames(counts) != "R1", , drop = FALSE]
kept <- scLRcomm:::match_pair_groups(groups, rownames(reduced))
stopifnot(identical(names(kept), c("zeta", "alpha")), identical(kept$zeta$receptor, "R2"),
          identical(kept$alpha, groups$alpha), identical(scLRcomm:::match_pair_groups(groups, rownames(counts)), groups))

if (identical(Sys.getenv("SCLRCOMM_RUN_STAN_TESTS"), "true")) {
  # Default ADVI must propagate through the parallel workers and checkpoint.
  path <- tempfile(fileext = ".rds")
  vi <- fit_communication_batch(pairs[1:2, ], counts, cells, cores = 2L, output = path,
                                parallel_chains = 4L, advi_iter = 1000L, advi_draws = 8L,
                                posterior_draws = 3L, seed = 714L, refresh = 0L)
  stopifnot(identical(names(vi), c("zeta", "beta")), identical(vi, readRDS(path)))
  unlink(path)
  for (fit in vi) {
    stopifnot(identical(fit$config$method, "advi"), nrow(fit$draws) == 8L,
              length(fit$communication$draw_ids) == 3L,
              nrow(fit$communication$gene_activity) == fit$prep$N * fit$prep$G)
  }

  settings <- list(counts = counts, cell_info = cells, method = "mcmc", chains = 2L, iter_warmup = 5L,
                   iter_sampling = 5L, seed = 714L, refresh = 0L, max_treedepth = 2L,
                   posterior_draws = 3L)
  serial <- do.call(fit_communication_batch, c(list(pairs = pairs, cores = 1L), settings))
  path <- tempfile(fileext = ".rds")
  saved_groups <- list()
  parallel_fit <- withCallingHandlers(
    do.call(fit_communication_batch, c(list(pairs = pairs, cores = 2L, output = path), settings)),
    message = function(m) {
      if (startsWith(conditionMessage(m), "Saved group ")) {
        snapshot <- readRDS(path)
        stopifnot(identical(names(snapshot), intersect(names(serial), names(snapshot))))
        # Never checkpoint individual chains or a group awaiting recovery.
        for (group in names(snapshot)) {
          stopifnot(identical(snapshot[[group]]$draws, serial[[group]]$draws),
                    identical(snapshot[[group]]$communication, serial[[group]]$communication))
        }
        saved_groups[[length(saved_groups) + 1L]] <<- names(snapshot)
      }
    })
  stopifnot(identical(lengths(saved_groups), seq_along(serial)))
  stopifnot(identical(names(serial), unique(pairs$group)),
            identical(names(serial), names(parallel_fit)),
            identical(readRDS(path), parallel_fit))
  unlink(path)

  # Interrupt immediately after the first successful write on each execution path.
  for (cores in 1:2) {
    expect_error(withCallingHandlers(
      do.call(fit_communication_batch, c(list(pairs = pairs, cores = cores, output = path), settings)),
      message = function(m) {
        if (startsWith(conditionMessage(m), "Saved group ")) stop("test interruption")
      }), "test interruption")
    partial <- readRDS(path)
    stopifnot(length(partial) == 1L, names(partial) %in% names(serial),
              identical(partial[[1L]]$draws, serial[[names(partial)]]$draws))
    unlink(path)
  }

  used_seeds <- vapply(serial, function(x) x$config$seed, integer(1))
  stopifnot(used_seeds[1L] == settings$seed, !anyDuplicated(used_seeds))
  # Explicitly cap each group at one chain while allowing two groups to run.
  capped <- do.call(fit_communication_batch, c(list(pairs = pairs, cores = 2L,
                                                   parallel_chains = 1L), settings))
  stopifnot(identical(names(capped), names(serial)))
  screened <- do.call(fit_communication_batch, c(list(pairs = pairs, cores = 2L),
                                                 modifyList(settings, list(counts = reduced))))
  stopifnot(identical(names(screened), names(kept)), identical(screened$zeta$prep$genes, c("L1", "R2")),
            identical(screened$alpha$draws, serial$alpha$draws),
            identical(screened$zeta$prep$size_factor, serial$zeta$prep$size_factor))
  custom <- do.call(fit_communication_batch, c(list(pairs = pairs, cores = 2L,
                                                   kappa = 2.5), settings))
  for (fit in custom) {
    stopifnot(fit$config$kappa == 2.5, "log_phi[1]" %in% colnames(fit$draws),
              "log_phi[2]" %in% colnames(fit$draws), !"rho[1]" %in% colnames(fit$draws),
              nrow(fit$communication$gene_activity) == fit$prep$N * fit$prep$G)
  }
  depth <- cells$libsize
  for (group in names(serial)) {
    fit <- serial[[group]]
    stopifnot(parallel_fit[[group]]$config$parallel_chains == 2L,
              capped[[group]]$config$parallel_chains == 1L,
              identical(fit$diagnostic_summary$chain, seq_len(settings$chains)))
    for (other in list(parallel_fit[[group]], capped[[group]])) {
      stopifnot(identical(fit$config$seed, other$config$seed),
                identical(fit$draws, other$draws),
                identical(fit$diagnostic_summary, other$diagnostic_summary),
                identical(fit$parameter_summary, other$parameter_summary),
                identical(fit$communication, other$communication))
    }
    group_pairs <- pairs[pairs$group == group, c("ligand", "receptor")]
    stopifnot(inherits(fit, "scLRcomm"), identical(fit$prep$pairs$ligand, group_pairs$ligand),
              identical(fit$config$method, "mcmc"),
              fit$config$n_parameters == 1L + fit$prep$G * (fit$prep$K + fit$prep$H + 1L),
              fit$communication$theta_method == "product_of_lambda",
              nrow(fit$communication$lambda) == fit$prep$G * fit$prep$K,
              fit$config$parameter_counts[["delta_free"]] == 0L,
              identical(fit$prep$pairs$receptor, group_pairs$receptor),
              all(fit$prep$size_factor == depth / median(depth)),
              fit$config$parallel_chains == 1L, fit$config$threads_per_chain == 1L,
              nrow(fit$draws) == 10L, length(fit$communication$draw_ids) == 3L)
  }

  # A single group can use both cores and still reproduce a direct sequential fit.
  ungrouped <- pairs[pairs$group == "zeta", c("ligand", "receptor")]
  single <- do.call(fit_communication_batch, c(list(pairs = ungrouped, cores = 2L), settings))
  direct <- do.call(fit_communication, c(list(pairs = ungrouped, parallel_chains = 1L), settings))
  stopifnot(identical(names(single), "group_1"),
            single[[1L]]$config$parallel_chains == 2L,
            identical(single[[1L]]$config$seed, direct$config$seed),
            identical(single[[1L]]$diagnostic_summary, direct$diagnostic_summary),
            identical(single[[1L]]$draws, serial$zeta$draws),
            identical(single[[1L]]$communication, serial$zeta$communication),
            identical(single[[1L]]$draws, direct$draws),
            identical(single[[1L]]$communication, direct$communication))
}
