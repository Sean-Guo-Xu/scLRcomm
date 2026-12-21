library(scLRcomm)

counts <- rbind(L1 = c(1L, 0L, 2L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(3L, 0L, 1L, 2L), R3 = c(2L, 3L, 0L, 1L),
                other = c(10L, 8L, 15L, 4L))
colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
celltype <- c("A", "B", "A", "B")
libsize <- c(100L, 250L, 200L, 75L)
# R1 and R2 legitimately switch roles between groups. The first group's
# two rows are separated in the input, and the labels are out of order.
pairs <- data.frame(sendor = c("L1", "R1", "L1", "R2"),
                    receptor = c("R1", "R3", "R2", "R3"))
ids <- c("zeta", "beta", "zeta", "alpha")

defaults <- formals(fit_communication)
stopifnot(identical(getNamespaceExports("scLRcomm"), "fit_communication"),
          identical(tail(names(defaults), 1L), "cores"), identical(defaults$cores, 2L),
          identical(defaults$pairs, quote(expr = )),
          identical(defaults$group, NULL),
          !any(c("output", "pair_group", "start", "end") %in% names(defaults)),
          identical(defaults$parallel_chains, NULL), eval(defaults$threads_per_chain) == 1L)
for (f in list(fit_communication, scLRcomm:::stan_fit)) {
  args <- formals(f)
  stopifnot(identical(args$method, "advi"), args$advi_iter == 10000L, args$advi_draws == 2000L)
}

expect_error <- function(expr, label = NULL) {
  result <- tryCatch(expr, error = identity)
  stopifnot(inherits(result, "error"))
  if (!is.null(label)) stopifnot(grepl(label, conditionMessage(result), fixed = TRUE))
}
expect_error(fit_communication(counts = counts, libsize = libsize, celltype = celltype), "pairs")
expect_error(fit_communication(NULL, counts, libsize, celltype), "pairs")
for (n in list(0L, 1.5, NA_integer_)) {
  expect_error(fit_communication(pairs, counts, libsize, celltype, cores = n), "cores")
  expect_error(fit_communication(pairs, counts, libsize, celltype, method = "mcmc",
                                 parallel_chains = n), "parallel_chains")
}
expect_error(fit_communication(pairs, counts, libsize, celltype, method = "mcmc",
                               cores = 1L, threads_per_chain = 2L), "cores")
expect_error(fit_communication(pairs, counts, libsize, celltype, method = "mcmc", cores = 2L,
                               parallel_chains = 2L, threads_per_chain = 2L), "cores")
expect_error(fit_communication(pairs, counts, libsize, celltype, cores = 1L,
                               threads_per_chain = 2L), "cores")
expect_error(fit_communication(pairs, counts, libsize, celltype, group = ids, output = NULL), "output")
for (method in list("m", "ad", "other", NA_character_, c("advi", "mcmc"))) {
  expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, method = method), "method")
}
expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, advi_iter = 0L), "advi_iter")
expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, advi_draws = 1.5), "advi_draws")
expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, method = "ADVI", advi_draws = 3L,
                               posterior_draws = 4L), "posterior_draws")
expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, method = "MCMC", chains = 2L,
                               iter_sampling = 3L, posterior_draws = 7L), "posterior_draws")
for (k in list(NULL, NA, TRUE, "2", 0, -1, Inf, numeric(0), c(1, 2), matrix(2))) {
  expect_error(fit_communication(pairs, counts, libsize, celltype, kappa = k), "kappa")
}
# A vector of length ncol(counts) is invalid for two pair rows.
for (bad in list(ids, "zeta", c("zeta", " "), c("zeta", NA), c(1, 2.5),
                 c(1, Inf), c(TRUE, FALSE), matrix(c(1L, 2L)), list("a", "b"))) {
  expect_error(fit_communication(pairs[1:2, ], counts, libsize, celltype, group = bad), "group")
}
# R1 can switch roles between independent fits, but not in one joint fit.
expect_error(fit_communication(pairs[1:2, ], counts, libsize, celltype, group = c("joint", "joint")), "R1")
duplicated_pair <- rbind(pairs, pairs[1L, ])
expect_error(fit_communication(duplicated_pair, counts, libsize, celltype,
                               group = c(ids, "duplicate")), "duplicate")
missing_gene <- pairs
missing_gene$receptor <- paste0("absent", seq_len(nrow(pairs)))
expect_error(fit_communication(missing_gene, counts, libsize, celltype), "No complete")
expect_error(fit_communication(pairs, counts, libsize[-1], celltype), "libsize")
self <- data.frame(sendor = "L1", receptor = "L1")
expect_error(fit_communication(self, counts, libsize, celltype, group = "self_group"),
             "self_group")

# Drop one pair in zeta and the whole beta group without renaming alpha.
groups <- scLRcomm:::batch_pair_groups(pairs, ids)
individual <- scLRcomm:::batch_pair_groups(pairs)
stopifnot(identical(names(groups), unique(ids)),
          identical(names(groups$zeta), c("sendor", "receptor")),
          identical(groups$zeta$receptor, c("R1", "R2")),
          identical(names(individual), c("L1 -> R1", "R1 -> R3", "L1 -> R2", "R2 -> R3")),
          all(vapply(individual, nrow, integer(1)) == 1L))
named <- pairs
rownames(named) <- c("one", "two", "three", "four")
stopifnot(identical(names(scLRcomm:::batch_pair_groups(named)), rownames(named)))
# Labels follow pair row positions, independent of vector names and factor levels.
f_ids <- setNames(factor(ids, levels = c("alpha", "beta", "zeta", "unused")), rev(rownames(named)))
by_factor <- scLRcomm:::batch_pair_groups(named, f_ids)
stopifnot(identical(names(by_factor), unique(ids)),
          identical(by_factor$zeta$receptor, c("R1", "R2")),
          identical(by_factor$beta$sendor, "R1"))
rownames(named)[2L] <- " "
expect_error(scLRcomm:::batch_pair_groups(named), "Pair names")
ambiguous <- data.frame(sendor = c("A -> B", "A"), receptor = c("C", "B -> C"))
expect_error(scLRcomm:::batch_pair_groups(ambiguous), "Pair names")
reduced <- counts[rownames(counts) != "R1", , drop = FALSE]
stopifnot(identical(names(scLRcomm:::match_pair_groups(individual, rownames(reduced))),
                    c("L1 -> R2", "R2 -> R3")))
kept <- scLRcomm:::match_pair_groups(groups, rownames(reduced))
stopifnot(identical(names(kept), c("zeta", "alpha")), identical(kept$zeta$receptor, "R2"),
          identical(kept$alpha, groups$alpha), identical(scLRcomm:::match_pair_groups(groups, rownames(counts)), groups))

if (identical(Sys.getenv("SCLRCOMM_RUN_STAN_TESTS"), "true")) {
  check_result <- function(x, labels, method) {
    stopifnot(identical(names(x), c("activity", "diagnostics")),
              identical(names(x$activity), labels),
              is.data.frame(x$diagnostics), identical(rownames(x$diagnostics), labels),
              identical(x$diagnostics$group, labels), all(x$diagnostics$n_cells == ncol(counts)))
    tables <- c("theta", "lambda", "type_means", "cell_state", "gene_activity",
                "cell_endpoints", "cell_directions", "parameter_summary")
    for (fit in x$activity) {
      vars <- fit$parameter_summary$variable
      gene_precisions <- sprintf("log_phi[%d]", seq_along(fit$metadata$genes))
      stopifnot(all(vapply(fit[tables], is.data.frame, logical(1))),
                sum(vars == "mu_phi") == 1L,
                setequal(vars[startsWith(vars, "log_phi[")], gene_precisions),
                !any(c("prep", "draws", "draw_ids", "communication", "diagnostic_summary") %in% names(fit)),
                identical(fit$metadata$method, method),
                fit$metadata$reference_depth == median(libsize),
                setequal(fit$metadata$type_levels, unique(celltype)),
                setequal(fit$gene_activity$cell_id, colnames(counts)),
                nrow(fit$gene_activity) == ncol(counts) * length(fit$metadata$genes))
    }
  }

  # ADVI budgets one fit per worker, even with more parallel chains requested.
  vi <- fit_communication(pairs[1:2, ], Matrix::Matrix(counts, sparse = TRUE), libsize, celltype,
                          batch = c("X", "X", "Y", "Y"),
                          group = ids[1:2], cores = 2L,
                          parallel_chains = 4L, advi_iter = 1000L, advi_draws = 8L,
                          posterior_draws = 3L, seed = 714L, refresh = 0L)
  check_result(vi, c("zeta", "beta"), "advi")
  stopifnot(all(vi$diagnostics$advi_draws == 8L), all(vi$diagnostics$advi_iter == 1000L),
            all(c("elbo_converged", "iterations", "importance_ess", "max_weight") %in%
                  names(vi$diagnostics)))

  # Three pair labels select two fits. Both fits use every cell and batch.
  joint <- fit_communication(
    pairs[1:3, ], counts, libsize, celltype, batch = c("X", "Y", "Y", "X"),
    group = f_ids[1:3], cores = 2L, advi_iter = 1000L, advi_draws = 8L,
    posterior_draws = 3L, seed = 715L, refresh = 0L
  )
  check_result(joint, c("zeta", "beta"), "advi")
  for (key in names(joint$activity)) {
    fit <- joint$activity[[key]]
    stopifnot(identical(fit$metadata$batch_levels, c("X", "Y")),
              identical(unique(fit$theta$receptor), groups[[key]]$receptor))
  }

  settings <- list(counts = counts, libsize = libsize, celltype = celltype,
                   group = ids, method = "mcmc", chains = 2L, iter_warmup = 5L,
                   iter_sampling = 5L, seed = 714L, refresh = 0L, max_treedepth = 2L,
                   posterior_draws = 3L)
  serial <- do.call(fit_communication, c(list(pairs = pairs, cores = 1L), settings))
  check_result(serial, unique(ids), "mcmc")
  d <- serial$diagnostics
  stopifnot(all(d$chains == settings$chains), all(d$iter_warmup == settings$iter_warmup),
            all(d$iter_sampling == settings$iter_sampling),
            identical(d$pairs, c("L1 -> R1 | L1 -> R2", "R1 -> R3", "R2 -> R3")),
            all(c("max_rhat", "min_ess_bulk", "min_ess_tail", "num_divergent",
                  "num_max_treedepth", "min_ebfmi", "n_incomplete") %in% names(d)))
  used_seeds <- vapply(serial$activity, function(x) x$metadata$seed, integer(1))
  stopifnot(used_seeds[1L] == settings$seed, !anyDuplicated(used_seeds))
  for (key in names(serial$activity)) {
    fit <- serial$activity[[key]]
    edge <- pairs[ids == key, ]
    genes <- unique(c(edge$sendor, edge$receptor))
    stopifnot(identical(fit$metadata$genes, genes),
              nrow(fit$theta) == nrow(edge) * length(unique(celltype))^2,
              nrow(fit$lambda) == length(genes) * length(unique(celltype)),
              !any(endsWith(fit$parameter_summary$variable, "__")))
  }

  # Both chain schedules must return identical summaries in input order.
  parallel_fit <- do.call(fit_communication, c(list(pairs = pairs, cores = 2L), settings))
  capped <- do.call(fit_communication, c(list(pairs = pairs, cores = 2L,
                                             parallel_chains = 1L), settings))
  for (other in list(parallel_fit, capped)) {
    check_result(other, unique(ids), "mcmc")
    stopifnot(identical(serial$diagnostics, other$diagnostics))
    for (key in names(serial$activity)) {
      fit <- serial$activity[[key]]
      compare <- other$activity[[key]]
      stopifnot(identical(fit$metadata$seed, compare$metadata$seed),
                identical(fit$parameter_summary, compare$parameter_summary),
                identical(fit$gene_activity, compare$gene_activity),
                identical(fit$theta, compare$theta), identical(fit$cell_directions, compare$cell_directions))
    }
  }
  screened <- do.call(fit_communication, c(list(pairs = pairs, cores = 2L),
                                           modifyList(settings, list(counts = reduced))))
  check_result(screened, names(kept), "mcmc")
  stopifnot(identical(screened$activity$zeta$metadata$genes, c("L1", "R2")),
            identical(screened$activity$alpha, serial$activity$alpha))
  custom <- do.call(fit_communication, c(list(pairs = pairs, cores = 2L,
                                             kappa = 2.5), settings))
  for (fit in custom$activity) {
    vars <- fit$parameter_summary$variable
    stopifnot(fit$metadata$kappa == 2.5, all(c("log_phi[1]", "log_phi[2]") %in% vars),
              !"rho[1]" %in% vars)
  }

  # One joint fit still returns a list with the same ID for both core budgets.
  shared <- pairs[ids == "zeta", ]
  settings$group <- NULL
  inputs <- c(list(pairs = shared, group = rep("zeta", nrow(shared))), settings)
  single <- do.call(fit_communication, c(inputs, list(cores = 2L)))
  direct <- do.call(fit_communication, c(inputs, list(cores = 1L)))
  check_result(single, "zeta", "mcmc")
  check_result(direct, "zeta", "mcmc")
  stopifnot(identical(single$diagnostics, direct$diagnostics),
            identical(single$activity$zeta$gene_activity, serial$activity$zeta$gene_activity),
            identical(single$activity$zeta$parameter_summary, direct$activity$zeta$parameter_summary),
            identical(single$activity$zeta$theta, direct$activity$zeta$theta))

  # With NULL group, even pairs sharing a ligand are fitted independently.
  separate <- do.call(fit_communication, c(list(pairs = shared, cores = 2L), settings))
  refs <- do.call(fit_communication, c(list(pairs = shared, cores = 1L), settings))
  check_result(separate, c("L1 -> R1", "L1 -> R2"), "mcmc")
  check_result(refs, names(separate$activity), "mcmc")
  for (i in seq_len(nrow(shared))) {
    fit <- separate$activity[[i]]
    stopifnot(length(fit$metadata$genes) == 2L, fit$metadata$seed == settings$seed + i - 1L,
              identical(fit$gene_activity, refs$activity[[i]]$gene_activity))
  }

  # Integer labels follow the first occurrence in pairs, regardless of cell count.
  group_id <- c(7L, 2L, 7L)
  inputs <- c(list(pairs = pairs[1:3, ], group = group_id, parallel_chains = 1L), settings)
  grouped <- do.call(fit_communication, c(inputs, list(cores = 1L)))
  by_pair <- do.call(fit_communication, c(inputs, list(cores = 2L)))
  check_result(grouped, c("7", "2"), "mcmc")
  check_result(by_pair, c("7", "2"), "mcmc")
  stopifnot(identical(grouped$diagnostics, by_pair$diagnostics))
  for (key in names(grouped$activity)) {
    sel <- group_id == as.integer(key)
    fit <- grouped$activity[[key]]
    stopifnot(identical(fit$gene_activity, by_pair$activity[[key]]$gene_activity),
              nrow(fit$theta) == sum(sel) * length(unique(celltype))^2)
  }
}
