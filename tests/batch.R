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

defaults <- formals(fit_communication_batch)
stopifnot(all(names(formals(fit_communication)) %in% names(defaults)),
          identical(defaults$pairs, quote(expr = )),
          identical(defaults$output, NULL), identical(defaults$group, NULL),
          !"pair_group" %in% names(defaults),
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
expect_error(fit_communication_batch(counts = counts, libsize = libsize, celltype = celltype), "pairs")
expect_error(fit_communication_batch(NULL, counts, libsize, celltype), "pairs")
for (n in list(0L, 1.5, NA_integer_)) {
  expect_error(fit_communication_batch(pairs, counts, libsize, celltype, cores = n), "cores")
  expect_error(fit_communication_batch(pairs, counts, libsize, celltype, method = "mcmc",
                                       parallel_chains = n), "parallel_chains")
}
expect_error(fit_communication_batch(pairs, counts, libsize, celltype, method = "mcmc",
                                     cores = 1L, threads_per_chain = 2L), "cores")
expect_error(fit_communication_batch(pairs, counts, libsize, celltype, method = "mcmc", cores = 2L,
                                     parallel_chains = 2L, threads_per_chain = 2L), "cores")
expect_error(fit_communication_batch(pairs, counts, libsize, celltype, cores = 1L,
                                     threads_per_chain = 2L), "cores")
# ADVI budgets one fit per group, even with more parallel chains requested.
expect_error(fit_communication_batch(pairs, counts, libsize, celltype, cores = 1L, parallel_chains = 4L,
                                     group = ids, output = TRUE), "output")
for (f in list(fit_communication, fit_communication_batch)) {
  for (method in list("m", "ad", "other", NA_character_, c("advi", "mcmc"))) {
    expect_error(f(pairs[1L, ], counts, libsize, celltype, method = method), "method")
  }
  expect_error(f(pairs[1L, ], counts, libsize, celltype, advi_iter = 0L), "advi_iter")
  expect_error(f(pairs[1L, ], counts, libsize, celltype, advi_draws = 1.5), "advi_draws")
  expect_error(f(pairs[1L, ], counts, libsize, celltype, method = "ADVI", advi_draws = 3L,
                 posterior_draws = 4L), "posterior_draws")
  expect_error(f(pairs[1L, ], counts, libsize, celltype, method = "MCMC", chains = 2L,
                 iter_sampling = 3L, posterior_draws = 7L), "posterior_draws")
}
for (k in list(NULL, NA, TRUE, "2", 0, -1, Inf, numeric(0), c(1, 2), matrix(2))) {
  expect_error(fit_communication_batch(pairs, counts, libsize, celltype, kappa = k), "kappa")
  expect_error(fit_communication(pairs[1L, ], counts, libsize, celltype, kappa = k), "kappa")
}
for (f in list(fit_communication, fit_communication_batch)) {
  # A vector of length ncol(counts) is invalid for two pair rows.
  for (bad in list(ids, "zeta", c("zeta", " "), c("zeta", NA), c(1, 2.5),
                   c(1, Inf), c(TRUE, FALSE), matrix(c(1L, 2L)), list("a", "b"))) {
    expect_error(f(pairs[1:2, ], counts, libsize, celltype, group = bad), "group")
  }
  # R1 can switch roles between independent fits, but not in one joint fit.
  expect_error(f(pairs[1:2, ], counts, libsize, celltype, group = c("joint", "joint")), "R1")
}
duplicated_pair <- rbind(pairs, pairs[1L, ])
expect_error(fit_communication_batch(duplicated_pair, counts, libsize, celltype,
                                     group = c(ids, "duplicate")), "duplicate")
missing_gene <- pairs
missing_gene$receptor <- paste0("absent", seq_len(nrow(pairs)))
previous <- tempfile(fileext = ".rds")
saveRDS("previous result", previous)
expect_error(fit_communication_batch(missing_gene, counts, libsize, celltype, output = previous), "No complete")
expect_error(fit_communication_batch(pairs, counts, libsize[-1], celltype, output = previous), "libsize")
stopifnot(identical(readRDS(previous), "previous result"))
unlink(previous)
self <- data.frame(sendor = "L1", receptor = "L1")
expect_error(fit_communication_batch(self, counts, libsize, celltype, group = "self_group"),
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

# Completed fits retain input order even when workers finish out of order.
labels <- c("007", "7", "2", "beta", "alpha", "case / B")
pending <- vector("list", 6L)
pending[[6L]] <- 6L
pending[[2L]] <- 2L
pending[[1L]] <- 1L
partial <- scLRcomm:::batch_results(pending, labels)
stopifnot(identical(partial, list("007" = 1L, "7" = 2L, "case / B" = 6L)))

if (identical(Sys.getenv("SCLRCOMM_RUN_STAN_TESTS"), "true")) {
  # Default ADVI must propagate through the parallel workers and checkpoint.
  path <- tempfile(fileext = ".rds")
  vi <- fit_communication_batch(pairs[1:2, ], counts, libsize, celltype,
                                batch = c("X", "X", "Y", "Y"),
                                group = ids[1:2], cores = 2L, output = path,
                                parallel_chains = 4L, advi_iter = 1000L, advi_draws = 8L,
                                posterior_draws = 3L, seed = 714L, refresh = 0L)
  stopifnot(identical(names(vi), c("zeta", "beta")), identical(vi, readRDS(path)))
  unlink(path)
  for (fit in vi) {
    stopifnot(identical(fit$config$method, "advi"), nrow(fit$draws) == 8L,
              length(fit$communication$draw_ids) == 3L,
              fit$prep$H == 2L, is.null(fit$prep$cells$group),
              nrow(fit$communication$gene_activity) == fit$prep$N * fit$prep$G)
  }

  # Three pair labels select two fits. Both fits use every cell and batch.
  joint <- fit_communication_batch(
    pairs[1:3, ], counts, libsize, celltype, batch = c("X", "Y", "Y", "X"),
    group = f_ids[1:3],
    cores = 2L, output = path, advi_iter = 1000L, advi_draws = 8L, posterior_draws = 3L,
    seed = 715L, refresh = 0L
  )
  stopifnot(identical(names(joint), c("zeta", "beta")), identical(joint, readRDS(path)))
  unlink(path)
  for (key in names(joint)) {
    fit <- joint[[key]]
    p <- fit$prep
    stopifnot(p$N == ncol(counts), p$H == 2L, identical(p$cells$cell_id, colnames(counts)),
              identical(p$cells$type, celltype), is.null(p$cells$group),
              identical(p$pairs$receptor, groups[[key]]$receptor),
              identical(p$cells$nCount_RNA, as.numeric(libsize)),
              setequal(fit$communication$gene_activity$cell_id, colnames(counts)))
  }

  settings <- list(counts = counts, libsize = libsize, celltype = celltype,
                   group = ids, method = "mcmc", chains = 2L, iter_warmup = 5L,
                   iter_sampling = 5L, seed = 714L, refresh = 0L, max_treedepth = 2L,
                   posterior_draws = 3L)
  serial <- do.call(fit_communication_batch, c(list(pairs = pairs, cores = 1L), settings))
  path <- tempfile(fileext = ".rds")
  csv <- sub("\\.rds$", "_convergence.csv", path)
  saved_groups <- list()
  parallel_fit <- withCallingHandlers(
    do.call(fit_communication_batch, c(list(pairs = pairs, cores = 2L, output = path), settings)),
    message = function(m) {
      if (startsWith(conditionMessage(m), "Saved group ")) {
        snapshot <- readRDS(path)
        diagnostics <- read.csv(csv, row.names = 1L)
        stopifnot(identical(names(snapshot), intersect(names(serial), names(snapshot))),
                  identical(rownames(diagnostics), names(snapshot)),
                  identical(diagnostics$group, names(snapshot)))
        # Never checkpoint individual chains or a group awaiting recovery.
        for (group in names(snapshot)) {
          stopifnot(identical(snapshot[[group]]$draws, serial[[group]]$draws),
                    identical(snapshot[[group]]$communication, serial[[group]]$communication))
        }
        saved_groups[[length(saved_groups) + 1L]] <<- names(snapshot)
      }
    })
  stopifnot(identical(lengths(saved_groups), seq_along(serial)))
  stopifnot(identical(names(serial), unique(ids)),
            identical(names(serial), names(parallel_fit)),
            identical(readRDS(path), parallel_fit))
  unlink(c(path, csv))

  # Interrupt immediately after the first successful write on each execution path.
  for (cores in 1:2) {
    expect_error(withCallingHandlers(
      do.call(fit_communication_batch, c(list(pairs = pairs, cores = cores, output = path), settings)),
      message = function(m) {
        if (startsWith(conditionMessage(m), "Saved group ")) stop("test interruption")
      }), "test interruption")
    partial <- readRDS(path)
    stopifnot(length(partial) == 1L, names(partial) %in% names(serial),
              identical(read.csv(csv)$group, names(partial)),
              identical(partial[[1L]]$draws, serial[[names(partial)]]$draws))
    unlink(c(path, csv))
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
  for (group in names(serial)) {
    fit <- serial[[group]]
    stopifnot(parallel_fit[[group]]$config$parallel_chains == 2L,
              capped[[group]]$config$parallel_chains == 1L,
              identical(fit$diagnostic_summary$chain, seq_len(settings$chains)))
    for (other in list(parallel_fit[[group]], capped[[group]])) {
      stopifnot(identical(fit$config$seed, other$config$seed),
                identical(fit$draws, other$draws),
                identical(fit$prep, other$prep),
                identical(fit$diagnostic_summary, other$diagnostic_summary),
                identical(fit$parameter_summary, other$parameter_summary),
                identical(fit$communication, other$communication))
    }
    group_pairs <- pairs[ids == group, ]
    stopifnot(inherits(fit, "scLRcomm"), identical(fit$prep$pairs$ligand, group_pairs$sendor),
              identical(fit$config$method, "mcmc"),
              fit$config$n_parameters == 1L + fit$prep$G * (fit$prep$K + fit$prep$H + 1L),
              fit$communication$theta_method == "product_of_lambda",
              nrow(fit$communication$lambda) == fit$prep$G * fit$prep$K,
              fit$config$parameter_counts[["delta_free"]] == 0L,
              identical(fit$prep$pairs$receptor, group_pairs$receptor),
              all(fit$prep$size_factor == libsize / median(libsize)),
              fit$config$parallel_chains == 1L, fit$config$threads_per_chain == 1L,
              nrow(fit$draws) == 10L, length(fit$communication$draw_ids) == 3L)
  }

  # One joint fit still returns a list with the same ID on both entry points.
  shared <- pairs[ids == "zeta", ]
  settings$group <- NULL
  inputs <- c(list(pairs = shared, group = rep("zeta", nrow(shared))), settings)
  single <- do.call(fit_communication_batch, c(inputs, list(cores = 2L)))
  direct <- do.call(fit_communication, c(inputs, list(parallel_chains = 1L)))
  stopifnot(identical(names(single), "zeta"), identical(names(direct), "zeta"),
            single$zeta$config$parallel_chains == 2L,
            identical(single$zeta$config$seed, direct$zeta$config$seed),
            identical(single$zeta$diagnostic_summary, direct$zeta$diagnostic_summary),
            identical(single$zeta$draws, serial$zeta$draws),
            identical(single$zeta$communication, serial$zeta$communication),
            identical(single$zeta$draws, direct$zeta$draws),
            identical(single$zeta$communication, direct$zeta$communication))

  # With NULL group, even pairs sharing a ligand are fitted independently.
  separate <- do.call(fit_communication_batch, c(list(pairs = shared, cores = 2L), settings))
  refs <- do.call(fit_communication, c(list(pairs = shared, parallel_chains = 1L), settings))
  stopifnot(identical(names(separate), c("L1 -> R1", "L1 -> R2")),
            identical(names(separate), names(refs)))
  for (i in seq_len(nrow(shared))) {
    stopifnot(separate[[i]]$prep$P == 1L, separate[[i]]$config$seed == settings$seed + i - 1L,
              identical(separate[[i]]$draws, refs[[i]]$draws))
  }

  # Integer labels follow the first occurrence in pairs, regardless of cell count.
  group_id <- c(7L, 2L, 7L)
  inputs <- c(list(pairs = pairs[1:3, ], group = group_id, parallel_chains = 1L), settings)
  grouped <- do.call(fit_communication, inputs)
  by_pair <- do.call(fit_communication_batch, c(inputs, list(cores = 2L)))
  stopifnot(identical(names(grouped), c("7", "2")), identical(names(by_pair), names(grouped)))
  for (key in names(grouped)) {
    sel <- group_id == as.integer(key)
    fit <- grouped[[key]]
    stopifnot(inherits(fit, "scLRcomm"), identical(fit$prep, by_pair[[key]]$prep),
              identical(fit$draws, by_pair[[key]]$draws), is.null(fit$prep$cells$group),
              fit$prep$P == sum(sel), fit$prep$reference_depth == median(libsize),
              identical(fit$prep$cells$cell_id, colnames(counts)),
              nrow(fit$communication$theta) == sum(sel) * length(unique(celltype))^2)
  }
}
