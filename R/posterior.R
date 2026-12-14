# Summarise columns on their reporting scale. Each row is one matched draw.
posterior_rows <- function(keys, values, log_scale = FALSE) {
  if (log_scale) values <- exp(values)
  if (any(!is.finite(values))) stop("Non-finite posterior score.", call. = FALSE)
  qs <- matrixStats::colQuantiles(values, probs = c(0.025, 0.5, 0.975),
                                  drop = FALSE, useNames = FALSE)
  data.frame(keys, mean = colMeans(values), median = qs[, 2L],
             q025 = qs[, 1L], q975 = qs[, 3L], row.names = NULL)
}

bind_posterior_rows <- function(rows) {
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# For saved 0.0.17 fits only. These fits used empirical type averages of Z.
# Current fits read log_lambda from Stan and recover each state just once.
type_activity_draws <- function(p, n_draws, cell_blocks, recover, cache_limit = 2e6) {
  cache <- as.double(n_draws) * p$N * p$G <= cache_limit
  # Large fits replay the same draws when projecting to partner types.
  # This avoids keeping a full draws x cells x genes array in memory.
  if (!cache) {
    initial <- get(".Random.seed", envir = .GlobalEnv)
    on.exit(assign(".Random.seed", initial, envir = .GlobalEnv))
  }
  saved <- if (cache) vector("list", p$G)
  log_means <- vector("list", p$G)
  log_n <- log(tabulate(p$type, nbins = p$K))
  for (g in seq_len(p$G)) {
    message(sprintf("Recovering %s (%d cells, %d posterior draws).", p$genes[g], p$N, n_draws))
    sums <- matrix(-Inf, n_draws, p$K)
    if (cache) saved[[g]] <- vector("list", length(cell_blocks))
    for (b in seq_along(cell_blocks)) {
      cells <- cell_blocks[[b]]
      log_z <- recover(g, cells)
      if (cache) saved[[g]][[b]] <- log_z
      types <- p$type[cells]
      for (i in unique(types)) {
        part <- matrixStats::rowLogSumExps(log_z[, types == i, drop = FALSE], useNames = FALSE)
        sums[, i] <- log_add(sums[, i], part)
      }
    }
    log_means[[g]] <- sweep(sums, 2L, log_n, "-")
  }
  list(log_means = log_means, saved = saved)
}

posterior_communication <- function(object, n_draws = NULL, seed = 20261126L) {
  if (!inherits(object, "scLRcomm") || !is.matrix(object$draws) ||
      !is.numeric(object$draws) || nrow(object$draws) < 1L) {
    stop("Fit the scLRcomm object before computing its posterior scores.", call. = FALSE)
  }
  total <- nrow(object$draws)
  if (is.null(n_draws)) n_draws <- total
  if (!is.numeric(n_draws) || length(n_draws) != 1L || !is.finite(n_draws) ||
      n_draws != floor(n_draws) || n_draws < 1L || n_draws > total) {
    stop("n_draws must be a whole number from 1 to the number of fitted draws.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed != floor(seed) || seed < 0 || seed > .Machine$integer.max) {
    stop("seed must be a nonnegative integer in the R integer range.", call. = FALSE)
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  draw_ids <- if (n_draws == total) seq_len(total) else sort(sample.int(total, n_draws))
  draws <- object$draws[draw_ids, , drop = FALSE]
  p <- object$prep
  types <- p$type_levels
  # Limits working draw-by-cell and draw-by-direction matrices for larger fits.
  block_size <- max(1L, floor(1e6 / n_draws))
  blocks <- function(n) split(seq_len(n), (seq_len(n) - 1L) %/% block_size)
  cell_blocks <- blocks(p$N)
  block <- type_mean_block(draws, object$config$model)
  fitted_means <- !is.null(block)
  log_means <- if (fitted_means) {
    lapply(seq_len(p$G), function(g) gene_log_means(p, draws, g, block))
  }
  recover <- function(g, cells) {
    posterior_cell_state(p, draws, g, cells, kappa = object$config$kappa,
                         shared_phi = isTRUE(object$config$shared_phi),
                         log_lambda = if (fitted_means) log_means[[g]] else NULL)
  }
  saved <- NULL
  if (!fitted_means) {
    by_type <- type_activity_draws(p, n_draws, cell_blocks, recover)
    log_means <- by_type$log_means
    saved <- by_type$saved
  }
  # Each partner type contributes its reference weight.
  log_reference <- lapply(seq_len(p$G), function(g) {
    w <- if (p$role[g] == "L") p$pi_L else p$pi_R
    matrixStats::rowLogSumExps(sweep(log_means[[g]], 2L, log(w), "+"), useNames = FALSE)
  })
  type_summary <- lapply(seq_len(p$G), function(g) {
    posterior_rows(data.frame(gene = p$genes[g], role = p$role[g], cell_type = types),
                   log_means[[g]], log_scale = !identical(block, "a"))
  })
  coords <- p$cell_pairs
  # Fits saved with a subset of directions retain the same global draws.
  if (NROW(coords) != p$K^2) {
    coords <- all_cell_type_pairs(types)
    object$prep$cell_pairs <- coords
  }
  pair_labels <- p$pairs[c("ligand", "receptor")]
  theta <- type_means <- states <- activity <- endpoints <- directed <- list()

  for (pair in seq_len(p$P)) {
    lig <- p$pairs$ligand_idx[pair]
    rec <- p$pairs$receptor_idx[pair]
    for (rows in blocks(nrow(coords))) {
      ij <- coords[rows, , drop = FALSE]
      log_theta <- log_means[[lig]][, ij$sender_idx, drop = FALSE] +
                   log_means[[rec]][, ij$receiver_idx, drop = FALSE]
      keys <- data.frame(ligand = pair_labels$ligand[pair], receptor = pair_labels$receptor[pair],
                         sender = ij$sender, receiver = ij$receiver)
      theta[[length(theta) + 1L]] <- posterior_rows(keys, log_theta, log_scale = TRUE)
    }
  }

  # All pairs sharing a gene use the same cell draws and matched partner means.
  for (g in seq_len(p$G)) {
    role <- p$role[g]
    sending <- role == "L"
    gene <- p$genes[g]
    pair_ids <- if (sending) which(p$pairs$ligand_idx == g) else which(p$pairs$receptor_idx == g)
    partners <- if (sending) p$pairs$receptor_idx else p$pairs$ligand_idx
    own_type <- if (sending) coords$sender_idx else coords$receiver_idx
    other_type <- if (sending) coords$receiver_idx else coords$sender_idx
    for (pair in pair_ids) {
      keys <- data.frame(ligand = pair_labels$ligand[pair], receptor = pair_labels$receptor[pair],
                         role = role, cell_type = types)
      log_endpoint <- sweep(log_means[[g]], 1L, log_reference[[partners[pair]]], "+")
      type_means[[length(type_means) + 1L]] <- posterior_rows(keys, log_endpoint, log_scale = TRUE)
    }
    if (fitted_means) message(sprintf("Recovering %s (%d cells, %d posterior draws).", gene, p$N, n_draws))
    for (b in seq_along(cell_blocks)) {
      cells <- cell_blocks[[b]]
      keys <- data.frame(cell_id = p$cells$cell_id[cells], cell_type = types[p$type[cells]])
      log_u <- if (is.null(saved)) recover(g, cells) else saved[[g]][[b]]
      states[[length(states) + 1L]] <- posterior_rows(data.frame(keys, gene = gene), log_u, TRUE)
      log_signal <- log_u
      if (fitted_means) {
        # Recover Z = lambda * u at the matching global draw. The remaining
        # multiplier for each direction is only the partner's type mean.
        log_signal <- log_u + log_means[[g]][, p$type[cells], drop = FALSE]
        activity[[length(activity) + 1L]] <- posterior_rows(data.frame(keys, gene = gene),
                                                           log_signal, TRUE)
      }
      for (pair in pair_ids) {
        h <- partners[pair]
        labels <- data.frame(keys, ligand = pair_labels$ligand[pair],
                             receptor = pair_labels$receptor[pair], role = role)
        log_z <- sweep(log_signal, 1L, log_reference[[h]], "+")
        endpoints[[length(endpoints) + 1L]] <- posterior_rows(labels, log_z, TRUE)
        for (i in seq_len(nrow(coords))) {
          use <- which(p$type[cells] == own_type[i])
          if (!length(use)) next
          edge <- labels[use, , drop = FALSE]
          edge$sender <- coords$sender[i]
          edge$receiver <- coords$receiver[i]
          log_z <- sweep(log_signal[, use, drop = FALSE], 1L, log_means[[h]][, other_type[i]], "+")
          directed[[length(directed) + 1L]] <- posterior_rows(edge, log_z, TRUE)
        }
      }
    }
  }
  states <- bind_posterior_rows(states)
  object$communication <- list(
    draw_ids = draw_ids, seed = as.integer(seed),
    theta = bind_posterior_rows(theta),
    type_means = bind_posterior_rows(type_means), cell_state = states,
    gene_activity = if (fitted_means) bind_posterior_rows(activity) else states,
    cell_endpoints = bind_posterior_rows(endpoints),
    cell_directions = bind_posterior_rows(directed)
  )
  if (identical(block, "log_lambda")) {
    object$communication$lambda <- bind_posterior_rows(type_summary)
    object$communication$type_activity <- object$communication$lambda
    object$communication$theta_method <- "product_of_lambda"
  } else if (identical(block, "a")) {
    object$communication$type_effects <- bind_posterior_rows(type_summary)
  } else {
    object$communication$type_activity <- bind_posterior_rows(type_summary)
    object$communication$theta_method <- "product_of_type_mean_Z"
  }
  object
}
