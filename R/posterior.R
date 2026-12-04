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
  effects <- lapply(seq_len(p$G), function(g) {
    cols <- sprintf("a[%d,%d]", seq_len(p$K), g)
    if (!all(cols %in% colnames(draws))) stop("Missing type effects for ", p$genes[g], call. = FALSE)
    draws[, cols, drop = FALSE]
  })
  # Partner-type reference is the full mixture used by the fitted model.
  log_reference <- lapply(seq_len(p$G), function(g) {
    w <- if (p$role[g] == "L") p$pi_L else p$pi_R
    matrixStats::rowLogSumExps(sweep(effects[[g]], 2L, log(w), "+"), useNames = FALSE)
  })
  type_effects <- lapply(seq_len(p$G), function(g) {
    posterior_rows(data.frame(gene = p$genes[g], role = p$role[g], cell_type = types),
                   effects[[g]])
  })
  coords <- p$cell_pairs
  # Fits saved with a subset of directions retain the same global draws.
  if (NROW(coords) != p$K^2) {
    coords <- all_cell_type_pairs(types)
    object$prep$cell_pairs <- coords
  }
  pair_labels <- p$pairs[c("ligand", "receptor")]
  theta <- type_means <- states <- endpoints <- directed <- list()

  for (pair in seq_len(p$P)) {
    lig <- p$pairs$ligand_idx[pair]
    rec <- p$pairs$receptor_idx[pair]
    for (rows in blocks(nrow(coords))) {
      ij <- coords[rows, , drop = FALSE]
      log_theta <- effects[[lig]][, ij$sender_idx, drop = FALSE] +
                   effects[[rec]][, ij$receiver_idx, drop = FALSE]
      keys <- data.frame(ligand = pair_labels$ligand[pair], receptor = pair_labels$receptor[pair],
                         sender = ij$sender, receiver = ij$receiver)
      theta[[length(theta) + 1L]] <- posterior_rows(keys, log_theta, log_scale = TRUE)
    }
  }

  # Recover each cell/gene once. All pairs that share this gene reuse precisely
  # the same local draws, combined with the type effects from the matching row.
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
      log_lambda <- sweep(effects[[g]], 1L, log_reference[[partners[pair]]], "+")
      type_means[[length(type_means) + 1L]] <- posterior_rows(keys, log_lambda, log_scale = TRUE)
    }
    message(sprintf("Recovering %s (%d cells, %d posterior draws).", gene, p$N, n_draws))
    for (cells in blocks(p$N)) {
      keys <- data.frame(cell_id = p$cells$cell_id[cells], cell_type = types[p$type[cells]])
      log_u <- posterior_cell_state(p, draws, g, cells)
      states[[length(states) + 1L]] <- posterior_rows(data.frame(keys, gene = gene), log_u, TRUE)
      log_signal <- log_u + effects[[g]][, p$type[cells], drop = FALSE]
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
          log_z <- sweep(log_signal[, use, drop = FALSE], 1L, effects[[h]][, other_type[i]], "+")
          directed[[length(directed) + 1L]] <- posterior_rows(edge, log_z, TRUE)
        }
      }
    }
  }
  object$communication <- list(
    draw_ids = draw_ids, seed = as.integer(seed), type_effects = bind_posterior_rows(type_effects),
    theta = bind_posterior_rows(theta),
    type_means = bind_posterior_rows(type_means), cell_state = bind_posterior_rows(states),
    cell_endpoints = bind_posterior_rows(endpoints),
    cell_directions = bind_posterior_rows(directed)
  )
  object
}

# Draw continuous u from Gamma(u | k, k) * NB2(y | mu(u), phi).
# The same draw can then be reused across every pair involving this cell/gene.
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

log_add <- function(x, y) {
  top <- pmax(x, y)
  ans <- top + log1p(exp(-abs(x - y)))
  same_inf <- is.infinite(top) & x == y
  ans[same_inf] <- top[same_inf]
  ans
}

# The combinatorial constant cancels when comparing two NB likelihoods.
nb_kernel <- function(y, log_mu, log_phi) {
  d <- log_mu - log_phi
  y_term <- -y * softplus(-d)
  y_term[is.nan(y_term) & y == 0] <- 0
  y_term - exp(log_phi) * softplus(d)
}

log_gamma_draw <- function(n, k) {
  # Boost small shapes before sampling to avoid rounding most draws to zero.
  if (k < 1)
    return(log(stats::rgamma(n, shape=k+1, rate=k+1)) + log1p(k) -
             log(k) + log(stats::runif(n))/k)
  log(stats::rgamma(n, shape=k, rate=k))
}

log_gamma_quantile <- function(log_p, lower, k) {
  val <- log(stats::qgamma(log_p, shape=k, rate=k, lower.tail=lower, log.p=TRUE))
  # When the positive quantile is below double precision, invert the
  # leading lower-tail term F(u) = (ku)^k / Gamma(k+1) on the log scale.
  tiny <- val == -Inf & is.finite(log_p)
  if (any(tiny)) {
    log_F <- if (lower) log_p[tiny] else log(-expm1(log_p[tiny]))
    val[tiny] <- (log_F + lgamma(k+1))/k - log(k)
  }
  val
}

gamma_bins <- function(k) {
  # Equal spacing in log tail probability near ordinary quantiles, with a
  # few wide bins further out. The endpoint bins extend to 0 and infinity.
  breaks <- sort(unique(c(-Inf, -1024, -512, -256, -128, -64,
                          seq(-32, -2, by=2), -1, log(0.5))))
  left <- breaks[-length(breaks)]
  right <- breaks[-1L]
  make <- function(lower) {
    x1 <- log_gamma_quantile(left, lower, k)
    x2 <- log_gamma_quantile(right, lower, k)
    data.frame(lower=lower, left=left, right=right,
               lo=pmin(x1,x2), hi=pmax(x1,x2))
  }
  rbind(make(TRUE),make(FALSE))
}

# Rare count observations may make prior rejection inefficient. Use a
# piecewise envelope in Gamma quantile space. Each bin has known prior
# mass; the NB likelihood is maximised at the closest feasible mean to y.
# Refinement changes only the proposal, so accepted states still target
# the continuous posterior (up to numerical precision in base R).
sample_with_bins <- function(y, log_bg, log_signal, log_phi, k, bins) {
  log_mean <- function(log_u) log_add(log_bg, log_signal + log_u)
  log_mass <- function(a, b) b + log(-expm1(a-b))
  bound <- function(lo, hi) {
    best <- pmin(pmax(log(y), log_mean(lo)), log_mean(hi))
    nb_kernel(y, best, log_phi)
  }
  bins$bound <- bound(bins$lo, bins$hi)
  bins$log_weight <- log_mass(bins$left,bins$right) + bins$bound
  for (attempt in seq_len(10000L)) {
    peak <- max(bins$log_weight)
    if (!is.finite(peak)) stop("No finite conditional envelope mass")
    i <- sample.int(nrow(bins), 1L, prob=exp(bins$log_weight-peak))
    b <- bins[i, ]
    width <- log_mass(b$left, b$right)
    log_p <- log_add(b$left, width + log(stats::runif(1)))
    log_u <- log_gamma_quantile(log_p, b$lower, k)
    if (log(stats::runif(1)) <= nb_kernel(y, log_mean(log_u), log_phi) - b$bound)
      return(log_u)
    mid <- log_add(b$left, width - log(2))
    if (mid <= b$left || mid >= b$right) next
    mid_u <- log_gamma_quantile(mid, b$lower, k)
    children <- b[c(1,1), ]
    children$left[2] <- mid
    children$right[1] <- mid
    if (b$lower) {
      children$hi[1] <- mid_u
      children$lo[2] <- mid_u
    } else {
      children$lo[1] <- mid_u
      children$hi[2] <- mid_u
    }
    children$bound <- bound(children$lo, children$hi)
    children$log_weight <- log_mass(children$left, children$right) + children$bound
    bins[i, ] <- children[1, ]
    bins <- rbind(bins, children[2, ])
  }
  stop("Conditional rejection sampler exhausted its proposal limit")
}

# Batched proposal for rare observations. It uses the same continuous
# Gamma-quantile envelope as sample_with_bins(), sharing quantile evaluations.
sample_log_states <- function(y, log_bg, log_signal, log_phi, rho) {
  k <- exp(-2 * rho)
  if (!is.finite(k) || k <= 0 || !is.finite(exp(log_phi)) || exp(log_phi) <= 0)
    stop("Invalid Gamma shape or NB precision")
  upper <- nb_kernel(y, pmax(log(y), log_bg), log_phi)
  result <- rep(NA_real_, length(y))
  pending <- seq_along(y)
  for (attempt in seq_len(4L)) {
    proposed <- log_gamma_draw(length(pending), k)
    log_mu <- log_add(log_bg[pending], log_signal[pending] + proposed)
    accept <- log(stats::runif(length(pending))) <= nb_kernel(y[pending], log_mu, log_phi) - upper[pending]
    result[pending[accept]] <- proposed[accept]
    pending <- pending[!accept]
    if (!length(pending)) return(result)
  }

  bins <- gamma_bins(k)
  nbins <- nrow(bins)
  mass <- bins$right + log(-expm1(bins$left - bins$right))
  counts <- y[pending]
  bg <- log_bg[pending]
  signal <- log_signal[pending]
  bounds <- vapply(seq_len(nbins), function(j) {
    mu_min <- log_add(bg, signal + bins$lo[j])
    mu_max <- log_add(bg, signal + bins$hi[j])
    nb_kernel(counts, pmin(pmax(log(counts), mu_min), mu_max), log_phi)
  }, numeric(length(pending)))
  dim(bounds) <- c(length(pending), nbins)
  log_weights <- sweep(bounds, 2L, mass, "+")
  # Subtract one row-wise maximum before building the cumulative envelope.
  max_weight <- log_weights[,1L]
  for (j in 2:nbins) max_weight <- pmax(max_weight, log_weights[,j])
  cumulative <- exp(log_weights - max_weight)
  for (j in 2:nbins) cumulative[,j] <- cumulative[,j-1L] + cumulative[,j]
  remaining <- seq_along(pending)
  for (attempt in seq_len(12L)) {
    u <- stats::runif(length(remaining)) * cumulative[remaining,nbins]
    j <- 1L + rowSums(cumulative[remaining,,drop=FALSE] < u)
    log_p <- log_add(bins$left[j], mass[j] + log(stats::runif(length(j))))
    proposed <- numeric(length(j))
    for (lower in c(FALSE, TRUE)) {
      use <- bins$lower[j] == lower
      if (any(use)) proposed[use] <- log_gamma_quantile(log_p[use], lower, k)
    }
    log_mu <- log_add(bg[remaining], signal[remaining] + proposed)
    accept <- log(stats::runif(length(j))) <=
      nb_kernel(counts[remaining], log_mu, log_phi) - bounds[cbind(remaining, j)]
    result[pending[remaining[accept]]] <- proposed[accept]
    remaining <- remaining[!accept]
    if (!length(remaining)) return(result)
  }
  for (i in remaining) {
    result[pending[i]] <- sample_with_bins(counts[i], bg[i], signal[i], log_phi, k, bins)
  }
  result
}

# Each row corresponds to the same global draw as the corresponding row of
# draws. Pass a cell subset to limit memory use and seed once in the caller.
posterior_cell_state <- function(prep, draws, gene, cells = seq_len(prep$N)) {
  if (is.character(gene)) gene <- match(gene, prep$genes)
  if (!is.numeric(gene) || length(gene) != 1L || !is.finite(gene) ||
      gene != floor(gene) || gene < 1L || gene > prep$G) {
    stop("gene must identify one fitted gene.", call. = FALSE)
  }
  if (!is.numeric(cells) || !length(cells) || any(!is.finite(cells)) ||
      any(cells != floor(cells) | cells < 1L | cells > prep$N) || anyDuplicated(cells)) {
    stop("cells must contain unique fitted cell indices.", call. = FALSE)
  }
  if (!is.matrix(draws) || !is.numeric(draws) || !nrow(draws)) {
    stop("Expected a nonempty numeric matrix of matched Stan draws.", call. = FALSE)
  }
  type_cols <- sprintf("a[%d,%d]", seq_len(prep$K), gene)
  batch_cols <- sprintf("delta[%d,%d]", seq_len(prep$H), gene)
  gene_cols <- sprintf("%s[%d]", c("log_B", "log_eta", "log_phi", "rho"), gene)
  columns <- c(type_cols, batch_cols, gene_cols)
  absent <- setdiff(columns, colnames(draws))
  if (length(absent)) stop("Missing Stan draw columns: ", toString(absent), call. = FALSE)
  if (any(!is.finite(draws[, columns, drop = FALSE]))) {
    stop("Non-finite fitted parameter for gene ", prep$genes[gene], ".", call. = FALSE)
  }
  a <- draws[, type_cols, drop = FALSE]
  delta <- draws[, batch_cols, drop = FALSE]
  y <- prep$y[cells, gene]
  log_depth <- log(prep$size_factor[cells])
  type <- prep$type[cells]
  batch <- prep$batch[cells]
  log_u <- matrix(NA_real_, nrow(draws), length(cells),
                  dimnames = list(rownames(draws), prep$cells$cell_id[cells]))
  for (s in seq_len(nrow(draws))) {
    offset <- log_depth + delta[s, batch]
    log_u[s, ] <- sample_log_states(y, offset + draws[s, gene_cols[1L]],
                                    offset + draws[s, gene_cols[2L]] + a[s, type],
                                    draws[s, gene_cols[3L]], draws[s, gene_cols[4L]])
  }
  log_u
}
