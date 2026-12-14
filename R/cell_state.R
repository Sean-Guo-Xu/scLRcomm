# Match stored draws to their own observation model. A missing log_lambda
# column in a current fit must never silently switch to the 0.0.17 method.
type_mean_block <- function(draws, model = NULL) {
  if (identical(model, "gamma_type_mean") || any(startsWith(colnames(draws), "log_lambda["))) {
    return("log_lambda")
  }
  if (any(startsWith(colnames(draws), "a["))) return("a")
  NULL
}

gene_log_means <- function(prep, draws, gene, block = type_mean_block(draws)) {
  if (is.null(block)) return(NULL)
  cols <- sprintf("%s[%d,%d]", block, seq_len(prep$K), gene)
  if (!all(cols %in% colnames(draws))) {
    stop("Missing ", block, " draws for ", prep$genes[gene], ".", call. = FALSE)
  }
  result <- draws[, cols, drop = FALSE]
  if (any(!is.finite(result))) stop("Invalid type means for ", prep$genes[gene], ".", call. = FALSE)
  result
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

# Here log_signal = log(size_factor) + delta + alpha + log(lambda).
# Only old additive fits supply a separate background.
observation_log_mean <- function(log_signal, log_u, log_bg = NULL) {
  log_mu <- log_signal + log_u
  if (is.null(log_bg)) log_mu else log_add(log_bg, log_mu)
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
  log_mean <- function(log_u) observation_log_mean(log_signal, log_u, log_bg)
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
sample_log_states <- function(y, log_bg = NULL, log_signal, log_phi, kappa) {
  k <- kappa
  if (!is.finite(k) || k <= 0 || !is.finite(exp(log_phi)) || exp(log_phi) <= 0)
    stop("Invalid Gamma shape or NB precision")
  best <- log(y)
  if (!is.null(log_bg)) best <- pmax(best, log_bg)
  upper <- nb_kernel(y, best, log_phi)
  result <- rep(NA_real_, length(y))
  pending <- seq_along(y)
  for (attempt in seq_len(4L)) {
    proposed <- log_gamma_draw(length(pending), k)
    log_mu <- observation_log_mean(log_signal[pending], proposed, log_bg[pending])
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
    mu_min <- observation_log_mean(signal, bins$lo[j], bg)
    mu_max <- observation_log_mean(signal, bins$hi[j], bg)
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
    log_mu <- observation_log_mean(signal[remaining], proposed, bg[remaining])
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
posterior_cell_state <- function(prep, draws, gene, cells = seq_len(prep$N),
                                 kappa = NULL, shared_phi = FALSE,
                                 log_lambda = gene_log_means(prep, draws, gene)) {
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
  batch_cols <- sprintf("delta[%d,%d]", seq_len(prep$H), gene)
  # Fits through 0.0.11 used an additive background and a separate signal
  # scale. Keep their original observation model when recovering old draws.
  legacy <- !("alpha[1]" %in% colnames(draws)) && "log_eta[1]" %in% colnames(draws)
  scale_col <- sprintf(if (legacy) "log_eta[%d]" else "alpha[%d]", gene)
  bg_col <- if (legacy) sprintf("log_B[%d]", gene)
  phi_col <- sprintf("log_phi[%d]", if (shared_phi) 1L else gene)
  # The original shape is required to recover a saved fit correctly.
  # Older fits with sampled rho retain the shape of each matched draw.
  if (!is.null(kappa)) check_kappa(kappa)
  rho_col <- if (is.null(kappa)) sprintf("rho[%d]", gene)
  gene_cols <- c(scale_col, bg_col, phi_col, rho_col)
  columns <- c(batch_cols, gene_cols)
  absent <- setdiff(columns, colnames(draws))
  if (length(absent)) stop("Missing Stan draw columns: ", toString(absent), call. = FALSE)
  if (any(!is.finite(draws[, columns, drop = FALSE]))) {
    stop("Non-finite fitted parameter for gene ", prep$genes[gene], ".", call. = FALSE)
  }
  type <- prep$type[cells]
  delta <- draws[, batch_cols, drop = FALSE]
  y <- prep$y[cells, gene]
  log_depth <- log(prep$size_factor[cells])
  batch <- prep$batch[cells]
  log_u <- matrix(NA_real_, nrow(draws), length(cells),
                  dimnames = list(rownames(draws), prep$cells$cell_id[cells]))
  for (s in seq_len(nrow(draws))) {
    offset <- log_depth + delta[s, batch]
    log_signal <- offset + draws[s, scale_col]
    if (!is.null(log_lambda)) log_signal <- log_signal + log_lambda[s, type]
    log_bg <- if (legacy) offset + draws[s, bg_col] else NULL
    shape <- if (is.null(kappa)) exp(-2 * draws[s, rho_col]) else kappa
    log_u[s, ] <- sample_log_states(y, log_bg, log_signal, draws[s, phi_col], shape)
  }
  log_u
}
