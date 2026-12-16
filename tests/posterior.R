library(scLRcomm)

recover <- scLRcomm:::posterior_communication
pairs <- data.frame(sendor = c("L1", "L1", "L2"), receptor = c("R1", "R2", "R1"))
counts <- matrix(c(0L, 1L, 0L, 2L, 1L, 1L, 2L, 0L, 2L, 0L, 1L, 0L), ncol = 3L,
                 dimnames = list(c("L1", "L2", "R1", "R2"), c("c1", "c2", "c3")))
celltype <- c(c1 = "A", c2 = "A", c3 = "B")
batch <- c("x", "y", "x")
libsize <- c(25L, 36L, 40L)
joint <- rep("joint", nrow(pairs))
obj <- scLRcomm:::prepare_data(pairs, counts, libsize, celltype, batch, group = joint)[["joint"]]
p <- obj$prep

# Compatibility with version 0.0.16 and earlier. Constant type effects
# make ratios of local scores known analytically for
# every draw. Shared ligand and shared receptor paths must use the same u.
amplitude <- rbind(A = c(2, 3, 5, 7), B = 1 / c(2, 3, 5, 7))
colnames(amplitude) <- p$genes
make_draws <- function(p, amplitude, n = 8L) {
  draw <- numeric()
  for (g in seq_len(p$G)) {
    draw[sprintf("alpha[%d]", g)] <- log(0.6)
    draw[sprintf("log_phi[%d]", g)] <- log(3)
    draw[sprintf("delta[%d,%d]", seq_len(p$H), g)] <- seq_len(p$H) / 10 - 0.1
    draw[sprintf("a[%d,%d]", seq_len(p$K), g)] <- log(amplitude[p$type_levels, p$genes[g]])
  }
  matrix(rep(draw, each = n), nrow = n, dimnames = list(NULL, names(draw)))
}
obj$draws <- make_draws(p, amplitude)
obj$config <- list(chains = 2L, iter_sampling = 4L, kappa = exp(0.5))
set.seed(122)
before <- .Random.seed
out <- recover(obj, seed = 627L)$communication
stopifnot(identical(.Random.seed, before),
          identical(out, recover(obj, seed = 627L)$communication),
          nrow(out$type_effects) == p$K * p$G, nrow(out$theta) == p$K^2 * p$P,
          nrow(out$type_means) == 2L * p$K * p$P,
          nrow(out$cell_state) == p$N * p$G, nrow(out$cell_endpoints) == 2L * p$P * p$N,
          nrow(out$cell_directions) == 2L * p$P * p$N * p$K)
for (entry in list(list(tab = out$type_effects, key = c("gene", "cell_type")),
                   list(tab = out$type_means, key = c("ligand", "receptor", "cell_type", "role")),
                   list(tab = out$theta, key = c("ligand", "receptor", "sender", "receiver")),
                   list(tab = out$cell_state, key = c("cell_id", "gene")),
                   list(tab = out$cell_endpoints, key = c("cell_id", "ligand", "receptor", "role")),
                   list(tab = out$cell_directions, key = c("cell_id", "ligand", "receptor",
                                                          "sender", "receiver", "role")))) {
  stopifnot(!anyDuplicated(entry$tab[entry$key]))
}
directed <- out$cell_directions
stopifnot(all(ifelse(directed$role == "L", directed$sender, directed$receiver) ==
                celltype[directed$cell_id]))

summary_cols <- c("mean", "median", "q025", "q975")
for (table in out[c("type_effects", "type_means", "theta", "cell_state", "cell_endpoints", "cell_directions")]) {
  tolerance <- 1e-12 * pmax(1, abs(table$median))
  stopifnot(all(is.finite(as.matrix(table[summary_cols]))),
            all(table$q025 <= table$median + tolerance & table$median <= table$q975 + tolerance))
}
lookup <- function(type, gene) {
  amplitude[cbind(match(type, rownames(amplitude)), match(gene, colnames(amplitude)))]
}
same_numeric <- function(actual, expected) {
  isTRUE(all.equal(as.numeric(actual), as.numeric(expected), tolerance = 1e-10))
}
effects <- out$type_effects
stopifnot(same_numeric(effects$mean, log(lookup(effects$cell_type, effects$gene))))
z <- out$gene_activity
stopifnot(identical(z[c("cell_id", "gene")], out$cell_state[c("cell_id", "gene")]))
for (stat in summary_cols) {
  stopifnot(same_numeric(z[[stat]], lookup(z$cell_type, z$gene) * out$cell_state[[stat]]))
}
# An older fit with estimated shapes and a common precision must still recover.
pooled <- obj
pooled$config$kappa <- NULL
rho <- matrix(-0.25, nrow(obj$draws), p$G, dimnames = list(NULL, sprintf("rho[%d]", seq_len(p$G))))
pooled$draws <- cbind(pooled$draws, rho)
pooled$config$shared_phi <- TRUE
pooled$draws <- pooled$draws[, !grepl("^log_phi", colnames(pooled$draws)) |
                              colnames(pooled$draws) == "log_phi[1]", drop = FALSE]
stopifnot(identical(recover(pooled, seed = 627L)$communication, out))
theta <- out$theta
for (j in seq_len(nrow(pairs))) {
  edge <- theta[theta$ligand == pairs$sendor[j] & theta$receptor == pairs$receptor[j], ]
  # Every ordered type pair occurs once, including both diagonal entries.
  stopifnot(all(table(factor(edge$sender, p$type_levels), factor(edge$receiver, p$type_levels)) == 1L))
}
strength <- lookup(theta$sender, theta$ligand) * lookup(theta$receiver, theta$receptor)
for (stat in summary_cols) stopifnot(same_numeric(theta[[stat]], strength))
receiver_mix <- drop(crossprod(p$pi_R, amplitude))
sender_mix <- drop(crossprod(p$pi_L, amplitude))
means <- out$type_means
acting_gene <- ifelse(means$role == "L", means$ligand, means$receptor)
lambda <- lookup(means$cell_type, acting_gene) *
  ifelse(means$role == "L", receiver_mix[means$receptor], sender_mix[means$ligand])
for (stat in summary_cols) stopifnot(same_numeric(means[[stat]], lambda))

# Summary statistics of a positive constant times u scale by that constant.
# Compare all quantiles as well as the mean, for both roles and all three pairs.
for (target in c("cell_endpoints", "cell_directions")) {
  scores <- out[[target]]
  scores$gene <- ifelse(scores$role == "L", scores$ligand, scores$receptor)
  scored <- merge(scores, out$cell_state[c("cell_id", "gene", summary_cols)],
                  by = c("cell_id", "gene"), suffixes = c("", "_u"), sort = FALSE)
  stopifnot(nrow(scored) == nrow(scores))
  if (target == "cell_directions") {
    scale <- lookup(scored$sender, scored$ligand) * lookup(scored$receiver, scored$receptor)
  } else {
    scale <- lookup(scored$cell_type, scored$gene) *
      ifelse(scored$role == "L", receiver_mix[scored$receptor], sender_mix[scored$ligand])
  }
  for (stat in summary_cols) stopifnot(same_numeric(scored[[stat]], scale * scored[[paste0(stat, "_u")]]))
}

# Older fitted objects could store just one direction even though Stan used every cell.
legacy <- obj
legacy$prep$cell_pairs <- data.frame(sender = "A", receiver = "B", sender_idx = 1L, receiver_idx = 2L)
restored <- recover(legacy, seed = 627L)
stopifnot(identical(restored$communication, out), identical(restored$prep$cell_pairs, obj$prep$cell_pairs))

# Old RDS draws with an additive background must keep their original conditional likelihood.
old <- obj
colnames(old$draws) <- sub("^alpha", "log_eta", colnames(old$draws))
background <- matrix(log(0.2), nrow(old$draws), p$G,
                     dimnames = list(NULL, sprintf("log_B[%d]", seq_len(p$G))))
old$draws <- cbind(old$draws, background, rho)
old$config$kappa <- NULL
set.seed(17)
actual <- scLRcomm:::posterior_cell_state(p, old$draws[1L, , drop = FALSE], 1L)
set.seed(17)
offset <- log(p$size_factor) + (p$batch - 1) / 10
expected <- scLRcomm:::sample_log_states(p$y[, 1L], offset + log(0.2),
                 offset + log(0.6) + log(amplitude[p$type, 1L]), log(3), exp(0.5))
stopifnot(same_numeric(actual, expected))

# Version 0.0.16 used log(size_factor) + delta + alpha + a + log(u).
signal <- offset + log(0.6) + log(amplitude[p$type, 1L])
set.seed(79L)
current <- scLRcomm:::posterior_cell_state(p, obj$draws[1L, , drop = FALSE], 1L, kappa = 4)
set.seed(79L)
reference <- scLRcomm:::sample_log_states(p$y[, 1L], rep(-Inf, p$N), signal, log(3), 4)
stopifnot(same_numeric(current, reference))

# Within-draw ligand and receptor effects cancel on the A->A edge. Multiplying
# separately averaged factors would give a different answer.
varying <- obj
trend <- seq(-0.7, 0.7, length.out = nrow(obj$draws))
varying$draws[, "a[1,1]"] <- trend
varying$draws[, "a[1,3]"] <- -trend
partial <- recover(varying, n_draws = 3L, seed = 41L)$communication
aa <- subset(partial$theta, ligand == "L1" & receptor == "R1" & sender == "A" & receiver == "A")
stopifnot(length(unique(partial$draw_ids)) == 3L, nrow(aa) == 1L,
          same_numeric(unlist(aa[summary_cols]), rep(1, 4L)))

# With a single cell type, both partner-weighted averages reduce to self.
one <- scLRcomm:::prepare_data(pairs[1L, , drop = FALSE], counts[, 1L, drop = FALSE],
                              libsize[1L], celltype[1L], batch[1L])[["L1 -> R1"]]
one$draws <- make_draws(one$prep, matrix(1, 1L, 2L, dimnames = list("A", c("L1", "R1"))), n = 1L)
one$config <- list(chains = 1L, iter_sampling = 1L, kappa = 4)
single <- recover(one, seed = 1L)$communication
stopifnot(nrow(single$theta) == 1L, single$theta$mean == 1, nrow(single$cell_endpoints) == 2L,
          same_numeric(sort(single$cell_state$mean), sort(single$cell_endpoints$mean)),
          same_numeric(sort(single$cell_state$mean), sort(single$cell_directions$mean)))

# Independent calibration of p(u | y). With this count the posterior mean
# differs from the unit prior mean, so a sampler returning prior draws fails.
kappa <- 0.8
y <- 3L
unnormalized <- function(u) {
  stats::dgamma(u, shape = kappa, rate = kappa) *
    stats::dnbinom(y, size = 4, mu = 0.2 + 1.4 * u)
}
mass <- stats::integrate(unnormalized, 0, Inf, rel.tol = 1e-9)$value
exact_mean <- stats::integrate(function(u) u * unnormalized(u), 0, Inf, rel.tol = 1e-9)$value / mass
set.seed(3519L)
n <- 10000L
u <- exp(scLRcomm:::sample_log_states(rep(y, n), rep(log(0.2), n), rep(log(1.4), n),
                                      log_phi = log(4), kappa = kappa))
stopifnot(abs(mean(u) - exact_mean) < 6 * stats::sd(u) / sqrt(n))

# With no additive background, swapping the Gamma and NB2 precisions
# leaves the marginal likelihood unchanged but changes E[u | y].
moments <- function(k, phi) {
  f <- function(u) stats::dgamma(u, k, rate = k) * stats::dnbinom(y, size = phi, mu = 1.4 * u)
  mass <- stats::integrate(f, 0, Inf, rel.tol = 1e-9)$value
  c(mass, stats::integrate(function(u) u * f(u), 0, Inf, rel.tol = 1e-9)$value / mass)
}
m <- moments(kappa, 4)
swapped <- moments(4, kappa)
stopifnot(abs(m[1] - swapped[1]) < 1e-9, abs(m[2] - swapped[2]) > 0.1)
u <- exp(scLRcomm:::sample_log_states(rep(y, n), log_signal = rep(log(1.4), n),
                                      log_phi = log(4), kappa = kappa))
stopifnot(abs(mean(u) - m[2]) < 6 * stats::sd(u) / sqrt(n))

# Version 0.0.17 used only size, batch, intercept and the individual state.
plain <- obj
plain$config <- list(model = "multiplicative_no_type", kappa = 4)
plain$draws <- obj$draws[, !startsWith(colnames(obj$draws), "a["), drop = FALSE]
set.seed(829L)
rng <- .Random.seed
post <- recover(plain, seed = 117L)$communication
stopifnot(identical(.Random.seed, rng), identical(post$cell_state, post$gene_activity),
          is.null(post$type_effects), identical(post$theta_method, "product_of_type_mean_Z"),
          nrow(post$type_activity) == p$K * p$G, nrow(post$theta) == p$K^2 * p$P,
          any(abs(post$theta$mean - 1) > 1e-4))
regrouped <- plain
regrouped$prep <- scLRcomm:::prepare_data(pairs, counts, libsize, rep("C", p$N), batch,
                                          group = joint)[["joint"]]$prep
one_type <- recover(regrouped, seed = 117L)$communication
stopifnot(identical(one_type$gene_activity[summary_cols], post$gene_activity[summary_cols]),
          nrow(one_type$theta) == p$P)

# Reconstruct each draw separately. These checks distinguish the mean of a
# product from the product of posterior means and catch double-counting Z.
set.seed(117L)
z <- lapply(seq_len(p$G), function(g) {
  exp(scLRcomm:::posterior_cell_state(p, plain$draws, g, kappa = 4))
})
means <- lapply(z, function(x) {
  vapply(seq_len(p$K), function(i) rowMeans(x[, p$type == i, drop = FALSE]), numeric(nrow(x)))
})
check_summary <- function(row, values) {
  stopifnot(nrow(row) == 1L,
            same_numeric(unlist(row[summary_cols]), c(mean(values), quantile(values, c(0.5, 0.025, 0.975)))))
}
for (r in seq_len(nrow(post$theta))) {
  edge <- post$theta[r, ]
  l <- match(edge$ligand, p$genes)
  h <- match(edge$receptor, p$genes)
  i <- match(edge$sender, p$type_levels)
  j <- match(edge$receiver, p$type_levels)
  check_summary(edge, means[[l]][, i] * means[[h]][, j])
}
check_summary(subset(post$type_activity, gene == "L1" & cell_type == "A"), means[[1L]][, 1L])
for (role_id in c("L", "R")) {
  g <- if (role_id == "L") 1L else 3L
  h <- if (role_id == "L") 3L else 1L
  check_summary(subset(post$cell_endpoints, cell_id == "c1" & ligand == "L1" &
                         receptor == "R1" & role == role_id),
                z[[g]][, 1L] * rowMeans(means[[h]]))
  check_summary(subset(post$cell_directions, cell_id == "c1" & ligand == "L1" &
                         receptor == "R1" & role == role_id & sender == "A" & receiver == "A"),
                z[[g]][, 1L] * means[[h]][, 1L])
}

# Split a cell type across blocks and force the bounded-memory replay path.
blocks <- list(1L, 2:3)
local_state <- function(g, cells) scLRcomm:::posterior_cell_state(p, plain$draws, g, cells, kappa = 4)
set.seed(32L)
replay <- scLRcomm:::type_activity_draws(p, nrow(plain$draws), blocks, local_state, cache_limit = 0)
cached <- scLRcomm:::type_activity_draws(p, nrow(plain$draws), blocks, local_state)
stopifnot(is.null(replay$saved), identical(replay$log_means, cached$log_means))
for (g in seq_len(p$G)) {
  combined <- do.call(cbind, cached$saved[[g]])
  stopifnot(same_numeric(exp(cached$log_means[[g]][, 1L]), rowMeans(exp(combined[, 1:2]))))
}
