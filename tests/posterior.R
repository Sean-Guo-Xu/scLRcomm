library(scLRcomm)

recover <- scLRcomm:::posterior_communication
pairs <- data.frame(ligand = c("L1", "L1", "L2"), receptor = c("R1", "R2", "R1"))
counts <- matrix(c(0L, 1L, 0L, 2L, 1L, 1L, 2L, 0L, 2L, 0L, 1L, 0L), ncol = 3L,
                 dimnames = list(c("L1", "L2", "R1", "R2"), c("c1", "c2", "c3")))
info <- data.frame(cell_type = c("A", "A", "B"), batch = c("x", "y", "x"),
                   library_size = c(25L, 36L, 40L), row.names = colnames(counts))
obj <- scLRcomm:::prepare_data(pairs, counts, info)
p <- obj$prep

# Constant type effects make ratios of local scores known analytically for
# every draw. Shared ligand and shared receptor paths must use the same u.
amplitude <- rbind(A = c(2, 3, 5, 7), B = 1 / c(2, 3, 5, 7))
colnames(amplitude) <- p$genes
make_draws <- function(p, amplitude, n = 8L) {
  draw <- numeric()
  for (g in seq_len(p$G)) {
    draw[sprintf("rho[%d]", g)] <- -0.25
    draw[sprintf("log_B[%d]", g)] <- log(0.2)
    draw[sprintf("log_eta[%d]", g)] <- log(0.6)
    draw[sprintf("log_phi[%d]", g)] <- log(3)
    draw[sprintf("delta[%d,%d]", seq_len(p$H), g)] <- seq_len(p$H) / 10 - 0.1
    draw[sprintf("a[%d,%d]", seq_len(p$K), g)] <- log(amplitude[p$type_levels, p$genes[g]])
  }
  matrix(rep(draw, each = n), nrow = n, dimnames = list(NULL, names(draw)))
}
obj$draws <- make_draws(p, amplitude)
obj$config <- list(chains = 2L, iter_sampling = 4L)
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
                info[directed$cell_id, "cell_type"]))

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
theta <- out$theta
for (j in seq_len(nrow(pairs))) {
  edge <- theta[theta$ligand == pairs$ligand[j] & theta$receptor == pairs$receptor[j], ]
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
one <- scLRcomm:::prepare_data(pairs[1L, , drop = FALSE], counts[, 1L, drop = FALSE], info[1L, , drop = FALSE])
one$draws <- make_draws(one$prep, matrix(1, 1L, 2L, dimnames = list("A", c("L1", "R1"))), n = 1L)
one$config <- list(chains = 1L, iter_sampling = 1L)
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
                                      log_phi = log(4), rho = -log(kappa) / 2))
stopifnot(abs(mean(u) - exact_mean) < 6 * stats::sd(u) / sqrt(n))
