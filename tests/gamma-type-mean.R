library(scLRcomm)

# Two shared endpoints, nonconstant matched draws and unequal cell counts.
pairs <- data.frame(sendor = c("L1", "L1", "L2"), receptor = c("R1", "R2", "R1"))
counts <- rbind(L1 = c(1L, 0L, 2L), L2 = c(0L, 1L, 1L),
                R1 = c(2L, 0L, 1L), R2 = c(0L, 0L, 1L))
colnames(counts) <- paste0("c", 1:3)
obj <- scLRcomm:::prepare_data(pairs, counts, libsize = c(20L, 30L, 60L),
                               celltype = c("A", "B", "A"), batch = c("x", "y", "x"),
                               group = rep("joint", nrow(pairs)))[["joint"]]
p <- obj$prep
n <- 12L
trend <- seq(-0.7, 0.7, length.out = n)
log_means <- cbind(trend, rep(log(1.6), n), -trend, rep(log(2.3), n))
draws <- do.call(cbind, lapply(seq_len(p$G), function(g) {
  x <- cbind(log_means[, g], -log_means[, g], log(0.4), log(6), 0, 0.2)
  colnames(x) <- sprintf(c("log_lambda[1,%d]", "log_lambda[2,%d]", "alpha[%d]",
                           "log_phi[%d]", "delta[1,%d]", "delta[2,%d]"), g)
  x
}))
obj$config <- list(model = "gamma_type_mean", kappa = 4)
obj$draws <- draws
post <- scLRcomm:::posterior_communication(obj, seed = 409L)$communication
stopifnot(identical(post$theta_method, "product_of_lambda"),
          identical(post$type_activity, post$lambda), nrow(post$lambda) == p$G * p$K,
          nrow(post$cell_state) == p$G * p$N, nrow(post$gene_activity) == p$G * p$N,
          nrow(post$theta) == p$P * p$K^2, nrow(post$cell_directions) == 2L * p$P * p$N * p$K)
check_summary <- function(row, values) {
  actual <- as.numeric(unlist(row[c("mean", "median", "q025", "q975")]))
  expected <- c(mean(values), quantile(values, c(0.5, 0.025, 0.975), names = FALSE))
  stopifnot(nrow(row) == 1L, max(abs(actual - expected)) < 1e-10)
}
check_summary(subset(post$lambda, gene == "L1" & cell_type == "A"), exp(trend))
# Taking the product within each draw cancels the two opposite trends.
check_summary(subset(post$theta, ligand == "L1" & receptor == "R1" &
                       sender == "A" & receiver == "A"), rep(1, n))
check_summary(subset(post$theta, ligand == "L1" & receptor == "R1" &
                       sender == "A" & receiver == "B"), exp(2 * trend))

# Compute conditional u using the expected NB2 scale at u = 1. The same u
# is shared across edges and normalized by lambda only once.
set.seed(409L)
z <- vector("list", p$G)
for (g in seq_len(p$G)) {
  log_lambda <- cbind(log_means[, g], -log_means[, g])[, p$type, drop = FALSE]
  log_u <- matrix(0, n, p$N)
  for (i in seq_len(n)) {
    scale <- log(p$size_factor) + 0.2 * (p$batch - 1) + log(0.4) + log_lambda[i, ]
    log_u[i, ] <- scLRcomm:::sample_log_states(p$y[, g], log_signal = scale,
                                              log_phi = log(6), kappa = 4)
  }
  z[[g]] <- exp(log_u + log_lambda)
  for (cc in seq_len(p$N)) {
    id <- p$cells$cell_id[cc]
    check_summary(subset(post$cell_state, gene == p$genes[g] & cell_id == id), exp(log_u[, cc]))
    check_summary(subset(post$gene_activity, gene == p$genes[g] & cell_id == id), z[[g]][, cc])
  }
}
for (r in seq_len(nrow(post$cell_directions))) {
  edge <- post$cell_directions[r, ]
  cc <- match(edge$cell_id, p$cells$cell_id)
  l <- match(edge$ligand, p$genes)
  h <- match(edge$receptor, p$genes)
  expected <- if (edge$role == "L") {
    z[[l]][, cc] * exp(log_means[, h] * if (edge$receiver == "A") 1 else -1)
  } else {
    z[[h]][, cc] * exp(log_means[, l] * if (edge$sender == "A") 1 else -1)
  }
  check_summary(edge, expected)
}

# A damaged current fit must not fall through to the older empirical method.
obj$draws <- draws[, !startsWith(colnames(draws), "log_lambda["), drop = FALSE]
failure <- tryCatch(scLRcomm:::posterior_communication(obj), error = conditionMessage)
stopifnot(is.character(failure), grepl("log_lambda", failure, fixed = TRUE))
