library(scLRcomm)

pairs <- data.frame(ligand = c("L1", "L1"), receptor = c("R1", "R2"))
counts <- rbind(L1 = c(1L, 0L, 2L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(3L, 0L, 1L, 2L))
colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
cells <- data.frame(cell_type = c("A", "B", "A", "B"), batch = c("X", "X", "Y", "Y"),
                    library_size = c(10L, 20L, 30L, 40L), row.names = colnames(counts))
obj <- scLRcomm:::prepare_data(pairs, counts, cells)
p <- obj$prep
d <- scLRcomm:::make_stan_data(p)

# Shared genes contribute one count column to Stan.
stopifnot(d$N == 4L, d$G == 3L, d$K == 2L, d$H == 2L, d$C == 1L,
          identical(p$genes, rownames(counts)), all(d$y == t(counts)),
          all(d$role == c(1, 2, 2)),
          all(d$component == 1L), identical(d$type_id, p$type), identical(d$batch_id, p$batch),
          p$reference_depth == 25, all(d$size_factor == cells$library_size / 25),
          identical(dim(d$T_L), c(2L, 1L)), all(d$T_L == p$T_L), all(d$T_R == p$T_R))

gene_priors <- c(log_B_loc = log(0.015), log_B_sd = 1,
                 log_eta_loc = log(0.15), log_eta_sd = 1.5,
                 log_phi_loc = log(8), log_phi_sd = 0.65, delta_sd = 0.5)
for (field in names(gene_priors)) {
  stopifnot(isTRUE(all.equal(d[[field]], rep(unname(gene_priors[field]), d$G))))
}
stopifnot(d$mu_nu_loc == 0, d$mu_nu_sd == 1, d$s_omega_sd == 0.5,
          d$s_tau_sd == 1, d$nu_sd == 0.5)

# Positive quadrature on (0,1) must integrate 1 and x^7 accurately.
stopifnot(d$Q == 48L, length(d$nodes) == d$Q, length(d$weights) == d$Q,
          all(d$nodes > 0 & d$nodes < 1), all(d$weights > 0),
          abs(sum(d$weights) - 1) < 1e-12,
          abs(sum(d$weights * d$nodes^7) - 1/8) < 1e-12)

# Invalid MCMC controls must be rejected before accessing a local toolchain.
for (controls in list(list(chains = 0L), list(iter_sampling = 1.5))) {
  err <- tryCatch(do.call(scLRcomm:::stan_fit, c(list(obj), controls)),
                  error = conditionMessage)
  stopifnot(is.character(err), grepl(names(controls), err, fixed = TRUE))
}

# Run explicitly on a machine with CmdStan installed. This short two-chain
# run fits the synthetic counts and checks the returned object.
if (identical(Sys.getenv("SCLRCOMM_RUN_STAN_TESTS"), "true")) {
  fitted <- scLRcomm:::stan_fit(obj, chains = 2L, parallel_chains = 2L,
                                threads_per_chain = 2L, iter_warmup = 5L,
                                iter_sampling = 5L, seed = 7012L, refresh = 1L,
                                max_treedepth = 2L)
  stopifnot(inherits(fitted, "scLRcomm"), identical(fitted$prep, obj$prep),
            is.matrix(fitted$draws), nrow(fitted$draws) == 10L,
            all(c("a[1,1]", "rho[1]", "log_eta[1]") %in% colnames(fitted$draws)),
            all(is.finite(fitted$draws)), nrow(fitted$diagnostic_summary) == 2L,
            is.data.frame(fitted$parameter_summary))
}
