library(scLRcomm)

pairs <- data.frame(sendor = c("L1", "L1"), receptor = c("R1", "R2"))
counts <- rbind(L1 = c(1L, 0L, 2L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(3L, 0L, 1L, 2L))
colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
celltype <- c("A", "B", "A", "B")
batch <- c("X", "X", "Y", "Y")
libsize <- c(10L, 20L, 30L, 40L)
joint <- rep("joint", nrow(pairs))
obj <- scLRcomm:::prepare_data(pairs, counts, libsize, celltype, batch, group = joint)[["joint"]]
p <- obj$prep
d <- scLRcomm:::make_stan_data(p)

# Shared genes contribute one count column to Stan.
stopifnot(d$N == 4L, d$G == 3L, d$K == 2L, d$H == 2L, p$C == 1L,
          identical(p$genes, rownames(counts)), all(d$y == t(counts)),
          identical(p$role, c("L", "R", "R")),
          all(p$component == 1L), identical(d$batch_id, p$batch),
          p$reference_depth == 25, all(d$size_factor == libsize / 25),
          identical(d$type_id, p$type), identical(d$type_basis, unname(p$type_basis)),
          d$s_tau_sd == 1, !any(c("role", "T_L", "T_R") %in% names(d)))

expected <- c(s_tau = 1L, tau_std = 3L, xi = 3L, alpha = 3L, log_phi = 3L, delta_free = 3L)
relabelled <- scLRcomm:::prepare_data(pairs, counts, libsize, rep("A", 4L), batch,
                                      group = joint)[["joint"]]
stopifnot(identical(scLRcomm:::free_parameter_counts(p), expected), sum(expected) == 16L,
          !identical(scLRcomm:::make_stan_data(relabelled$prep), d))
one <- scLRcomm:::prepare_data(pairs, counts, libsize, rep("A", 4L), group = joint)[["joint"]]
stopifnot(identical(dim(one$prep$type_basis), c(1L, 0L)),
          identical(scLRcomm:::free_parameter_counts(one$prep),
                    c(s_tau = 1L, tau_std = 3L, xi = 0L, alpha = 3L, log_phi = 3L, delta_free = 0L)))
for (k in c(2L, 3L, 7L, 31L)) {
  basis <- scLRcomm:::type_contrasts(as.character(seq_len(k)))
  stopifnot(max(abs(colSums(basis))) < 1e-12,
            max(abs(crossprod(basis) - diag(k-1L))) < 1e-12)
}
stopifnot(sum(scLRcomm:::free_parameter_counts(list(G = 3L, K = 7L, H = 4L))) == 37L)

gene_priors <- c(alpha_loc = log(0.15), alpha_sd = 1.5, delta_sd = 0.5)
for (field in names(gene_priors)) {
  stopifnot(isTRUE(all.equal(d[[field]], rep(unname(gene_priors[field]), d$G))))
}
stopifnot(d$log_phi_loc == log(8), d$log_phi_sd == 0.65, d$kappa == 4,
          scLRcomm:::make_stan_data(p, kappa = 2.5)$kappa == 2.5,
          !any(grepl("^log_(B|eta)|omega|nu_|component", names(d))))

# Positive quadrature on (0,1) must integrate 1 and x^7 accurately.
stopifnot(d$Q == 48L, length(d$nodes) == d$Q, length(d$weights) == d$Q,
          all(d$nodes > 0 & d$nodes < 1), all(d$weights > 0),
          abs(sum(d$weights) - 1) < 1e-12,
          abs(sum(d$weights * d$nodes^7) - 1/8) < 1e-12)

# Invalid MCMC controls must be rejected before accessing a local toolchain.
for (controls in list(list(chains = 0L), list(iter_sampling = 1.5), list(kappa = NA))) {
  err <- tryCatch(do.call(scLRcomm:::stan_fit, c(list(obj, method = "mcmc"), controls)),
                  error = conditionMessage)
  stopifnot(is.character(err), grepl(names(controls), err, fixed = TRUE))
}

# The first CmdStan ADVI row is a point estimate. Only the next two rows
# contribute draws and weights. The common offset tests stable normalization.
csv <- tempfile(fileext = ".csv")
lines <- c("# method = variational",
           "lp__,log_p__,log_g__,alpha.1,log_lambda.1.2",
           "0,0,0,99,99", "0,-3,-1003,1,2", "0,-4,-1005,3,4")
writeLines(lines, csv)
vi <- scLRcomm:::read_advi_draws(csv, 2L)
weights <- c(1, exp(1)) / (1 + exp(1))
stopifnot(identical(dim(vi$draws), c(2L, 2L)),
          identical(colnames(vi$draws), c("alpha[1]", "log_lambda[1,2]")),
          all(as.numeric(vi$draws) == c(1, 3, 2, 4)),
          abs(vi$importance_ess - 1 / sum(weights^2)) < 1e-10,
          abs(vi$max_weight - max(weights)) < 1e-10)
for (bad in list(lines[1:3], sub(",3,4$", ",NaN,4", lines))) {
  writeLines(bad, csv)
  err <- tryCatch(scLRcomm:::read_advi_draws(csv, 2L), error = identity)
  stopifnot(inherits(err, "error"))
}
unlink(csv)

# A successful return code does not imply that the ELBO criterion was met.
progress <- scLRcomm:::advi_progress
done <- progress(c("   100  -43.12  1.0", "   200  -43.07  0.1  MEDIAN ELBO CONVERGED"), 500L)
cap <- progress("The maximum number of iterations is reached!", 150L)
unknown <- progress("COMPLETED.", 500L)
stopifnot(isTRUE(done$elbo_converged), done$iterations == 200L,
          identical(cap$elbo_converged, FALSE), cap$iterations == 150L,
          is.na(unknown$elbo_converged), is.na(unknown$iterations))

# Exercise both methods explicitly on a machine with CmdStan installed.
if (identical(Sys.getenv("SCLRCOMM_RUN_STAN_TESTS"), "true")) {
  result <- fit_communication(pairs, counts, libsize, celltype, batch, group = joint,
                              advi_iter = 1000L, advi_draws = 8L,
                              chains = 1L, iter_sampling = 1L, posterior_draws = 3L,
                              seed = 7012L, refresh = 0L)
  vi <- result$activity[["joint"]]
  stopifnot(identical(names(result), c("activity", "diagnostics")),
            identical(names(result$activity), "joint"),
            identical(rownames(result$diagnostics), "joint"),
            result$diagnostics$advi_draws == 8L, result$diagnostics$advi_iter == 1000L,
            identical(vi$metadata$method, "advi"), identical(vi$metadata$genes, p$genes),
            identical(vi$metadata$type_levels, p$type_levels),
            identical(vi$metadata$batch_levels, p$batch_levels),
            !any(c("draws", "draw_ids", "prep", "communication") %in% names(vi)),
            !any(endsWith(vi$parameter_summary$variable, "__")),
            all(c("mean", "median", "sd") %in% names(vi$parameter_summary)),
            !any(c("rhat", "ess_bulk", "ess_tail") %in% names(vi$parameter_summary)),
            all(c("elbo_converged", "iterations", "importance_ess", "max_weight") %in%
                  names(result$diagnostics)),
            nrow(vi$theta) == p$K^2 * p$P, nrow(vi$gene_activity) == p$N * p$G)

  fitted <- scLRcomm:::stan_fit(obj, method = "MCMC", chains = 2L, parallel_chains = 2L,
                                threads_per_chain = 2L, iter_warmup = 5L,
                                iter_sampling = 5L, seed = 7012L, refresh = 1L,
                                max_treedepth = 2L)
  free <- sub("\\[.*$", "", colnames(fitted$draws)) %in%
          names(expected)
  stopifnot(sum(free) == 1L + p$G * (p$K + p$H + 1L),
            fitted$config$n_parameters == sum(free),
            identical(fitted$config$method, "mcmc"),
            all(c("rhat", "ess_bulk", "ess_tail") %in% names(fitted$parameter_summary)),
            identical(fitted$config$parameter_counts, expected),
            any(grepl("Free parameters = 16", capture.output(print(fitted)), fixed = TRUE)),
            inherits(fitted, "scLRcomm"), identical(fitted$prep, obj$prep),
            is.matrix(fitted$draws), nrow(fitted$draws) == 10L,
            all(c("log_lambda[2,1]", "delta_free[1,1]", "alpha[1]", "log_phi[3]") %in% colnames(fitted$draws)),
            fitted$config$kappa == 4, identical(fitted$config$model, "gamma_type_mean"),
            !any(grepl("^log_(B|eta)|rho|omega|mu_nu|^a\\[", colnames(fitted$draws))),
            all(is.finite(fitted$draws)), nrow(fitted$diagnostic_summary) == 2L,
            is.data.frame(fitted$parameter_summary))
  for (g in seq_len(p$G)) {
    z <- fitted$draws
    tau <- z[, "s_tau"] * z[, sprintf("tau_std[%d]", g)]
    computed <- (tau * z[, sprintf("xi[1,%d]", g)]) %o% d$type_basis[, 1L]
    fitted_means <- z[, sprintf("log_lambda[%d,%d]", seq_len(p$K), g), drop = FALSE]
    stopifnot(max(abs(computed - fitted_means)) < 1e-9,
              max(abs(rowSums(fitted_means))) < 1e-10,
              all(z[, sprintf("delta[1,%d]", g)] == 0),
              all(z[, sprintf("delta[2,%d]", g)] == z[, sprintf("delta_free[1,%d]", g)]))
  }
}
