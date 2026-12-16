# Discard the raw counts, draws and sampler state on the fitting worker.
# Retain the level order needed to interpret indexed Stan parameters.
compact_fit <- function(fit, group) {
  p <- fit$prep
  cfg <- fit$config
  diagnostics <- if (cfg$method == "mcmc") mcmc_fit_row(fit, group) else advi_fit_row(fit, group)
  activity <- fit$communication[c("theta", "lambda", "type_means", "cell_state",
                                  "gene_activity", "cell_endpoints", "cell_directions")]
  s <- as.data.frame(fit$parameter_summary)
  activity$parameter_summary <- s[!endsWith(as.character(s$variable), "__"), , drop = FALSE]
  activity$metadata <- list(genes = p$genes, type_levels = p$type_levels,
                            batch_levels = p$batch_levels, method = cfg$method,
                            seed = cfg$seed, kappa = cfg$kappa, reference_depth = p$reference_depth)
  list(activity = activity, diagnostics = diagnostics)
}

# Group IDs may be arbitrary strings, including formal argument names of rbind.
combine_results <- function(fits) {
  activity <- lapply(fits, "[[", "activity")
  diagnostics <- do.call(rbind, unname(lapply(fits, "[[", "diagnostics")))
  stopifnot(identical(diagnostics$group, names(activity)))
  rownames(diagnostics) <- names(activity)
  list(activity = activity, diagnostics = diagnostics)
}
