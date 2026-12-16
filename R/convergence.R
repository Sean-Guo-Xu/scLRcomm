# Summarise each joint fit once. The parameter table includes fixed and
# transformed quantities, so select only blocks that Stan actually samples.
mcmc_fit_row <- function(fit, group) {
  cfg <- fit$config
  if (!identical(cfg$method, "mcmc")) return(NULL)
  s <- fit$parameter_summary
  d <- fit$diagnostic_summary
  counts <- cfg$parameter_counts
  free <- sub("\\[.*$", "", s$variable) %in% names(counts)[counts > 0L]
  variable <- as.character(s$variable[free])
  metric <- function(x) {
    if (is.null(x)) return(rep(NA_real_, length(variable)))
    x <- x[free]
    x[!is.finite(x)] <- NA_real_
    x
  }
  rhat <- metric(s[["rhat"]])
  if (cfg$chains < 2L) rhat[] <- NA_real_
  bulk <- metric(s[["ess_bulk"]])
  tail <- metric(s[["ess_tail"]])
  # [1L] gives an NA index if no value is available for the whole fit.
  r <- which.max(rhat)[1L]
  b <- which.min(bulk)[1L]
  t <- which.min(tail)[1L]
  ebfmi <- d$ebfmi[is.finite(d$ebfmi)]
  pairs <- fit$prep$pairs
  data.frame(
    group = group,
    pairs = paste(pairs$ligand, "->", pairs$receptor, collapse = " | "),
    n_cells = fit$prep$N, chains = cfg$chains,
    iter_warmup = cfg$iter_warmup, iter_sampling = cfg$iter_sampling,
    max_rhat = rhat[r], max_rhat_parameter = variable[r],
    min_ess_bulk = bulk[b], min_ess_bulk_parameter = variable[b],
    min_ess_tail = tail[t], min_ess_tail_parameter = variable[t],
    num_divergent = sum(d$num_divergent), num_max_treedepth = sum(d$num_max_treedepth),
    min_ebfmi = if (length(ebfmi)) min(ebfmi) else NA_real_,
    n_incomplete = sum(counts) - sum(stats::complete.cases(rhat, bulk, tail)),
    stringsAsFactors = FALSE
  )
}

advi_fit_row <- function(fit, group) {
  cfg <- fit$config
  pairs <- fit$prep$pairs
  d <- fit$diagnostic_summary
  data.frame(group = group, pairs = paste(pairs$ligand, "->", pairs$receptor, collapse = " | "),
             n_cells = fit$prep$N, advi_iter = cfg$advi_iter, advi_draws = cfg$advi_draws,
             elbo_converged = d$elbo_converged, iterations = d$iterations,
             importance_ess = d$importance_ess, max_weight = d$max_weight,
             stringsAsFactors = FALSE)
}
