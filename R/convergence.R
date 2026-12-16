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

# Read keys directly from the returned list, including labels containing "/".
mcmc_convergence <- function(fits) {
  rows <- lapply(names(fits), function(key) mcmc_fit_row(fits[[key]], key))
  out <- do.call(rbind, rows)
  if (!is.null(out)) {
    rownames(out) <- out$group
    return(out)
  }
  data.frame(group = character(), pairs = character(),
             n_cells = integer(), chains = integer(), iter_warmup = integer(), iter_sampling = integer(),
             max_rhat = numeric(), max_rhat_parameter = character(),
             min_ess_bulk = numeric(), min_ess_bulk_parameter = character(),
             min_ess_tail = numeric(), min_ess_tail_parameter = character(),
             num_divergent = integer(), num_max_treedepth = integer(), min_ebfmi = numeric(),
             n_incomplete = integer())
}
