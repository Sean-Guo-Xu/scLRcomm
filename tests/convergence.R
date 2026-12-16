library(scLRcomm)
diagnostics <- scLRcomm:::mcmc_convergence

fit <- structure(list(
  prep = list(N = 2L, cells = data.frame(cell_id = c("a", "b")),
              pairs = data.frame(ligand = "L", receptor = c("R1", "R2"))),
  config = list(method = "mcmc", chains = 2L, iter_warmup = 50L, iter_sampling = 100L,
                parameter_counts = c(s_tau = 1L, alpha = 2L, xi = 0L)),
  parameter_summary = data.frame(
    variable = c("lp__", "s_tau", "alpha[1]", "alpha[2]", "log_lambda[1,1]", "delta[1,1]"),
    rhat = c(5, 1, 1.03, 1.01, 2, NA),
    ess_bulk = c(1, 30, 45, 60, 2, NA),
    ess_tail = c(1, 50, 60, 40, 2, NA)),
  diagnostic_summary = data.frame(chain = 1:2, num_divergent = c(1L, 2L),
                                  num_max_treedepth = c(3L, 1L), ebfmi = c(0.4, 0.2))
), class = "scLRcomm")
vi <- fit
vi$config$method <- "advi"
vi$parameter_summary <- vi$diagnostic_summary <- NULL

d <- diagnostics(list(ignored = vi, pathway = fit))
stopifnot(nrow(d) == 1L, identical(rownames(d), "pathway"), d$group == "pathway",
          d$pairs == "L -> R1 | L -> R2", d$n_cells == 2L,
          d$max_rhat == 1.03, d$max_rhat_parameter == "alpha[1]",
          d$min_ess_bulk == 30, d$min_ess_bulk_parameter == "s_tau",
          d$min_ess_tail == 40, d$min_ess_tail_parameter == "alpha[2]",
          d$num_divergent == 3, d$num_max_treedepth == 4,
          d$min_ebfmi == 0.2, d$n_incomplete == 0L)
empty <- diagnostics(list())
stopifnot(nrow(empty) == 0L, identical(names(empty), names(d)),
          identical(empty, diagnostics(list(a = vi, b = vi))))

single <- fit
single$config$chains <- 1L
single$diagnostic_summary <- single$diagnostic_summary[1L, ]
single$diagnostic_summary$ebfmi <- NA_real_
one <- diagnostics(list("case / A" = single))
stopifnot(identical(rownames(one), "case / A"), one$group == "case / A",
          is.na(one$max_rhat), is.na(one$max_rhat_parameter),
          one$min_ess_bulk == 30, one$n_incomplete == 3L, is.na(one$min_ebfmi))

bad <- fit
bad$parameter_summary$rhat[3L] <- NA_real_
bad$parameter_summary$ess_bulk[3L] <- Inf
bad$parameter_summary$ess_tail[3L] <- NaN
all_missing <- fit
all_missing$parameter_summary$ess_bulk <- NA_real_
out <- diagnostics(list("case / A" = bad, vi = vi, "007" = all_missing, control = fit))
stopifnot(identical(out$group, c("case / A", "007", "control")),
          identical(rownames(out), out$group),
          identical(out$n_incomplete, c(1L, 3L, 0L)),
          out$max_rhat_parameter[1L] == "alpha[2]",
          is.na(out$min_ess_bulk[2L]), is.na(out$min_ess_bulk_parameter[2L]))
