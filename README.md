# scLRcomm

scLRcomm infers relative ligand and receptor activity from single-cell raw UMI
counts. In version 0.0.31, `fit_communication()` handles one pair, many
independent pairs and joint fits. Each fit uses all cells. Use `group` to
share estimates for common genes within a fit and `cores` to control how
much work can run in parallel on one node.

## Fit independent pairs

Install the R package and configure CmdStanR with CmdStan and a C++ toolchain.
Supply a data frame of distinct pairs with exactly two columns named
`sendor` (ligand) and `receptor`, in that order. Use a
gene-by-cell matrix of raw counts with unique gene names and cell IDs.
Supply `libsize` from whole-RNA UMI totals measured before gene filtering
and `celltype` from the cell annotations.

~~~r
library(scLRcomm)

pairs <- data.frame(sendor = c("L1", "L1", "L2"), receptor = c("R1", "R2", "R3"))
counts <- rbind(L1 = c(1L, 0L, 3L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(2L, 1L, 0L, 3L), L2 = c(0L, 1L, 2L, 1L),
                R3 = c(1L, 2L, 0L, 0L))
colnames(counts) <- paste0("cell", 1:4)
libsize <- c(120L, 150L, 140L, 135L)
celltype <- c("A", "B", "A", "B")
by_pair <- fit_communication(pairs, counts, libsize, celltype)
names(by_pair$activity)  # "L1 -> R1" "L1 -> R2" "L2 -> R3"
fit <- by_pair$activity[["L1 -> R1"]]
head(fit$lambda)
head(fit$theta)
head(fit$parameter_summary)
by_pair$diagnostics["L1 -> R1", ]
~~~

The example uses synthetic counts. The optional `batch` adjusts for technical
batches within each fit. The default `batch = NULL` uses one batch.
Supply `libsize`, `celltype` and any `batch` vector with length `ncol(counts)`.
Unnamed vectors follow count column order. Each named vector must contain
every cell ID exactly once and is aligned to the columns.

## Fit selected pairs jointly

Supply `group` as an integer-valued vector, factor or character vector of
length `nrow(pairs)`. Each ID corresponds to the row at the same position
in the original `pairs` table. Vector names are ignored. Repeated IDs put
pairs in the same fit. To fit every pair together, use
`group = rep("all", nrow(pairs))`.

~~~r
group <- c("pathway_1", "pathway_1", "pathway_2")
by_group <- fit_communication(pairs, counts, libsize, celltype, group = group)
names(by_group$activity)  # "pathway_1" "pathway_2"
by_group$activity[["pathway_1"]]$theta
by_group$diagnostics["pathway_1", ]
~~~

Here the first two pairs share one estimate of L1 activity per cell and draw.
Separate fits estimate their gene parameters independently. Each gene must
retain one molecular role within a fit, but can switch roles across fits.
A missing partner excludes only that pair. No expression threshold is imposed.
Groups with no matched pairs are skipped.

`fit_communication()` returns a list with two elements, even for a single fit.

- `activity` is a named list of activity tables, parameter summaries and
  metadata for each fit. It excludes input counts and posterior draws.
- `diagnostics` is a data frame with one row per fit, in the same order.
  Its row names and `group` column match `names(by_group$activity)` above.

Group labels follow their first appearance in `pairs`. With `group = NULL`,
the names come from custom character row names of `pairs`, or from the two
genes for automatic row numbers. Results use `ligand` for the gene supplied
in `sendor`.

## Choose an inference method

`fit_communication()` defaults to mean-field ADVI for fast screening.
Set `method = "mcmc"` explicitly to run NUTS.
Supplying chain settings alone leaves ADVI selected.

~~~r
batch <- c("X", "X", "Y", "Y")
fit_mcmc <- fit_communication(
  pairs, counts, libsize, celltype, batch = batch, group = group,
  method = "mcmc", cores = 4L, chains = 4L,
  iter_warmup = 1000L, iter_sampling = 500L
)
fit_mcmc$diagnostics["pathway_1", ]
~~~

Each chain runs 1,000 warmup iterations and retains 500 draws. Each group
therefore has 2,000 retained draws across its four chains.

`advi_iter` caps optimisation at 10,000 iterations by default. `advi_draws`
controls how many draws to generate from the approximation (default 2,000).
For either method, `posterior_draws` can limit the draws used for activity
summaries and cell recovery. All draws contribute to parameter summaries.

For ADVI, check `by_group$diagnostics$elbo_converged`. Even after convergence,
the approximation can understate uncertainty. A large `max_weight` or small
`importance_ess` relative to the draw count can flag a poor approximation.
Refit priority groups with MCMC and check chain diagnostics before relying
on interval estimates.

## Interpret technical batch effects

The first label in sorted `metadata$batch_levels` is the reference. In the
example above, X has a log effect of zero. For Y, the three distinct genes
in `pathway_1` (L1, R1 and R2) jointly inform one mean shift `mu_delta[1]`.
Each gene has a single batch effect that applies to every cell type.
Other groups estimate their own batch parameters. A single batch or
`batch = NULL` adds no free batch parameters.

~~~r
fit <- fit_mcmc$activity[["pathway_1"]]
fit$metadata$batch_levels  # "X" "Y"
fit$metadata$genes
subset(fit$parameter_summary,
       variable %in% c("mu_delta[1]", "delta[2,1]", "delta[2,2]", "delta[2,3]"))
~~~

For batch `h > 1` and gene `g`, the count mean includes the multiplier
`exp(delta[h,g])`. The log effect is
`mu_delta[h-1] + 0.5 * z_delta[h-1,g]`. The shared mean has a normal prior
with mean zero and SD 0.3. The gene deviations `z_delta` are independent
standard normals. Given the shared mean, the prior variance of each log effect
is fixed at 0.25. Including uncertainty in the mean gives a marginal prior
variance of 0.34.

## Inspect NB2 precision

Each fit estimates one mean log precision `mu_phi` across its distinct genes.
For example, L1, R1 and R2 in `pathway_1` inform the same mean. Each gene
retains its own NB2 precision. Separate groups estimate their means independently.
The prior on `mu_phi` is normal with mean `log(8)` and SD 0.3. Given `mu_phi`,
each `log_phi[g]` has a normal prior centred on it with fixed SD 0.65.

~~~r
fit <- fit_mcmc$activity[["pathway_1"]]
fit$metadata$genes  # gene order for log_phi[g]
subset(fit$parameter_summary, variable == "mu_phi" | startsWith(variable, "log_phi["))
~~~

## Run fits in parallel

`cores` sets the total CPU budget on one node. The default is `cores = 2L`.
Set `cores = 1L` with the default `threads_per_chain = 1L` for serial
execution. The optional `batch` vector only adjusts for technical effects.

By default, each ADVI worker handles one fit at a time. With 32 cores and
one thread per fit, up to 32 fits can run concurrently.

For MCMC, workers take individual chains from a shared queue. With 24 fits,
`chains = 4L`, `cores = 32L` and one thread per chain, the queue contains
96 chains. The first eight fits start with four chains each.
When a worker finishes a chain, it can start the next
eligible chain immediately, even while other workers are still sampling.
Once a fit's chains finish, a worker combines them in chain ID order,
computes diagnostics and recovers cell activities.

The pool has up to `floor(cores / threads_per_chain)` workers. By default,
each fit can run as many of its chains as the pool allows. Set
`parallel_chains` to cap concurrent chains per fit. For a single fit, use
`cores = 32L`, `chains = 4L` and `threads_per_chain = 8L` to allocate up to
eight threads to each of four concurrent chains. Workers print CmdStanR
output directly. Several workers may each display `Chain 1` because each
call runs one chain. The sampler still uses distinct IDs within each fit.
Set `refresh = 0L` to suppress iteration updates.

## Select a range of groups outside the package

Number the distinct group labels in order of first appearance. Both ends are
inclusive. This works for integer, factor and character IDs. Use
the same input on every node. Subset the rows
of `pairs` and `group` together and keep all cells.

~~~r
ids <- unique(as.character(group))
start <- 1L
end <- 2L
stopifnot(1L <= start, start <= end, end <= length(ids))
keep <- group %in% ids[start:end]
part <- fit_communication(
  pairs[keep, , drop = FALSE], counts, libsize, celltype,
  batch = batch, group = group[keep], method = "mcmc", cores = 4L,
  seed = 20261124L + (start - 1L)
)
names(part$activity)
~~~

A script can read the endpoints from `commandArgs(trailingOnly = TRUE)`.
The seed offset maintains the same per-group seeds as one full run.

## Save results in your script

The function returns results in memory. Save the activity list and export the
diagnostics separately. This example assumes one writer.

~~~r
saveRDS(part$activity, "activity_mcmc.rds")
write.csv(part$diagnostics, "activity_mcmc_convergence.csv", row.names = TRUE)
~~~

If nodes update one shared RDS and CSV directly, use a file lock supported
across nodes. Hold the lock while reading the latest RDS, replacing entries
and diagnostic rows by name, and writing both files. Run the fits outside
the lock. Concurrent unprotected writes can lose updates.

MCMC diagnostics include the maximum R-hat, minimum bulk and tail ESS,
the corresponding free parameters, divergence and tree-depth counts, and
minimum chain E-BFMI. `n_incomplete` counts free parameters with unavailable
diagnostics. With one chain, R-hat is `NA`.

## Migrate a saved input list

For an older list `d` with `pairs`, `counts` and `cell_info`, pass the
original `pairs$group` separately as `group`. Name each cell vector by its
original cell ID.

~~~r
info <- d$cell_info
depth <- if (is.null(info$libsize)) info$library_size else info$libsize
result <- fit_communication(
  pairs = data.frame(sendor = d$pairs$ligand, receptor = d$pairs$receptor),
  counts = d$counts,
  libsize = setNames(depth, rownames(info)),
  celltype = setNames(info$cell_type, rownames(info)),
  batch = if (!is.null(info$batch)) setNames(info$batch, rownames(info)),
  group = d$pairs$group
)
~~~

## Model and output

For a cell of type t and gene g, the Gamma prior on activity Z has shape
kappa and rate kappa / lambda[t,g]. The default fixed shape is 4. Each
gene's fitted type means have geometric mean one across observed types.
The NB2 mean is the product of the size factor, batch multiplier, gene
baseline and Z. Stan integrates out individual states using u = Z / lambda.

| Field in `result$activity[[id]]` | Quantity summarised across posterior draws |
| --- | --- |
| lambda | Fitted Gamma mean for each gene and type |
| cell_state | Within-type relative activity u |
| gene_activity | Single-cell activity Z = lambda times u |
| theta | Sender ligand mean times receiver receptor mean |
| type_means | Pair-specific type potential averaged over partner types |
| cell_directions | Single-cell Z times the partner's type mean |
| cell_endpoints | Single-cell potential averaged over partner types |

Products use matched draws. Each activity table reports the mean, median
and 2.5% and 97.5% quantiles. Each fit also includes `parameter_summary` and
`metadata`. Use `genes`, `type_levels` and `batch_levels` in the metadata to
interpret parameter indices. The remaining metadata record `method`, `seed`,
`kappa` and `reference_depth`.

## Source layout

| Source | Responsibility |
| --- | --- |
| R/fit_communication.R | Public fitting function, worker setup and group scheduling |
| R/convergence.R | Per-fit diagnostics |
| R/results.R | Activity tables, parameter summaries and diagnostic rows in fit order |
| R/batch_chains.R | MCMC chain scheduling and per-group recovery |
| R/prepare_data.R | Input validation, pair matching, type contrasts and S3 objects |
| R/stan_fit.R | Priors, quadrature, ADVI, NUTS and diagnostics |
| inst/stan/communication.stan | Hierarchical Gamma means and marginal NB2 likelihood |
| R/cell_state.R | Conditional sampling of individual relative activities |
| R/posterior.R | Matched-draw summaries, type potentials and cell scores |
| man/ and tests/ | Function documentation and synthetic checks |

Run R CMD check on the source archive. Set SCLRCOMM_RUN_STAN_TESTS=true to
include short CmdStan execution checks with a configured toolchain.
