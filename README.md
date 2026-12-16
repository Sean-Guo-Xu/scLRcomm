# scLRcomm

scLRcomm infers relative ligand and receptor activity from single-cell raw UMI
counts. Both fitting functions use all cells in every fit. By default, each
matched ligand-receptor pair gets an independent fit. Use `group` to fit
selected pairs jointly and share estimates for common genes.

## Fit independent pairs

Install the R package and configure CmdStanR with CmdStan and a C++ toolchain.
Both fitting functions require a data frame of distinct pairs with exactly
two columns named `sendor` (ligand) and `receptor`, in that order. Use a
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
names(by_pair)  # "L1 -> R1" "L1 -> R2" "L2 -> R3"
fit <- by_pair[["L1 -> R1"]]
fit$config$method
fit$diagnostic_summary
fit$config$parameter_counts
fit$communication$lambda
fit$communication$theta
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
names(by_group)  # "pathway_1" "pathway_2"
by_group[["pathway_1"]]$communication$theta
~~~

Here the first two pairs share one estimate of L1 activity per cell and draw.
Separate fits estimate their gene parameters independently. Each gene must
retain one molecular role within a fit, but can switch roles across fits.
A missing partner excludes only that pair. No expression threshold is imposed.
Groups with no matched pairs are skipped.

Both functions return a flat named list, even for one fit. Group labels follow
their first appearance in `pairs`. With `group = NULL`, the names come from
custom character row names of `pairs`, or from the two genes for automatic
row numbers. Results use `ligand` for the gene supplied in `sendor`.

## Choose an inference method

Both fitting functions default to mean-field ADVI for fast screening.
To reproduce the previous NUTS workflow, set `method = "mcmc"` explicitly.
Supplying chain settings alone leaves ADVI selected.

~~~r
fit_mcmc <- fit_communication(pairs, counts, libsize, celltype, group = group,
                              method = "mcmc", chains = 4L,
                              iter_warmup = 1000L, iter_sampling = 500L)
fit_mcmc[["pathway_1"]]$diagnostic_summary
~~~

`advi_iter` caps optimisation at 10,000 iterations by default. `advi_draws`
controls how many draws to keep from the approximation (default 2,000).
For either method, `posterior_draws` can limit the draws used for communication
summaries and cell recovery while the fit keeps all global draws.

Check `fit$diagnostic_summary$elbo_converged` for ADVI. Even after convergence,
the approximation can understate uncertainty. A large `max_weight` or small
`importance_ess` relative to the draw count can flag a poor approximation.
Refit priority groups with MCMC and check chain diagnostics before relying
on interval estimates.

## Run fits in parallel

`fit_communication()` processes fits sequentially. Use `fit_communication_batch()`
to run independent fits in parallel or save results as they finish.

~~~r
batch <- c("X", "X", "Y", "Y")
out <- "results/activity.rds"
activity <- fit_communication_batch(
  pairs, counts, libsize, celltype, batch = batch, group = group,
  cores = 2L, output = out
)
activity[["pathway_1"]]$communication$theta
~~~

By default, each ADVI worker handles one fit at a time. With 32 cores and
one thread per fit, up to 32 fits can run concurrently.

For MCMC, set the total CPU budget and the number of chains per fit.

~~~r
activity_mcmc <- fit_communication_batch(
  pairs, counts, libsize, celltype, batch = batch, group = group,
  method = "mcmc", chains = 4L, cores = 32L
)
~~~

With 24 fits, this queues 96 chains. The first eight fits start with
four chains each. When a worker finishes a chain, it can start the next
eligible chain immediately, even while other workers are still sampling.
Once a fit's chains finish, a worker combines them in chain ID order,
computes diagnostics and recovers cell activities.

The pool has up to `floor(cores / threads_per_chain)` workers. By default,
each fit can run as many of its chains as the pool allows. Set
`parallel_chains` to cap concurrent chains per fit. Workers print CmdStanR
output directly. Several workers may each display `Chain 1` because each
call runs one chain. The sampler still uses distinct IDs within each fit.
Set `refresh = 0L` to suppress iteration updates.

## Save results and refit selected groups

With `output = NULL`, results stay in memory. With an RDS path, each completed
fit replaces the entry with the same name or adds a new entry.
The function preserves other entries and returns the full saved list.
Each call refits all supplied groups. Use one batch call at a time per output
path because each call reads the existing file once before scheduling workers.
Older nested results or results split by cell group require a new output path.

To refit just `pathway_1` with MCMC, keep all cells and submit every row of
that group to the same path. With `group = NULL`, submit the desired rows
with their original pair names.

~~~r
j <- group == "pathway_1"
activity <- fit_communication_batch(
  pairs[j, , drop = FALSE], counts, libsize, celltype,
  batch = batch, group = group[j],
  method = "mcmc", chains = 4L, cores = 4L, output = out
)
# Preserve leading zeroes in IDs such as "007".
diagnostics <- read.csv("results/activity_convergence.csv", row.names = 1L,
                        colClasses = c(X = "character", group = "character"))
diagnostics["pathway_1", ]
~~~

The companion `<stem>_convergence.csv` contains one row per saved MCMC fit.
The row name and `group` column both hold the corresponding list name.
It reports the maximum R-hat, minimum bulk and tail ESS, the corresponding
free parameters, divergence and tree-depth counts, and minimum chain E-BFMI.
`n_incomplete` counts free parameters with unavailable diagnostics. With
one chain, R-hat is `NA`. A new ADVI-only run writes just the RDS.

## Migrate a saved input list

For an older list `d` with `pairs`, `counts` and `cell_info`, pass the
original `pairs$group` separately as `group`. Name each cell vector by its
original cell ID.

~~~r
info <- d$cell_info
depth <- if (is.null(info$libsize)) info$library_size else info$libsize
activity <- fit_communication_batch(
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

| Field in fit$communication | Quantity summarised across posterior draws |
| --- | --- |
| lambda | Fitted Gamma mean for each gene and type |
| cell_state | Within-type relative activity u |
| gene_activity | Single-cell activity Z = lambda times u |
| theta | Sender ligand mean times receiver receptor mean |
| type_means | Pair-specific type potential averaged over partner types |
| cell_directions | Single-cell Z times the partner's type mean |
| cell_endpoints | Single-cell potential averaged over partner types |

Products use matched draws. In version 0.0.17, type_activity represented
the sample mean of recovered cells. In this version it aliases lambda.
Refit the original counts to estimate the new type means. Previously saved
fits retain their original scoring method during posterior recovery.

## Source layout

| Source | Responsibility |
| --- | --- |
| R/fit_communication.R | Sequential fitting and cell recovery for each pair or group of pairs |
| R/fit_communication_batch.R | Batch setup and group scheduling |
| R/batch_output.R | Merging completed fits and saving the RDS and CSV |
| R/convergence.R | Per-fit summaries of MCMC diagnostics |
| R/batch_chains.R | MCMC chain scheduling and per-group recovery |
| R/prepare_data.R | Input validation, pair matching, type contrasts and S3 objects |
| R/stan_fit.R | Priors, quadrature, ADVI, NUTS and diagnostics |
| inst/stan/communication.stan | Hierarchical Gamma means and marginal NB2 likelihood |
| R/cell_state.R | Conditional sampling of individual relative activities |
| R/posterior.R | Matched-draw summaries, type potentials and cell scores |
| man/ and tests/ | Function documentation and synthetic checks |

Run R CMD check on the source archive. Set SCLRCOMM_RUN_STAN_TESTS=true to
include short CmdStan execution checks with a configured toolchain.
