# scLRcomm

scLRcomm infers relative ligand and receptor activity from single-cell raw UMI
counts. A single fit uses each distinct gene once, even when several pairs
share the same ligand or receptor.

## Fit a group

Install the R package and configure CmdStanR with CmdStan and a C++ toolchain.
Prepare a table of distinct ligand-receptor pairs outside scLRcomm. Both
fitting functions require this table. Supply a gene-by-cell matrix of raw
counts and apply gene filtering before the call. Each cell needs its original
whole-RNA UMI total measured before gene filtering. Cell IDs in the metadata
must match the matrix column names.

~~~r
library(scLRcomm)

pairs <- data.frame(ligand = c("L1", "L1"), receptor = c("R1", "R2"))
counts <- rbind(L1 = c(1L, 0L, 3L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(2L, 1L, 0L, 3L))
colnames(counts) <- paste0("cell", 1:4)
cell_info <- data.frame(cell_type = c("A", "B", "A", "B"),
                        batch = c("X", "X", "Y", "Y"),
                        libsize = c(120L, 150L, 140L, 135L),
                        row.names = colnames(counts))
fit <- fit_communication(pairs, counts, cell_info)
fit$config$method
fit$diagnostic_summary
fit$config$parameter_counts
fit$communication$lambda
fit$communication$theta
~~~

The example uses synthetic counts to demonstrate the interface. A missing
partner excludes only that pair. No expression threshold is imposed. The
optional batch column defaults to one batch. The name library_size is also
accepted for libsize.

## Choose an inference method

Both fitting functions default to mean-field ADVI for fast screening.
To reproduce the previous NUTS workflow, set `method = "mcmc"` explicitly.
Supplying chain settings alone leaves ADVI selected.

~~~r
fit_mcmc <- fit_communication(pairs, counts, cell_info, method = "mcmc",
                              chains = 4L, iter_warmup = 1000L, iter_sampling = 500L)
fit_mcmc$diagnostic_summary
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

## Fit multiple groups

Supply a CSV with columns `ligand`, `receptor` and `group`. Each group is
fitted separately. A gene may switch roles across groups but must have a
single role within each group. Without a `group` column, all rows form one
group named `group_1`. Use gene names matching the rows of your count matrix.

~~~r
pairs <- read.csv("pairs.csv", colClasses = "character")
activity <- fit_communication_batch(pairs = pairs, counts = counts,
                                    cell_info = cell_info, cores = 32L,
                                    output = "activity.rds")
~~~

By default, each ADVI worker fits one group at a time. With 32 cores and
one thread per fit, up to 32 groups can run concurrently.

For MCMC, set the total CPU budget and the number of chains per group.

~~~r
activity_mcmc <- fit_communication_batch(
  pairs, counts, cell_info, method = "mcmc", chains = 4L, cores = 32L
)
~~~

With 24 groups, this queues 96 chains. The first eight groups start with
four chains each. When a worker finishes a chain, it can start the next
eligible chain immediately, even while other groups are still sampling.
Once a group's chains finish, a worker combines them in chain ID order,
computes diagnostics and recovers cell activities.

The pool has up to `floor(cores / threads_per_chain)` workers. By default,
each group can run as many of its chains as the pool allows. Set
`parallel_chains` to cap concurrent chains per group. Workers print CmdStanR
output directly. Several workers may each display `Chain 1` because each
call runs one chain. The sampler still uses distinct IDs within each group.
Set `refresh = 0L` to suppress iteration updates.

Results follow input order. With `output = NULL`, the list stays in memory.
With an output path, the coordinator updates the cumulative RDS as each
group completes, including cell recovery. Use a separate path when manually
running unfinished groups.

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
| R/fit_communication.R | Public single-group entry point |
| R/fit_communication_batch.R | Batch setup, group scheduling and incremental saving |
| R/batch_chains.R | MCMC chain scheduling and per-group recovery |
| R/prepare_data.R | Input validation, pair matching, type contrasts and S3 objects |
| R/stan_fit.R | Priors, quadrature, ADVI, NUTS and diagnostics |
| inst/stan/communication.stan | Hierarchical Gamma means and marginal NB2 likelihood |
| R/cell_state.R | Conditional sampling of individual relative activities |
| R/posterior.R | Matched-draw summaries, type potentials and cell scores |
| man/ and tests/ | Function documentation and synthetic checks |

Run R CMD check on the source archive. Set SCLRCOMM_RUN_STAN_TESTS=true to
include short CmdStan execution checks with a configured toolchain.
