\name{fit_communication_batch}
\alias{fit_communication_batch}
\title{Fit groups of ligand-receptor pairs on local CPU cores}
\description{
Fits each group of ligand-receptor pairs independently on local workers.
The default ADVI method schedules whole groups. MCMC schedules individual
chains across groups.
}
\usage{
fit_communication_batch(pairs, counts, cell_info,
                        chains = 4L, parallel_chains = NULL, threads_per_chain = 1L,
                        iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                        refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                        posterior_draws = NULL, cores = 2L, output = NULL,
                        kappa = 4, method = "advi", advi_iter = 10000L,
                        advi_draws = 2000L)
}
\arguments{
  \item{pairs}{Required user-supplied data frame with columns \code{ligand},
  \code{receptor}, and optionally \code{group}. Select pairs and assign their
  groups before fitting. A table with only the two gene columns forms one group named
  \code{group_1}. Each directed pair must be unique. A gene may appear in
  multiple pairs in a group provided it has the same molecular role.}
  \item{counts}{Dense or sparse matrix of raw whole UMI counts, with unique
  gene names in rows and unique cell IDs in columns. Apply any desired
  gene filtering before calling this function.}
  \item{cell_info}{Data frame with the count matrix's cell IDs as row names
  and a \code{cell_type} column. Optional \code{batch} labels default to a
  single batch. Supply whole-RNA UMI totals before gene filtering in
  \code{libsize} or \code{library_size} for every matrix. If both columns are
  present they must agree. Each value must be a positive integer at least
  as large as the corresponding column sum of \code{counts}.}
  \item{chains}{Number of MCMC chains to run per group.}
  \item{parallel_chains}{Maximum simultaneous MCMC chains per group.
  The default \code{NULL} allows up to
  \code{min(chains, floor(cores / threads_per_chain))}. An explicit positive
  integer limits concurrency within each group. Its effective limit,
  \code{min(chains, parallel_chains)}, must fit the total CPU budget.}
  \item{threads_per_chain}{Number of CPU threads available to each ADVI fit
  or each MCMC chain.}
  \item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain.}
  \item{seed}{Base seed for the fits and single-cell recovery. Group seeds
  are determined by the order in which groups first appear in \code{pairs},
  independently of which worker receives each group.}
  \item{refresh}{Interval between native CmdStanR progress updates. Zero
  suppresses iteration updates. Parallel workers may each print \code{Chain 1}
  because they run one chain per call.}
  \item{adapt_delta}{Target acceptance probability during adaptation.}
  \item{max_treedepth}{Maximum NUTS tree depth.}
  \item{posterior_draws}{Number of retained draws per group to use for
  posterior summaries and activity recovery. The default uses all draws.
  Each fit retains its full matrix of global draws.}
  \item{cores}{Total local CPU budget, including concurrent chains and
  threads within each group. The default is two cores.}
  \item{output}{Optional path to an RDS file. After each group finishes the
  coordinator replaces this file with the named list of all groups saved in
  the current run. The final list is also returned. With
  \code{NULL}, the result is returned in memory.}
  \item{kappa}{Fixed positive Gamma shape applied to every gene in all
  groups. The default of 4 gives a within-type prior coefficient of
  variation of 0.5. NB2 precision remains gene-specific in each fit.}
  \item{method}{Inference method for all groups. Use \code{"advi"} for
  mean-field variational inference (default) or \code{"mcmc"} for NUTS
  sampling. Method names are case insensitive.}
  \item{advi_iter}{Maximum number of ADVI optimisation iterations per group.}
  \item{advi_draws}{Number of global draws to retain from each group's
  variational approximation.}
}
\details{
Before dispatch, the coordinator matches each ligand and receptor to the row
names of \code{counts}. A missing endpoint skips that pair. No expression
threshold is applied. Empty groups are skipped. If no pair matches, the
function stops before fitting. Each retained group keeps its original name,
order and seed. All groups use the same cells and supplied whole-RNA depths.

ADVI ignores chain-specific arguments. To use MCMC, set \code{method = "mcmc"}
explicitly. ADVI can underestimate uncertainty, so consider checking important
groups with MCMC. See \code{\link{fit_communication}} for method-specific
controls and diagnostics.

At most \code{floor(cores / threads_per_chain)} workers can run concurrently.
Each ADVI worker fits one group and recovers its cell activities before taking
another group. With \code{cores = 32L} and the default settings, up to 32
groups run at once.

For MCMC, a free worker can take the next chain in input order from a group
below its concurrency limit. With 24 groups, four chains per group, 32 cores
and one thread per chain, the first eight groups start all four chains each.
As soon as a worker finishes, it can start a chain for the ninth group.
When all chains of a group finish, a worker combines the draws in chain ID
order, computes diagnostics and recovers cell activities. Recovery uses the
same worker pool. Only complete groups are written to \code{output}.

Input checks follow \code{\link{fit_communication}}. Each group is fitted
independently. The scale for gene-specific type contrasts is shared within
each group. The same gene in two separate groups is estimated separately.
Full results hold all groups' global draws and cell-level
summaries in memory.

After an interruption, \code{names(readRDS(output))} gives the groups already
saved. To continue manually, exclude those groups from the original pair table,
run the remainder with a different output path, and combine the two lists.
Each update serializes the accumulated results, so writes grow with the run.
}
\value{
A list of retained groups, in order of first appearance in \code{pairs}. Each
element is a complete \code{\link{scLRcomm-class}} object as returned by
\code{\link{fit_communication}}. For a group named \code{g},
\code{result[["g"]]$communication$theta} contains type-to-type potentials and
\code{result[["g"]]$communication$cell_endpoints} contains per-cell sender
and receiver activities.
Use \code{result[["g"]]$config$n_parameters} to inspect the number of
free parameters estimated in that group and \code{result[["g"]]$config$method}
to inspect the inference method.
}
\examples{
\dontrun{
# full_counts contains the unfiltered RNA counts for the same cells.
pairs <- read.csv("pairs.csv", colClasses = "character")
cell_info$libsize <- Matrix::colSums(full_counts)[rownames(cell_info)]
result <- fit_communication_batch(pairs = pairs, counts = counts,
                                  cell_info = cell_info, cores = 32L,
                                  output = "activity.rds")
names(result)
head(result[[1L]]$communication$lambda)
head(result[[1L]]$communication$cell_endpoints)

# Queue four MCMC chains per group across 32 local cores.
check <- fit_communication_batch(pairs, counts, cell_info, cores = 32L,
                                 method = "mcmc", chains = 4L)
check[[1L]]$diagnostic_summary
}
}
\seealso{\code{\link{fit_communication}}}
