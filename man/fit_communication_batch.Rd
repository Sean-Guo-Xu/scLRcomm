\name{fit_communication_batch}
\alias{fit_communication_batch}
\title{Fit ligand-receptor pairs or groups of pairs in parallel}
\description{
Fits each matched pair independently by default. Supply \code{group} to
fit selected pairs jointly. Every fit uses all cells. The default ADVI
method schedules whole fits. MCMC schedules individual chains across fits.
}
\usage{
fit_communication_batch(pairs, counts, libsize, celltype,
                        batch = NULL, group = NULL,
                        chains = 4L, parallel_chains = NULL, threads_per_chain = 1L,
                        iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                        refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                        posterior_draws = NULL, cores = 2L, output = NULL,
                        kappa = 4, method = "advi", advi_iter = 10000L,
                        advi_draws = 2000L)
}
\arguments{
  \item{pairs}{Data frame of distinct pairs with exactly two columns named
  \code{sendor} (ligand) and \code{receptor}, in that order. A gene can
  occur in multiple pairs in a group if it keeps the same molecular role.
  Results use \code{ligand} for the gene supplied in \code{sendor}.}
  \item{counts}{Dense or sparse matrix of raw whole UMI counts, with unique
  gene names in rows and unique cell IDs in columns. Apply any desired
  gene filtering before calling this function.}
  \item{libsize}{Required vector of whole-RNA UMI totals before gene
  filtering. Each value must be a positive integer at least as large as
  the corresponding column sum of \code{counts}.}
  \item{celltype}{Required vector of cell type labels.}
  \item{batch}{Optional vector of technical batch labels. The default
  \code{NULL} assigns all cells to one batch.}
  \item{group}{Optional integer-valued vector, factor or character vector
  of length \code{nrow(pairs)}. IDs follow the original row order of
  \code{pairs}. Vector names are ignored. Pairs with the same ID are
  fitted jointly. The default \code{NULL} fits each pair independently.}
  \item{chains}{Number of MCMC chains to run per fit.}
  \item{parallel_chains}{Maximum simultaneous MCMC chains per fit.
  The default \code{NULL} allows up to
  \code{min(chains, floor(cores / threads_per_chain))}. An explicit positive
  integer limits concurrency within each fit. Its effective limit,
  \code{min(chains, parallel_chains)}, must fit the total CPU budget.}
  \item{threads_per_chain}{Number of CPU threads available to each ADVI fit
  or each MCMC chain.}
  \item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain.}
  \item{seed}{Base seed for the fits and single-cell recovery. Seeds are
  assigned independently of worker scheduling.}
  \item{refresh}{Interval between native CmdStanR progress updates. Zero
  suppresses iteration updates. Parallel workers may each print \code{Chain 1}
  because they run one chain per call.}
  \item{adapt_delta}{Target acceptance probability during adaptation.}
  \item{max_treedepth}{Maximum NUTS tree depth.}
  \item{posterior_draws}{Number of retained draws per fit to use for
  posterior summaries and activity recovery. The default uses all draws.
  Each fit retains its full matrix of global draws.}
  \item{cores}{Total local CPU budget, including concurrent chains and
  threads within each fit. The default is two cores.}
  \item{output}{Optional path to a cumulative RDS file. Each completed fit
  updates the matching list entry or adds a new one. For MCMC, the same
  directory also receives a convergence CSV. The default \code{NULL}
  keeps results in memory and writes neither file.}
  \item{kappa}{Fixed positive Gamma shape applied to every gene in all
  fits. The default of 4 gives a within-type prior coefficient of
  variation of 0.5. NB2 precision remains gene-specific in each fit.}
  \item{method}{Inference method for all fits. Use \code{"advi"} for
  mean-field variational inference (default) or \code{"mcmc"} for NUTS
  sampling. Method names are case insensitive.}
  \item{advi_iter}{Maximum number of ADVI optimisation iterations per fit.}
  \item{advi_draws}{Number of global draws to retain from each fit's
  variational approximation.}
}
\details{
Each supplied cell vector (\code{libsize}, \code{celltype} or \code{batch})
must have length \code{ncol(counts)}. Unnamed vectors follow column order.
Each named cell vector must contain every cell ID exactly once and is
reordered independently to match \code{colnames(counts)}.

Before dispatch, the coordinator matches each ligand and receptor to the row
names of \code{counts}. A missing endpoint skips that pair. No expression
threshold is applied. Empty pair groups are skipped. If no pair matches, the
function stops before fitting. Every fit uses all cells and adjusts for
technical effects using \code{batch}. Pairs in the same fit share the
estimated activity of common genes. Separate fits are independent.

ADVI ignores chain-specific arguments. To use MCMC, set \code{method = "mcmc"}
explicitly. ADVI can underestimate uncertainty, so consider checking important
groups with MCMC. See \code{\link{fit_communication}} for method-specific
controls and diagnostics.

At most \code{floor(cores / threads_per_chain)} workers can run concurrently.
Each ADVI worker completes one fit and recovers its cell activities before
taking another fit. With \code{cores = 32L} and the default settings, up to
32 fits run at once.

For MCMC, a free worker can take the next chain in input order from a fit
below its concurrency limit. With 24 fits, four chains per fit, 32 cores
and one thread per chain, the first eight fits start all four chains each.
As soon as a worker finishes, it can start a chain for the ninth fit.
When all chains of a fit finish, a worker combines the draws in chain ID
order, computes diagnostics and recovers cell activities. Recovery uses the
same worker pool. Only complete fits are written to \code{output}.

Input checks follow \code{\link{fit_communication}}. Each fit estimates its
own gene parameters and shares a scale for type contrasts across its genes.
Full results hold all global draws and cell-level summaries in memory.

\strong{Updating saved results.} Each call refits all supplied groups.
The coordinator reads any existing result once before scheduling workers.
Use one batch call at a time for each output path. Each update replaces
the complete fit with the same name or adds a new entry. Other entries
are preserved. Older nested results or results split by cell group
require a new output path.

To refit a subset, reuse the output path and fit names. Pass the desired
rows of \code{pairs} and, if supplied, the same positions of \code{group}.
For a joint fit, include every pair you want to keep in that group.

\strong{MCMC diagnostics.} For \code{output = "results/activity.rds"}, the
coordinator updates \code{results/activity_convergence.csv} with one row
per saved MCMC fit. The first column holds the list names as row names.
A new ADVI-only run writes just the RDS.
\itemize{
  \item \code{group} holds the list name for either a pair or a joint fit.
  The columns \code{pairs}, \code{n_cells},
  \code{chains}, \code{iter_warmup} and \code{iter_sampling} identify the fit.
  \item \code{max_rhat}, \code{min_ess_bulk} and \code{min_ess_tail}
  summarize free parameters. The corresponding columns ending in
  \code{_parameter} identify the parameters at those extremes.
  \code{n_incomplete} counts free parameters with any of these diagnostics
  unavailable. Single-chain R-hat is \code{NA}.
  \item \code{num_divergent} and \code{num_max_treedepth} are totals across
  chains. \code{min_ebfmi} is the lowest chain E-BFMI.
}
}
\value{
A flat named list of \code{\link{scLRcomm-class}} objects, even for one fit.
With \code{group = NULL}, each matched pair gives one entry in input order.
Custom character row names of \code{pairs} supply the fit names. For
automatic row numbers the names come from the two genes, for example
\code{L1 -> R1}. With \code{group} supplied, retained groups are named by ID
in order of first appearance in \code{pairs}. Character IDs such as
\code{"007"} and \code{"7"} stay distinct.
With an existing \code{output}, the list also contains retained fits from
prior calls. See \code{\link{fit_communication}} for each fit's contents.
}
\examples{
pairs <- data.frame(sendor = c("L1", "L1", "L2"), receptor = c("R1", "R2", "R3"))
counts <- rbind(L1 = c(1L, 0L, 2L, 1L), R1 = c(0L, 2L, 1L, 0L),
                R2 = c(0L, 1L, 2L, 0L), L2 = c(3L, 1L, 0L, 2L),
                R3 = c(0L, 1L, 1L, 2L))
colnames(counts) <- paste0("cell", 1:4)
libsize <- c(100L, 200L, 250L, 175L)
celltype <- c("A", "B", "A", "B")
batch <- c("X", "X", "Y", "Y")
group <- c("pathway_1", "pathway_1", "pathway_2")
\dontrun{
by_pair <- fit_communication_batch(pairs, counts, libsize, celltype)
names(by_pair)  # "L1 -> R1" "L1 -> R2" "L2 -> R3"

result <- fit_communication_batch(pairs, counts, libsize, celltype,
                                  batch = batch, group = group, cores = 2L,
                                  output = "results/activity.rds")
names(result)  # "pathway_1" "pathway_2"
head(result[["pathway_1"]]$communication$lambda)
head(result[["pathway_1"]]$communication$cell_endpoints)

# Refit both pairs in pathway_1 on the same cells.
j <- group == "pathway_1"
result <- fit_communication_batch(
  pairs[j, , drop = FALSE], counts, libsize, celltype,
  batch = batch, group = group[j],
  method = "mcmc", chains = 4L, cores = 4L, output = "results/activity.rds"
)
# Keep IDs such as "007" as character strings.
diagnostics <- read.csv("results/activity_convergence.csv", row.names = 1L,
                        colClasses = c(X = "character", group = "character"))
diagnostics["pathway_1", ]
}
}
\seealso{\code{\link{fit_communication}}}
