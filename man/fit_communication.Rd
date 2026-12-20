\name{fit_communication}
\alias{fit_communication}
\title{Fit ligand-receptor pairs individually or in groups}
\description{
Fits hierarchical models to raw single-cell counts with CmdStanR. Each
fit uses all cells and returns posterior summaries for directed cell-type
communication and the relative activity of individual cells.
}
\usage{
fit_communication(pairs, counts, libsize, celltype, batch = NULL, group = NULL,
                  chains = 4L, parallel_chains = NULL, threads_per_chain = 1L,
                  iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                  refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                  posterior_draws = NULL, kappa = 4, method = "advi",
                  advi_iter = 10000L, advi_draws = 2000L, cores = 2L)
}
\arguments{
  \item{pairs}{Data frame of distinct pairs with exactly two columns named
  \code{sendor} (ligand) and \code{receptor}, in that order. Each gene can
  occur in multiple pairs in the same role. Results use \code{ligand} for
  the gene supplied in \code{sendor}.}
  \item{counts}{Dense or sparse gene-by-cell matrix of nonnegative, whole
  UMI counts. Gene names and cell IDs must be unique. Apply any desired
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
  \item{chains}{Number of MCMC chains per fit.}
  \item{parallel_chains}{Maximum simultaneous MCMC chains per fit.
  The default \code{NULL} allows up to
  \code{min(chains, floor(cores / threads_per_chain))}. If you supply a
  positive integer, the effective limit \code{min(chains, parallel_chains)}
  must fit the total CPU budget.}
  \item{threads_per_chain}{CPU threads available to each ADVI fit or each
  MCMC chain during likelihood evaluation. This cannot exceed \code{cores}.}
  \item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain.
  Zero warmup disables adaptation.}
  \item{seed}{Base seed for Stan fitting and single-cell recovery.
  Each fit's seed is independent of worker scheduling.}
  \item{refresh}{How often CmdStan reports iterations in the console. Zero
  suppresses iteration updates.}
  \item{adapt_delta}{Target acceptance probability during adaptation.}
  \item{max_treedepth}{Maximum NUTS tree depth.}
  \item{posterior_draws}{Number of draws per fit for communication summaries
  and cell recovery. The default \code{NULL} uses all draws. Parameter
  summaries and diagnostics always use the full sample.}
  \item{kappa}{Fixed positive Gamma shape for every gene and cell type.
  The default of 4 gives a within-type prior coefficient of variation of 0.5.
  A larger value shrinks cell activities more tightly toward their type mean.
  The NB2 precision is estimated separately for each gene.}
  \item{method}{Inference method, either \code{"advi"} for mean-field
  variational inference (default) or \code{"mcmc"} for NUTS sampling.
  Method names are case insensitive.}
  \item{advi_iter}{Maximum number of ADVI optimisation iterations per fit.}
  \item{advi_draws}{Number of global draws to generate from each fit's ADVI
  approximation.}
  \item{cores}{Total CPU budget on one node, including concurrent fits,
  chains and threads. The default is two cores. Set \code{cores = 1L} with
  \code{threads_per_chain = 1L} to run serially.}
}
\details{
Each supplied cell vector (\code{libsize}, \code{celltype} or \code{batch})
must have length \code{ncol(counts)}. Unnamed vectors follow column order.
Each named cell vector must contain every cell ID exactly once and is
reordered independently to match \code{colnames(counts)}.

Each fit uses all supplied cells. Use \code{group = rep("all", nrow(pairs))}
for a joint fit of all matched pairs.

\strong{Technical batches.} The first label in sorted
\code{metadata$batch_levels} is the reference, with log effect zero.
For each other batch \eqn{h}, all distinct genes in the same fit share
a mean log shift \code{mu_delta[h-1]}. The conditional prior standard
deviation around that mean is fixed at 0.5. Each gene's log effect
\code{delta[h,g]} applies to all cell types. Separate groups estimate these
parameters independently.
With \code{batch = NULL} or one observed batch there are no free batch
parameters. See \code{\link{stan_fit}} for the priors.

Set \code{method = "mcmc"} explicitly to run NUTS. ADVI ignores
\code{chains}, \code{parallel_chains}, \code{iter_warmup}, \code{iter_sampling},
\code{adapt_delta} and \code{max_treedepth}. MCMC ignores \code{advi_iter}
and \code{advi_draws}. Both methods use the same model and recovery procedure.
The maximum \code{posterior_draws} is \code{advi_draws} for ADVI and
\code{chains * iter_sampling} for MCMC.

ADVI is useful for screening. Convergence of its evidence lower bound (ELBO)
does not guarantee accurate posterior intervals. Mean-field ADVI can
underestimate uncertainty. For conclusions that depend on interval estimates,
refit selected groups with MCMC and check the chain diagnostics.

\strong{Parallel execution.} The function uses up to
\code{floor(cores / threads_per_chain)} local workers. For ADVI, a worker
completes one fit and recovers cell activities before taking another fit.
For MCMC, the workers share a queue of individual chains. A free worker
takes the next chain in input order from a fit below its concurrency limit.
For example, with 24 fits, four chains per fit, 32 cores and one thread
per chain, the first eight fits start all four chains each. With a single
fit, four chains can run concurrently with eight threads each if you set
\code{cores = 32L} and \code{threads_per_chain = 8L}.

After the last chain of a fit finishes, a worker combines the draws in
chain ID order, computes diagnostics and recovers cell activities. Several
workers can each print \code{Chain 1} when running one chain per call.
The sampler uses distinct chain IDs within each fit.

\strong{Splitting work across nodes.} Select rows of \code{pairs} in the
calling script. Use the same index for \code{group}, keeping every row of
each selected group. Supply all cells and the full cell vectors on each node.

\strong{Saving results.} The function returns results in memory. Save the
result and export diagnostics in the calling script. For concurrent jobs,
write separate files and merge by group ID in one process. If all jobs
update the same files, protect the entire read, merge and write operation
with one lock supported by the shared filesystem.

\strong{Matching and model.}
Pairs are matched to the row names of \code{counts}. A missing ligand or
receptor skips that pair. All matched pairs are retained, even if a gene
has only zero counts. Empty groups are skipped. If no pairs match, fitting
stops before Stan starts. Each size factor is the supplied library size
divided by the median across all cells.

Each fit counts each gene once. A gene may occur in different roles across
fits but must have one role within each fit. Stan integrates the local
activity over its Gamma distribution. After fitting, the algorithm recovers
each cell's gene activity conditional on its observed count and the
corresponding global draw. All pairs sharing that gene within a fit use
the same recovered state for that cell and draw. Separate fits estimate
their parameters independently.

For gene \eqn{g} in a cell of type \eqn{t} and batch \eqn{h}, the Gamma
prior uses the shape-rate convention. Its mean is \eqn{\lambda_{t,g}}.
\deqn{Z_{cg} \mid \lambda_{t,g} \sim
  \mathrm{Gamma}(\kappa, \kappa/\lambda_{t,g}).}
\deqn{\log \mu_{cg} = \log \ell_c + \delta_{hg} + \alpha_g + \log Z_{cg}.}
The observation has an NB2 distribution with mean \eqn{\mu_{cg}} and
gene-specific precision \eqn{\phi_g}. The first batch effect is zero.
For integration Stan uses the change of variable
\eqn{u_{cg}=Z_{cg}/\lambda_{t,g}}, whose conditional prior has unit mean.

Within each fit, all distinct genes inform a shared mean log precision
\eqn{\mu_\phi}. The priors are
\deqn{\mu_\phi \sim \mathcal{N}(\log 8, 0.3^2), \qquad
      \log\phi_g \mid \mu_\phi \sim \mathcal{N}(\mu_\phi, 0.65^2).}
The conditional variance is fixed. In \code{parameter_summary},
\code{mu_phi} is the shared mean and \code{log_phi[g]} is the log
precision of gene \code{metadata$genes[g]}.

With \eqn{K} observed cell types the log means are
\eqn{\log \lambda_{t,g}=\tau_g(T\xi_g)_t}. The fixed matrix \eqn{T} has
\eqn{K-1} orthonormal columns orthogonal to the constant vector, so each
gene's geometric mean across types is one. A shared scale controls
the prior scales of all genes in the fit. With one type its mean is
fixed at one and there are no type contrasts.

With \eqn{G} distinct genes and \eqn{H} observed batches, the model has
\eqn{2+G(K+2)+(H-1)(G+1)} free parameters. The final term counts the
batch parameters and is independent of the number of cell types. The parameter summary
also includes transformed quantities such as \code{log_lambda}.

If both shape and conditional NB2 precision were free, exchanging them would
leave the marginal count distribution unchanged. Fixing the shape specifies
how much variation the model attributes to the latent activity. The conditional
prior coefficient of variation is \eqn{1/\sqrt{\kappa}}. Check sensitivity
to this assumption before interpreting individual cell scores.

Each molecular pair \eqn{p=(m,n)} gives \eqn{K^2} directed communication
potentials. Each draw uses the fitted ligand mean in sender type \eqn{i}
and the fitted receptor mean in receiver type \eqn{j} to compute
\eqn{\Theta_{ij,p}=\lambda_{i,m}\lambda_{j,n}}. These relative potentials
do not measure absolute molecular flux.
}
\value{
A list with two elements, \code{activity} and \code{diagnostics}, even for
a single fit. The function returns summaries and omits raw counts and
posterior draws.

\strong{Activity.} The named list \code{activity} has one entry per fit.
With \code{group = NULL}, each matched pair gives one entry in input order.
Custom character row names of \code{pairs} supply the fit names. For
automatic row numbers the names come from the two genes, for example
\code{L1 -> R1}. With \code{group} supplied, retained groups are named by ID
in order of first appearance in \code{pairs}. Character IDs such as
\code{"007"} and \code{"7"} stay distinct.

Each entry contains the following tables and metadata.
\describe{
  \item{\code{lambda}}{Fitted Gamma means for each gene and type on the
  natural scale.}
  \item{\code{theta}}{Cell-type communication potential for each molecular
  pair and each ordered combination of observed sender and receiver types.}
  \item{\code{type_means}}{Reference-weighted mean communication potential
  for a sender or receiver type and molecular pair, averaging over all
  opposite types.}
  \item{\code{cell_state}}{Relative activity \eqn{u} for each cell
  and unique gene.}
  \item{\code{gene_activity}}{Cell activity \eqn{Z_{cg}=\lambda_{t,g}u_{cg}},
  calculated in each draw before summarisation.}
  \item{\code{cell_endpoints}}{Single-cell sender and receiver potentials
  for each molecular pair, averaged over opposite cell types with the
  reference weights.}
  \item{\code{cell_directions}}{For each molecular pair, outgoing potentials
  from each cell to every receiver type and incoming potentials from every
  sender type to each cell.}
  \item{\code{parameter_summary}}{Posterior summaries for model parameters
  and transformed quantities. Sampler internals are omitted.}
  \item{\code{metadata}}{The vectors \code{genes}, \code{type_levels} and
  \code{batch_levels} map model indices to names. Other entries record
  \code{method}, \code{seed}, \code{kappa} and \code{reference_depth}.}
}
The seven activity tables report \code{mean}, \code{median}, \code{q025}
and \code{q975}. The last two columns give the equal-tail 95 percent
credible interval, based on the variational approximation for ADVI.

\strong{Diagnostics.} The data frame \code{diagnostics} contains one row
per fit. Its row names and \code{group} column match the names of
\code{activity} in the same order. The columns \code{pairs} and
\code{n_cells} describe the matched pairs and the number of cells.
\itemize{
  \item For ADVI, \code{advi_iter} and \code{advi_draws} record the
  configured iteration limit and draw count. \code{elbo_converged} and
  \code{iterations} describe optimisation. Where available,
  \code{importance_ess} and \code{max_weight} summarise the concentration
  of importance weights. A low effective sample size relative to
  \code{advi_draws} or a large maximum normalised weight suggests checking
  the approximation. The summaries use unweighted draws.
  \item For MCMC, \code{chains}, \code{iter_warmup} and \code{iter_sampling}
  record the sampling settings. \code{max_rhat}, \code{min_ess_bulk} and
  \code{min_ess_tail} summarise free parameters. Columns ending in
  \code{_parameter} name the parameters at those extremes.
  \code{n_incomplete} counts free parameters with missing diagnostics.
  With a single chain, R-hat is \code{NA}. The columns \code{num_divergent}
  and \code{num_max_treedepth} are totals across chains. \code{min_ebfmi}
  is the minimum chain E-BFMI.
}
}
\examples{
# Synthetic counts and cell annotations
pairs <- data.frame(sendor = c("L1", "L1"), receptor = c("R1", "R2"))
counts <- matrix(c(2L, 0L, 8L, 0L, 3L, 7L, 1L, 1L, 8L, 0L, 2L, 8L),
                 nrow = 3L, dimnames = list(c("L1", "R1", "R2"),
                                            paste0("cell", 1:4)))
libsize <- c(100L, 200L, 250L, 175L)
celltype <- c("A", "B", "A", "B")
\dontrun{
fits <- fit_communication(pairs, counts, libsize, celltype)
names(fits$activity)  # "L1 -> R1" "L1 -> R2"
fit <- fits$activity[["L1 -> R1"]]
fits$diagnostics["L1 -> R1", ]
head(fit$lambda)
head(fit$theta)
head(fit$cell_endpoints)
head(fit$parameter_summary)

group <- c(1L, 1L)
batch <- c("X", "X", "Y", "Y")
by_group <- fit_communication(pairs, counts, libsize, celltype,
                              batch = batch, group = group, cores = 1L)
by_group$activity[["1"]]$theta

fit_mcmc <- fit_communication(
  pairs, counts, libsize, celltype, batch = batch, group = group,
  method = "mcmc", chains = 4L, cores = 4L,
  iter_warmup = 1000L, iter_sampling = 500L
)
fit_mcmc$diagnostics["1", ]
stem <- file.path(tempdir(), "activity")
saveRDS(fit_mcmc$activity, paste0(stem, ".rds"))
write.csv(fit_mcmc$diagnostics, paste0(stem, "_diagnostics.csv"),
          row.names = TRUE)
}
}
\seealso{\link{scLRcomm-class}, \link{posterior_communication}}
