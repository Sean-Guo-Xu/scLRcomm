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
                  chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                  iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                  refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                  posterior_draws = NULL, kappa = 4, method = "advi",
                  advi_iter = 10000L, advi_draws = 2000L)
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
  \item{chains}{Number of MCMC chains.}
  \item{parallel_chains}{Maximum number of chains to run concurrently.}
  \item{threads_per_chain}{Threads available to the ADVI fit or to each MCMC
  chain during likelihood evaluation. Four concurrent MCMC chains with eight
  threads per chain can use up to 32 CPU threads.}
  \item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain.
  Zero warmup disables adaptation.}
  \item{seed}{Random seed for the Stan fit and single-cell recovery.}
  \item{refresh}{How often CmdStan reports iterations in the console. Zero
  suppresses iteration updates.}
  \item{adapt_delta}{Target acceptance probability during adaptation.}
  \item{max_treedepth}{Maximum NUTS tree depth.}
  \item{posterior_draws}{Number of retained global draws to use in the
  communication summaries. The default \code{NULL} uses all retained draws.
  The fit always keeps the complete matrix of global draws.}
  \item{kappa}{Fixed positive Gamma shape for every gene and cell type.
  The default of 4 gives a within-type prior coefficient of variation of 0.5.
  A larger value shrinks cell activities more tightly toward their type mean.
  The NB2 precision is estimated separately for each gene.}
  \item{method}{Inference method, either \code{"advi"} for mean-field
  variational inference (default) or \code{"mcmc"} for NUTS sampling.
  Method names are case insensitive.}
  \item{advi_iter}{Maximum number of ADVI optimisation iterations.}
  \item{advi_draws}{Number of global draws to retain from the fitted ADVI
  approximation.}
}
\details{
Each supplied cell vector (\code{libsize}, \code{celltype} or \code{batch})
must have length \code{ncol(counts)}. Unnamed vectors follow column order.
Each named cell vector must contain every cell ID exactly once and is
reordered independently to match \code{colnames(counts)}.

Each fit uses all supplied cells. The \code{batch} vector adjusts for
technical effects within a fit. Use \code{group = rep("all", nrow(pairs))}
for a joint fit of all matched pairs. The function processes fits
sequentially. Use \code{\link{fit_communication_batch}} to run independent
fits in parallel and optionally save each result as it finishes.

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

With \eqn{K} observed cell types the log means are
\eqn{\log \lambda_{t,g}=\tau_g(T\xi_g)_t}. The fixed matrix \eqn{T} has
\eqn{K-1} orthonormal columns orthogonal to the constant vector, so each
gene's geometric mean across types is one. A shared scale controls
the prior scales of all genes in the fit. With one type its mean is
fixed at one and there are no type contrasts.

With \eqn{G} distinct genes and \eqn{H} observed batches, the model has
\eqn{1+G(K+H+1)} free parameters. The draws also include transformed
quantities. MCMC draws additionally include the log posterior density.
Use \code{fit$config$n_parameters} for the number of free parameters
and \code{fit$config$parameter_counts} for the counts by Stan block.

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
A flat named list of \code{\link{scLRcomm-class}} objects, even for one fit.
With \code{group = NULL}, each matched pair gives one entry in input order.
Custom character row names of \code{pairs} supply the fit names. For
automatic row numbers the names come from the two genes, for example
\code{L1 -> R1}. With \code{group} supplied, retained groups are named by ID
in order of first appearance in \code{pairs}. Character IDs such as
\code{"007"} and \code{"7"} stay distinct.

Each object contains the prepared data in
\code{prep}, the retained global \code{draws} matrix, Stan
\code{parameter_summary} and \code{diagnostic_summary}, and the fitting
settings in \code{config}. The field \code{config$method} records
\code{"advi"} or \code{"mcmc"}.

For ADVI, \code{diagnostic_summary} reports \code{elbo_converged} and
\code{iterations}. Where available, \code{importance_ess} and \code{max_weight}
summarise the concentration of importance weights. A low effective sample
size relative to \code{advi_draws} or a large maximum normalised weight
suggests checking the approximation. The summaries use unweighted draws.
Only MCMC reports chain diagnostics, R-hat and chain effective sample sizes.

The \code{communication} element contains the following fields.
\describe{
  \item{\code{lambda}, \code{type_activity}}{Fitted Gamma means for each gene
  and type on the natural scale. Both fields contain the same summary.
  Version 0.0.17 reported sample averages in \code{type_activity}.}
  \item{\code{theta_method}}{The score definition, \code{product_of_lambda}.}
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
  \item{\code{draw_ids}, \code{seed}}{Indices of the global draws used for
  recovery and the random seed.}
}
The summary tables report \code{mean}, \code{median}, \code{q025} and
\code{q975}. The last two columns give the equal-tail 95 percent credible
interval, based on the variational approximation for ADVI. The fitted
object can be saved with \code{saveRDS()}.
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
names(fits)  # "L1 -> R1" "L1 -> R2"
fit <- fits[["L1 -> R1"]]
fit$diagnostic_summary
head(fit$communication$lambda)
head(fit$communication$theta)
head(fit$communication$cell_endpoints)

group <- c(1L, 1L)
by_group <- fit_communication(pairs, counts, libsize, celltype, group = group)
by_group[["1"]]$communication$theta

fit_mcmc <- fit_communication(pairs, counts, libsize, celltype, group = group,
                             method = "mcmc", chains = 4L,
                             parallel_chains = 4L, threads_per_chain = 8L)
fit_mcmc[["1"]]$diagnostic_summary
}
}
\seealso{\link{fit_communication_batch}, \link{scLRcomm-class}, \link{posterior_communication}}
