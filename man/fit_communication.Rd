\name{fit_communication}
\alias{fit_communication}
\title{Fit a ligand-receptor model and recover communication potentials}
\description{
Fits a joint hierarchical model to raw single-cell counts with CmdStanR.
Returns posterior summaries for directed cell-type communication and the
relative ligand or receptor activity of individual cells.
}
\usage{
fit_communication(pairs, counts, cell_info,
                  chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
                  iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                  refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                  posterior_draws = NULL)
}
\arguments{
  \item{pairs}{Data frame with one row per distinct molecular pair and
  columns \code{ligand} and \code{receptor}. Each gene can be reused across
  pairs in the same molecular role.}
  \item{counts}{Dense or sparse gene-by-cell matrix of nonnegative, whole
  UMI counts. Gene names and cell IDs must be unique. All genes in
  \code{pairs} must appear in the matrix.}
  \item{cell_info}{Data frame with cell IDs as row names and a
  \code{cell_type} column. Optional \code{batch} labels default to one batch.
  For a gene-filtered matrix supply whole-RNA UMI totals in
  \code{library_size}. These totals are required when the matrix contains
  only pair genes. For a full RNA matrix, column sums provide the default.}
  \item{chains}{Number of MCMC chains.}
  \item{parallel_chains}{Maximum number of chains to run concurrently.}
  \item{threads_per_chain}{Threads available to each chain during likelihood
  evaluation. Four concurrent chains with eight threads per chain can use up
  to 32 CPU threads.}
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
}
\details{
The model counts each unique gene once, including a ligand or receptor
shared by multiple pairs. Stan integrates the local activity over its
Gamma distribution. After sampling, the algorithm recovers each cell's
gene activity conditional on its observed count and the corresponding global
draw. All pairs sharing that gene use the same recovered state for that
cell and draw.

With \eqn{K} observed cell types, the model estimates \eqn{K^2} directed
communication potentials per molecular pair, including one within each
type. A single cell has an outgoing score to each receiver type and an
incoming score from each sender type. These scores quantify communication
potential from expression.
}
\value{
An object of class \code{\link{scLRcomm-class}} with the prepared data in
\code{prep}, the retained global \code{draws} matrix, Stan
\code{parameter_summary} and \code{diagnostic_summary}, and the fitting
settings in \code{config}. The \code{communication} element contains:
\describe{
  \item{\code{type_effects}}{Gene-specific log-scale sender or receiver
  effects by cell type.}
  \item{\code{theta}}{Cell-type communication potential for each molecular
  pair and each ordered combination of observed sender and receiver types.}
  \item{\code{type_means}}{Reference-weighted mean communication potential
  for a sender or receiver type and molecular pair, averaging over all
  opposite types.}
  \item{\code{cell_state}}{Relative gene activity \eqn{u} for each cell and
  unique gene.}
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
interval. The fitted object can be saved with \code{saveRDS()}.
}
\examples{
# Synthetic counts and cell annotations
pairs <- data.frame(ligand = "L1", receptor = "R1")
counts <- matrix(c(2L, 0L, 8L, 0L, 3L, 7L, 1L, 1L, 8L, 0L, 2L, 8L),
                 nrow = 3L, dimnames = list(c("L1", "R1", "other"),
                                            paste0("cell", 1:4)))
cell_info <- data.frame(cell_type = c("A", "B", "A", "B"),
                        row.names = colnames(counts))
\dontrun{
fit <- fit_communication(pairs, counts, cell_info,
                         chains = 4L, parallel_chains = 4L, threads_per_chain = 8L)
fit$diagnostic_summary
head(fit$communication$theta)
head(fit$communication$cell_endpoints)
}
}
\seealso{\link{scLRcomm-class}, \link{posterior_communication}}
