\name{fit_communication_batch}
\alias{fit_communication_batch}
\title{Fit groups of ligand-receptor pairs on local CPU cores}
\description{
Runs \code{\link{fit_communication}} separately for each group in a pair
table. Each available worker takes the next group and runs the fit and
single-cell activity recovery before taking another group.
}
\usage{
fit_communication_batch(pairs = scLRcomm::fly_lr_pairs, counts, cell_info,
                        chains = 4L, parallel_chains = 1L, threads_per_chain = 1L,
                        iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
                        refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
                        posterior_draws = NULL, cores = 2L, output = NULL)
}
\arguments{
  \item{pairs}{Data frame with columns \code{ligand}, \code{receptor}, and
  optionally \code{group}. The default \code{\link{fly_lr_pairs}} covers 289
  groups of Drosophila pairs. Supply a subset or a custom table to select the
  pairs to fit. A table with only the two gene columns forms one group named
  \code{group_1}. Each directed pair must be unique. A gene may appear in
  multiple pairs in a group provided it has the same molecular role.}
  \item{counts}{Dense or sparse matrix of raw whole UMI counts, with unique
  gene names in rows and unique cell IDs in columns. Every ligand and receptor
  in the supplied table must occur in the matrix.}
  \item{cell_info}{Data frame with the count matrix's cell IDs as row names
  and a \code{cell_type} column. Optional \code{batch} labels default to a
  single batch. For a gene-filtered matrix, supply whole-RNA UMI totals in
  \code{library_size}. For a full RNA matrix, column sums provide the default.}
  \item{chains}{Number of MCMC chains to run per group.}
  \item{parallel_chains}{Maximum number of chains to run concurrently per
  group. The default runs all chains successively on the group's worker.}
  \item{threads_per_chain}{Number of CPU threads available to each chain.}
  \item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain.}
  \item{seed}{Base seed for the fits and single-cell recovery. Group seeds
  are determined by the order in which groups first appear in \code{pairs},
  independently of which worker receives each group.}
  \item{refresh}{How often CmdStan prints sampling progress. Zero suppresses
  iteration updates.}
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
}
\details{
With \code{cores = 32L} and the default single concurrent chain and thread
per group, up to 32 groups run at once. A worker starts another group as
soon as it finishes. Increasing within-group parallelism reduces the number
of concurrent groups that fit in the same CPU budget. For example, four
concurrent chains with two threads each allow up to four groups on 32 cores.

Input checks follow \code{\link{fit_communication}}. Missing genes in the
requested pairs cause an error. To fit only measured pairs, select the rows
explicitly before calling the function (see the example). Full results hold
all groups' global draws and cell-level summaries in memory.

After an interruption, \code{names(readRDS(output))} gives the groups already
saved. To continue manually, exclude those groups from the original pair table,
run the remainder with a different output path, and combine the two lists.
Each update serializes the accumulated results, so writes grow with the run.
}
\value{
A list named by group, in order of first appearance in \code{pairs}. Each
element is a complete \code{\link{scLRcomm-class}} object as returned by
\code{\link{fit_communication}}. For a group named \code{g},
\code{result[["g"]]$communication$theta} contains type-to-type potentials and
\code{result[["g"]]$communication$cell_endpoints} contains per-cell sender
and receiver activities.
}
\examples{
\dontrun{
# counts and cell_info are the same inputs used for a single fit.
pairs <- scLRcomm::fly_lr_pairs
measured <- pairs$ligand %in% rownames(counts) &
            pairs$receptor %in% rownames(counts)
result <- fit_communication_batch(pairs[measured, ], counts, cell_info,
                                  cores = 32L, output = "fly_activity.rds")
names(result)
head(result[[1L]]$communication$cell_endpoints)
}
}
\seealso{\code{\link{fit_communication}}, \code{\link{fly_lr_pairs}}}
