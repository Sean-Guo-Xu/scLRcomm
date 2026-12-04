\name{stan_fit}
\alias{stan_fit}
\title{Fit the joint Stan model to a prepared scLRcomm object}
\usage{
stan_fit(object, chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
         iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
         refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L)
}
\arguments{
\item{object}{An object returned by the internal data preparation function.}
\item{chains}{Number of independent chains.}
\item{parallel_chains}{Maximum number of chains to run concurrently.}
\item{threads_per_chain}{Number of threads available to each chain.}
\item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain. Zero
warmup disables adaptation.}
\item{seed}{Random seed for CmdStan.}
\item{refresh}{Interval between console updates in iterations. Zero suppresses iteration updates.}
\item{adapt_delta}{Target acceptance probability during adaptation.}
\item{max_treedepth}{Maximum NUTS tree depth.}
}
\description{
This internal fitting stage uses CmdStanR and a configured CmdStan toolchain.
It fits all unique target genes and all observed cell types with the package's
gene and hierarchy priors and 48 quadrature nodes per integration interval.
The executable is built in CmdStanR's writable Stan-file directory.
}
\value{
The updated \code{scLRcomm} object. Its \code{draws} matrix stacks the retained
draws chain by chain. \code{parameter_summary} is computed before flattening
the chains and includes R-hat and effective sample sizes. \code{diagnostic_summary}
has one row per chain with divergences, maximum tree-depth hits and E-BFMI.
\code{config} records sampling settings, priors, CmdStan version and the Stan
source checksum. The returned object is self-contained for saving with \code{saveRDS}.
}
\seealso{\link{scLRcomm-class}}
\keyword{internal}
