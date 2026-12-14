\name{stan_fit}
\alias{stan_fit}
\title{Fit the joint Stan model to a prepared scLRcomm object}
\usage{
stan_fit(object, chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
         iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
         refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
         kappa = 4)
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
\item{kappa}{Fixed positive shape of the Gamma cell activity distribution.}
}
\description{
This internal fitting stage uses CmdStanR and a configured CmdStan toolchain.
It fits each unique target gene once, using gene-level priors and 48
quadrature nodes per integration interval. The log Gamma means use an
orthonormal basis of centred type contrasts. The group scale \eqn{s_\tau}
has a half-normal prior of scale one. The independent standard half-normal
scales \eqn{\tau_{\mathrm{std},g}} give
\eqn{\tau_g=s_\tau\tau_{\mathrm{std},g}}. The contrast coefficients
\eqn{\xi_g} have independent standard normal priors. The resulting
\eqn{\log\lambda_{t,g}} values are stored as \code{log_lambda[t,g]}.
The gene log intercept has a normal prior with mean \eqn{\log(0.15)} and
standard deviation 1.5. Each log precision has a normal prior with mean
\eqn{\log(8)} and standard deviation 0.65. Each gene retains its own
precision. Non-reference batch effects have independent normal priors
with mean zero and standard deviation 0.5. The quadrature weights are
computed once per chain for the
fixed shape stored in \code{config$kappa}.
The executable is built in CmdStanR's writable Stan-file directory.
}
\value{
The updated \code{scLRcomm} object. Its \code{draws} matrix stacks the retained
draws chain by chain. \code{parameter_summary} is computed before flattening
the chains and includes R-hat and effective sample sizes. \code{diagnostic_summary}
has one row per chain with divergences, maximum tree-depth hits and E-BFMI.
\code{config} records sampling settings, priors, CmdStan version and the Stan
source checksum. Its \code{parameter_counts} vector reports the free parameter
counts for \code{s_tau}, \code{tau_std}, \code{xi}, \code{alpha},
\code{log_phi} and \code{delta_free}. Their sum, \code{n_parameters}, excludes
the transformed quantities \code{tau}, \code{log_lambda}, \code{delta} and the log
posterior density. The returned object is self-contained for saving with \code{saveRDS}.
}
\seealso{\link{scLRcomm-class}}
\keyword{internal}
