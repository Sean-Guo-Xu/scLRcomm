\name{stan_fit}
\alias{stan_fit}
\title{Fit the joint Stan model to a prepared scLRcomm object}
\usage{
stan_fit(object, chains = 4L, parallel_chains = chains, threads_per_chain = 1L,
         iter_warmup = 1000L, iter_sampling = 500L, seed = 20261124L,
         refresh = 100L, adapt_delta = 0.9, max_treedepth = 12L,
         kappa = 4, method = "advi", advi_iter = 10000L, advi_draws = 2000L)
}
\arguments{
\item{object}{One prepared \code{scLRcomm} object for a single fit.}
\item{chains}{Number of independent MCMC chains.}
\item{parallel_chains}{Maximum number of chains to run concurrently.}
\item{threads_per_chain}{Number of threads available to the ADVI fit or each
MCMC chain.}
\item{iter_warmup, iter_sampling}{Warmup and retained iterations per chain. Zero
warmup disables adaptation.}
\item{seed}{Random seed for CmdStan.}
\item{refresh}{Interval between console updates in iterations. Zero suppresses iteration updates.}
\item{adapt_delta}{Target acceptance probability during adaptation.}
\item{max_treedepth}{Maximum NUTS tree depth.}
\item{kappa}{Fixed positive shape of the Gamma cell activity distribution.}
\item{method}{Either \code{"advi"} for mean-field variational inference
(default) or \code{"mcmc"} for NUTS sampling. Method names are case insensitive.}
\item{advi_iter}{Maximum number of ADVI optimisation iterations.}
\item{advi_draws}{Number of global draws retained from the ADVI approximation.}
}
\description{
This internal fitting stage uses CmdStanR and a configured CmdStan toolchain.
ADVI uses a relative objective tolerance of 0.01 and ignores MCMC controls.
Set \code{method = "mcmc"} to run NUTS with the specified chain settings.
It fits each unique target gene once, using gene-level priors and 48
quadrature nodes per integration interval. The log Gamma means use an
orthonormal basis of centred type contrasts. The group scale \eqn{s_\tau}
has a half-normal prior of scale one. The independent standard half-normal
scales \eqn{\tau_{\mathrm{std},g}} give
\eqn{\tau_g=s_\tau\tau_{\mathrm{std},g}}. The contrast coefficients
\eqn{\xi_g} have independent standard normal priors. The resulting
\eqn{\log\lambda_{t,g}} values are stored as \code{log_lambda[t,g]}.
The gene log intercept has a normal prior with mean \eqn{\log(0.15)} and
standard deviation 1.5. The quadrature weights use the fixed shape stored in
\code{config$kappa}.
The executable is built in CmdStanR's writable Stan-file directory.
}
\details{
Each fit estimates one shared mean log precision \code{mu_phi} with a
normal prior of mean \eqn{\log(8)} and standard deviation 0.3. Conditional
on this mean, the gene-specific NB2 log precisions \code{log_phi[g]}
have independent normal priors with mean \code{mu_phi} and fixed
standard deviation 0.65. The conditional variance is \eqn{0.65^2} and
the marginal prior variance is \eqn{0.3^2 + 0.65^2 = 0.5125}.

For a gene \eqn{g}, the batch multiplier in the NB2 mean is
\eqn{\exp(\delta_{h,g})} across all cell types. The first sorted batch
is the reference, with \eqn{\delta_{1,g}=0}. Each remaining batch
\eqn{h} has a mean \eqn{m_h} shared by all distinct genes within this fit.
The non-centred parameterisation is
\deqn{\delta_{h,g}=m_h+0.5 z_{h,g}.}
The shared means have independent normal priors with mean zero and standard
deviation 0.3. The \eqn{z_{h,g}} have independent standard normal priors.
Conditional on \eqn{m_h}, the prior variance of each log effect is fixed at
\eqn{0.5^2=0.25}. The marginal prior variance is \eqn{0.3^2+0.5^2=0.34}.
Separate groups fit independent hierarchies.

For \eqn{h>1}, the corresponding Stan parameters are
\code{mu_delta[h-1]} and \code{z_delta[h-1,g]}.
With \eqn{H} observed batches and \eqn{G} distinct genes, these contribute
\eqn{(H-1)(G+1)} free parameters, including zero when \eqn{H=1}.
}
\value{
The updated \code{scLRcomm} object. For ADVI, the \code{draws} matrix contains
\code{advi_draws} draws from the variational approximation.
\code{parameter_summary} reports descriptive summaries and
\code{diagnostic_summary} reports ELBO convergence and iterations, plus
importance weight diagnostics when available. For MCMC, \code{draws} stacks
the retained draws chain by chain. \code{parameter_summary} is computed before
flattening the chains and includes R-hat and effective sample sizes.
\code{diagnostic_summary} has one row per chain with divergences, maximum
tree-depth hits and E-BFMI.

\code{config} records the inference method, settings, priors, CmdStan version and the Stan
source checksum. Its \code{parameter_counts} vector reports the free parameter
counts for \code{s_tau}, \code{tau_std}, \code{xi}, \code{alpha},
\code{mu_phi}, \code{log_phi}, \code{mu_delta} and \code{z_delta}.
Their sum, \code{n_parameters}, excludes
the transformed quantities \code{tau}, \code{log_lambda}, \code{delta} and the log
posterior density. The public function \code{\link{fit_communication}} uses
this internal object for recovery and returns only summaries and metadata.
}
\seealso{\link{fit_communication}, \link{scLRcomm-class}}
\keyword{internal}
