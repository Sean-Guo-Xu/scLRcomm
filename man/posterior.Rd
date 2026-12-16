\name{posterior_communication}
\alias{posterior_communication}
\title{Recover communication potentials from a fitted model}
\description{
Summarises matched global and conditional single-cell draws from the joint
ligand-receptor fit. This internal stage runs before
\code{\link{fit_communication}} returns activity summaries and diagnostics.
}
\usage{
posterior_communication(object, n_draws = NULL, seed = 20261126L)
}
\arguments{
  \item{object}{A fitted \code{scLRcomm} object with retained global draws.}
  \item{n_draws}{Number of retained draws used for posterior summaries.
  The default \code{NULL} uses every retained draw.}
  \item{seed}{Random seed for recovery.}
}
\details{
The same recovery procedure applies to draws from the ADVI approximation
and draws from MCMC chains. Under ADVI, reported intervals reflect the
variational approximation and may underestimate uncertainty.
Each global draw supplies fitted Gamma means \eqn{\lambda_{t,g}}.
For a pair \eqn{p=(m,n)} with ligand \eqn{m} and receptor \eqn{n}, the
directed potential from type \eqn{i} to type \eqn{j} is
\deqn{\Theta_{ij,p} = \lambda_{i,m} \lambda_{j,n}.}
The table \code{lambda} reports the fitted means for individual genes.
The table \code{type_means} reports pair-specific averages. The sender
score is the row average of \eqn{\Theta} using
the receiver reference weights. The receiver score is the
column average using the sender reference weights. Both averages use all
observed partner types, including the cell's own type.

At each retained global draw, a cell's gene state \eqn{u} is sampled
conditional on its observed count, size factor, batch effect and fitted
gene parameters under the Gamma prior and negative-binomial likelihood.
The table \code{cell_state} reports this unit-prior-mean state.
The table \code{gene_activity} reports \eqn{Z_{cg}=\lambda_{t,g}u_{cg}}.
For new fits, the expression mean is the product of the size factor,
batch multiplier, gene baseline and \eqn{Z_{cg}}. Recovery uses the
fixed shape recorded in \code{config$kappa}.
The outgoing score from cell \eqn{a} to type \eqn{j} is
\eqn{Z_{am} \lambda_{j,n}}. The incoming score from type \eqn{i} to cell
\eqn{b} is \eqn{\lambda_{i,m} Z_{bn}}. Cell endpoints average these scores over
partner types using the reference weights. Products are formed within
each draw and then summarised across draws. Shared genes use identical
recovered cell states across all their pairs in a fit.

Older fits retain their original observation and scoring rules. In
particular, version 0.0.17 used sample averages across the recovered cells.
Refit from counts to estimate the type-specific Gamma means.
}
\value{
The internal fitted object with posterior summary tables, draw indices
and recovery seed attached in \code{communication}. Public results expose
the activity tables under \code{result$activity[[id]]} and omit the draws
and draw indices. See \code{\link{fit_communication}} for the table descriptions.
}
\seealso{\link{fit_communication}, \link{stan_fit}}
\keyword{internal}
