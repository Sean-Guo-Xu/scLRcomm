\name{posterior_communication}
\alias{posterior_communication}
\title{Recover communication potentials from a fitted model}
\description{
Summarises matched global and conditional single-cell draws from the joint
ligand-receptor fit. This is the posterior stage of \code{\link{fit_communication}}.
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
For ligand \eqn{m}, receptor \eqn{n}, sender type \eqn{i} and receiver type
\eqn{j}, the directed potential is
\deqn{\Theta_{ij} = \exp(a_{i,m} + a_{j,n}).}{Theta[i,j] = exp(a[i,m] + a[j,n]).}
The sender mean \eqn{\lambda^L_i} is the row average of \eqn{\Theta} using
the receiver reference weights. The receiver mean \eqn{\lambda^R_j} is the
column average using the sender reference weights. Both averages use all
observed partner types, including the cell's own type.

At each retained global draw, a cell's gene state \eqn{u} is sampled
conditional on its observed count, size factor, batch effect and fitted
gene parameters under the Gamma prior and negative-binomial likelihood.
For a cell of type \eqn{i}, its sender endpoint is
\eqn{u_m \lambda^L_i}. For a cell of type \eqn{j}, its receiver endpoint
is \eqn{u_n \lambda^R_j}. The directed outgoing and incoming scores are
\eqn{u_m \Theta_{ij}} and \eqn{u_n \Theta_{ij}}, respectively. Products are
formed within each draw and then summarised across draws.
}
\value{
The same fitted object with the posterior summary tables, draw indices and
recovery seed attached in \code{communication}. See
\code{\link{fit_communication}} for the structure of each table.
}
\seealso{\link{fit_communication}, \link{stan_fit}}
\keyword{internal}
