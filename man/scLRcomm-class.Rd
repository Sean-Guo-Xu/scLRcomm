\name{scLRcomm-class}
\alias{scLRcomm-class}
\alias{print.scLRcomm}
\title{Ligand-receptor communication data and model fit}
\description{
An internal S3 list containing the indexed inputs and intermediate
results for one ligand-receptor model. The public function
\code{\link{fit_communication}} extracts activity summaries and diagnostics
before discarding the full fit.
Printing the object reports the numbers of cells, types, batches, genes,
molecular pairs, connected components and directed cell-type combinations.
For new fitted objects it also reports the number of free parameters,
the fixed Gamma shape, the inference method, the number of retained draws
and, for MCMC, the chain count.
}
\details{
Supply a data frame with exactly two columns, \code{sendor} and
\code{receptor} in that order, and a dense or sparse gene-by-cell matrix
of raw UMI counts. Gene names and cell IDs must be unique. Each gene may
occur in several pairs in the same molecular role. Supply \code{libsize}
and \code{celltype} as separate vectors. These vectors and any optional
technical \code{batch} vector each require one value per cell. See
\code{\link{fit_communication}} for alignment by cell ID.

Each fit uses all cells. By default, pairs are fitted independently.
To fit pairs jointly, supply \code{group} as an integer-valued vector,
factor or character vector of length \code{nrow(pairs)}. Pairs whose rows
have the same ID share a fit. The same gene can appear in different fits
with independent estimates.

Library sizes must be measured before gene filtering. Size factors use the
median library size of the cells in each fit. Fitting retains pairs with both
genes in the matrix, regardless of expression level.

Each observed cell type serves as both a sender and a receiver. The model
covers all ordered combinations, including communication within each type.
}
\value{
The \code{prep} element contains \code{y}, an integer cell-by-gene matrix with
one column per unique target gene, and the aligned \code{cells},
\code{size_factor}, \code{type} and \code{batch}. It also contains gene roles,
connected components, type and batch levels, the centred orthonormal
contrast matrix \code{type_basis}, the
indexed molecular \code{pairs} and the derived \code{cell_pairs} table of
all ordered sender and receiver type combinations. The input column
\code{sendor} is stored as \code{ligand}.
After the internal fitting stage, \code{draws} contains draws from the variational approximation
or MCMC chains. The fields \code{parameter_summary} and
\code{diagnostic_summary} contain parameter summaries and method-specific
diagnostics. The \code{config} element records the model and fitting settings,
including \code{config$method} (\code{"advi"} or \code{"mcmc"}).
The fields \code{config$n_parameters} and \code{config$parameter_counts}
give the number of free model parameters and its breakdown by parameter block.
}
\seealso{\link{fit_communication}}
