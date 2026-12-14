\name{scLRcomm-class}
\alias{scLRcomm-class}
\alias{print.scLRcomm}
\title{Ligand-receptor communication data and model fit}
\description{
An S3 list containing the indexed inputs for a joint ligand-receptor model.
Printing the object reports the numbers of cells, types, batches, genes,
molecular pairs, connected components and directed cell-type combinations.
For new fitted objects it also reports the number of free parameters,
the fixed Gamma shape, the number of posterior draws and the chain count.
}
\details{
The internal constructor \code{prepare_data(pairs, counts, cell_info)}
accepts a table with \code{ligand} and \code{receptor} columns and a dense or
sparse gene-by-cell matrix of raw UMI counts. Gene names and cell IDs must be
unique. Each gene may occur in several pairs in the same molecular role.
Cell metadata row names must match the matrix cell IDs. Supply \code{cell_type}
and the whole-RNA UMI totals in \code{libsize} or \code{library_size}.
Optional \code{batch} labels default to one common batch.

Library sizes must be measured before gene filtering. Size factors use the
median library size of the supplied cells. Fitting retains pairs with both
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
all ordered sender and receiver type combinations.
After fitting, \code{draws} contains retained posterior draws,
\code{parameter_summary} and \code{diagnostic_summary} contain the parameter
and chain summaries, and \code{config} records the model and sampling settings.
The fields \code{config$n_parameters} and \code{config$parameter_counts}
give the total sampling dimension and its breakdown by parameter block.
}
