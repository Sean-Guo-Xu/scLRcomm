\name{scLRcomm-class}
\alias{scLRcomm-class}
\alias{print.scLRcomm}
\title{Ligand-receptor communication data and model fit}
\description{
An S3 list containing the indexed inputs for a joint ligand-receptor model.
Printing the object reports the numbers of cells, types, batches, genes,
molecular pairs, connected components and directed cell-type combinations.
}
\details{
The internal constructor \code{prepare_data(pairs, counts, cell_info)}
accepts a table with \code{ligand} and \code{receptor} columns and a dense or
sparse gene-by-cell matrix of raw UMI counts. Gene names and cell IDs must be
unique. Each gene may occur in several pairs in the same molecular role.
Cell metadata row names must match the matrix cell IDs. The required column is
\code{cell_type}. Optional \code{batch} labels default to one common batch.

For a full RNA count matrix the library size is the column sum across all
genes. For a filtered matrix, supply whole-RNA UMI totals in
\code{cell_info$library_size}. These totals are required when all input rows
are pair genes. Size factors use the median library size of the supplied cells.

Each observed cell type serves as both a sender and a receiver. The model
covers all ordered combinations, including communication within each type.
}
\value{
The \code{prep} element contains \code{y}, an integer cell-by-gene matrix with
one column per unique target gene, and the aligned \code{cells},
\code{size_factor}, \code{type} and \code{batch}. It also contains gene roles,
connected components, type and batch levels, the type contrast matrices, the
indexed molecular \code{pairs} and the derived \code{cell_pairs} table of
all ordered sender and receiver type combinations.
After fitting, \code{draws} contains retained posterior draws,
\code{parameter_summary} and \code{diagnostic_summary} contain the parameter
and chain summaries, and \code{config} records the model and sampling settings.
}
