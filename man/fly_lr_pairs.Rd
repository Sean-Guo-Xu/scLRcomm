\name{fly_lr_pairs}
\alias{fly_lr_pairs}
\docType{data}
\title{Grouped Drosophila melanogaster ligand-receptor pairs}
\description{
An offline copy of the directed gene pairs from the FlyPhoneDB2 Version 2
All snapshot, with scLRcomm fitting groups. Pairs include experimentally
annotated and predicted interactions at different confidence levels.
}
\usage{fly_lr_pairs}
\format{
A data frame with 1,798 rows in source order and three character columns.
\describe{
  \item{ligand}{Ligand gene symbol recorded by FlyPhoneDB2.}
  \item{receptor}{Receptor gene symbol recorded by FlyPhoneDB2.}
  \item{group}{Fitting group for this version of the table. The 44 self-pairs
  have value \code{NA} because a gene must have one role per fit.}
}
}
\details{
The 1,754 non-self pairs form 358 initial groups. Receptors with identical
sets of candidate ligands belong to the same initial group. An initial group
gets a \code{family_} label when all its receptors belong to the same
documented receptor family. Otherwise, a \code{pathway_} label requires
one unambiguous named FlyPhoneDB2 pathway shared by all its receptors.
Other blocks keep their \code{set_} identifiers.

Blocks with the same annotation are pooled. When pooling would assign one
gene both molecular roles, the label is divided into \code{__part01},
\code{__part02}, and so on. This gives 289 fit-ready groups for this
snapshot. Family and pathway labels describe the receptors; interaction
evidence still varies among individual pairs. The grouping audit and sources
for each receptor family are in \code{data-raw/group_audit.tsv} and
\code{data-raw/receptor_families.tsv} in the source repository.

Filter the table to genes measured in the expression matrix before fitting.
Group assignments are fixed for the database snapshot and remain available
after filtering. \code{split(pairs, pairs$group)} omits the self-pairs.
}
\source{
FlyPhoneDB2 Version 2 All, commit
\code{49649b64a8351ecdf4ec0aa3947eb078927619cc}, file \code{data/V2A.rda}.
\doi{10.1016/j.csbj.2025.06.032}
}
\examples{
pairs <- scLRcomm::fly_lr_pairs
head(pairs)
\dontrun{
pairs <- subset(pairs, ligand %in% rownames(counts) & receptor %in% rownames(counts))
groups <- split(pairs, pairs$group)
fit <- fit_communication(groups[[1L]], counts, cell_info)
}
}
\seealso{\code{\link{download_fly_lr}}, \code{\link{fit_communication}}}
\keyword{datasets}
