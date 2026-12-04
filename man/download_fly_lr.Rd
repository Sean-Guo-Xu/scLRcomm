\name{download_fly_lr}
\alias{download_fly_lr}
\title{Download Drosophila melanogaster ligand-receptor pairs}
\usage{
download_fly_lr(url = paste0(
  "https://raw.githubusercontent.com/FullStackGoogler/FlyPhoneDB2/",
  "49649b64a8351ecdf4ec0aa3947eb078927619cc/data/V2A.rda"))
}
\arguments{
\item{url}{URL of the pinned FlyPhoneDB2 Version 2 All archive. A mirror or
a \code{file://} URL for an identical local copy may also be used.}
}
\description{
Downloads the full FlyPhoneDB2 ligand-receptor table for the fruit fly.
The snapshot includes the source's high-, moderate- and low-confidence records.
}
\value{
A base R data frame with two character columns, \code{ligand} and
\code{receptor}, containing gene symbols. Incomplete pairs and repeated
directed pairs are removed, retaining the first occurrence in source order.
Capitalisation, punctuation, self-pairs and genes with more than one role
are preserved.
}
\details{
For \code{\link{fit_communication}}, select pairs present in the expression
matrix and with a single role for each gene in the selected group.
}
\references{
\doi{10.1016/j.csbj.2025.06.032}
}
\examples{
\dontrun{
pairs <- download_fly_lr()
head(pairs)
}
}
