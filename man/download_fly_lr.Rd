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
Downloads the pinned FlyPhoneDB2 ligand-receptor table for the fruit fly,
checks its checksum, and matches each directed pair to the group in
\code{\link{fly_lr_pairs}}. The snapshot includes the source's high-,
moderate- and low-confidence records.
}
\value{
A base R data frame with three character columns, \code{ligand},
\code{receptor}, and \code{group}. It contains the 1,754 distinct directed
pairs with two different gene symbols, each in first-occurrence order
with its assigned fitting group.
}
\details{
The same annotated table is available offline as \code{scLRcomm::fly_lr_pairs}.
See \code{\link{fly_lr_pairs}} for group definitions and a fitting example.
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
