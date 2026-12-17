\name{pa}
\alias{pa}
\docType{data}
\title{
Pathway-metabolite match file.
}
\description{
Maps pathways to metabolites (HMDB IDs). Pathways from SMPDB and mummichog, combined, with highly overlapping
pathways removed. 372 pathways, 2655 HMDB IDs, 5 to 207 metabolites per pathway (median 18).
}
\usage{data("pa")}
\format{
  A data frame with 9579 observations on the following 5 variables.
  \describe{
    \item{\code{database}}{a character vector}
    \item{\code{pathway.name}}{a character vector}
    \item{\code{HMDB.ID}}{a character vector}
    \item{\code{KEGG.ID}}{a character vector}
    \item{\code{category}}{a character vector}
  }
}
\source{
\href{https://smpdb.ca/}{Small Molecule Pathway Database}

\href{https://shuzhao-li.github.io/mummichog.org/software.html}{Mummichog}
}
\seealso{
\code{\link{pa_human}} (same table with a flag for pathways that are not human), \code{\link{pa_humangem}}
(Human-GEM subsystems), \code{\link{hmdbCompMZ.metapone}}
}
\examples{
data(pa)
}
\keyword{datasets}
