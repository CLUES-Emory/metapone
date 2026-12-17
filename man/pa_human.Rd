\name{pa_human}
\alias{pa_human}
\docType{data}
\title{
metapone pathway table with a flag for pathways that are not human
}
\description{
The built-in \code{\link{pa}} table (same 9579 rows and 5 columns) with an added column \code{flag}. Use
\code{pa_human[pa_human$flag == 1, ]} to leave out 74 plant, microbial, invertebrate and environmental-degradation
pathways.
}
\usage{data("pa_human")}
\format{
  A data frame with 9579 observations on the following 6 variables (372 pathways, 2655 HMDB IDs).
  \describe{
    \item{\code{database}}{metapone pathway ID, e.g. "Metapone 191".}
    \item{\code{pathway.name}}{pathway name.}
    \item{\code{HMDB.ID}}{HMDB ID of a metabolite in the pathway.}
    \item{\code{KEGG.ID}}{KEGG compound ID ("" when missing).}
    \item{\code{category}}{"combined" for all rows.}
    \item{\code{flag}}{0 or 1, constant within a pathway. 298 pathways (7888 rows, 2203 HMDB IDs) have 1; 74
    pathways (1691 rows) have 0.}
  }
}
\details{
The first five columns are identical to \code{pa}. The \code{flag} column came without documentation. The 74 pathways
with flag 0 are plant, bacterial and fungal biosynthesis pathways (flavonoid, alkaloid, antibiotic, carotenoid,
terpenoid), degradation of environmental chemicals (toluene, xylene, atrazine, dioxin, styrene, bisphenol),
bacterial signalling (quorum sensing, two-component system, phosphotransferase system) and invertebrate pathways
(phototransduction - fly, longevity regulating pathway - worm). Reading flag 1 as "relevant to human metabolism"
fits most pathways, but not all: lysine biosynthesis and methane metabolism have flag 1, chemical carcinogenesis
has flag 0.

With the flag-1 subset, limit the m/z table to its HMDB IDs, e.g.
\code{hmdbCompMZ[hmdbCompMZ$HMDB_ID \%in\% p$HMDB.ID, ]}, so that features are only matched to metabolites in the
tested pathways (as \code{\link{hmdbCompMZ.metapone}} does for \code{pa}). \code{metapone()} uses columns 2 and 3
only, so the extra \code{flag} column does not need to be removed.
}
\source{
\code{pa_human.rds} from \href{https://github.com/EMERGE-EXPOSOME/Metapone-pathway}{EMERGE-EXPOSOME/Metapone-pathway}
(commit 5c75f07, 2025-07-23), saved unchanged.
}
\seealso{
\code{\link{pa}}, \code{\link{pa_humangem}}, \code{\link{metapone}}
}
\examples{
data(pa_human)
table(unique(pa_human[, c("pathway.name", "flag")])$flag)
pa_flag1 <- pa_human[pa_human$flag == 1, ]
}
\keyword{datasets}
