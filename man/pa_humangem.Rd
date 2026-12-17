\name{pa_humangem}
\alias{pa_humangem}
\docType{data}
\title{
Pathway table built from Human-GEM 2.2.0 subsystems
}
\description{
Subsystems of the human genome-scale metabolic model Human-GEM (release 2.2.0), in the same format as
\code{\link{pa}}, for use as the \code{pa} argument of \code{\link{metapone}}.
}
\usage{data("pa_humangem")}
\format{
  A data frame with 3232 observations on the following 5 variables (110 pathways, 1472 HMDB IDs).
  \describe{
    \item{\code{database}}{"HumanGEM" and a number (subsystems numbered alphabetically).}
    \item{\code{pathway.name}}{Human-GEM subsystem name.}
    \item{\code{HMDB.ID}}{HMDB ID of a metabolite in the subsystem.}
    \item{\code{KEGG.ID}}{KEGG compound ID from Human-GEM ("" when missing).}
    \item{\code{category}}{"HumanGEM_2.2.0".}
  }
}
\details{
Human-GEM is a model of generic human cell metabolism (12677 reactions in 2.2.0). Its subsystems are groups of
reactions; a metabolite belongs to a subsystem if it takes part in one of its reactions. The table was built with
\code{inst/scripts/build_pa_humangem.R}:
\itemize{
  \item removed 6 subsystems that are not pathways: Transport reactions, Exchange/demand reactions, Isolated,
  Miscellaneous, Pool reactions, Artificial reactions;
  \item removed 18 cofactors by name: H+, H2O, ATP, ADP, AMP, Pi, PPi, NAD+, NADH, NADP+, NADPH, FAD, FADH2, CoA,
  CO2, O2, H2O2, NH3;
  \item kept Drug metabolism, and all reactions with or without a gene rule; merged compartments;
  \item kept metabolites with an HMDB ID that has an m/z in \code{\link{hmdbCompMZ}};
  \item kept subsystems with at least 5 metabolites (110 of 138).
}
Pathways have 5 to 134 metabolites (median 20). Three pairs of subsystems have identical metabolite sets and give
identical results: Carnitine shuttle (cytosolic) / (mitochondrial); Protein assembly / Protein degradation; Beta
oxidation of di-unsaturated fatty acids (n-6) (mitochondrial) / (peroxisomal).

449 of the 1472 HMDB IDs are not in \code{pa}, so they are missing from \code{\link{hmdbCompMZ.metapone}}. Use the
full \code{hmdbCompMZ} limited to this table's IDs:
\code{hmdbCompMZ[hmdbCompMZ$HMDB_ID \%in\% pa_humangem$HMDB.ID, ]}.
}
\source{
\href{https://github.com/SysBioChalmers/Human-GEM}{Human-GEM} release 2.2.0, files \code{model/Human-GEM.yml} and
\code{model/metabolites.tsv}. Human-GEM is licensed under CC BY 4.0; this table is a derived work.
}
\references{
Citations as given in the Human-GEM README. Human2 (release 2.x): Luo J, Wang H, Moyer D, Guo Z, Robinson JL,
Gustafsson J, Anton M, Chen Y, Kerkhoven EJ, Nielsen J, Li F. Reconstruction of human metabolic models with large
language models. PNAS 123.15:e2516511123 (2026). \href{https://doi.org/10.1073/pnas.2516511123}{doi:10.1073/pnas.2516511123}

Human1: Robinson JL, et al. An atlas of human metabolism. Sci. Signal. 13, eaaz1482 (2020).
\href{https://doi.org/10.1126/scisignal.aaz1482}{doi:10.1126/scisignal.aaz1482}
}
\seealso{
\code{\link{pa}}, \code{\link{pa_human}}, \code{\link{metapone}}
}
\examples{
data(pa_humangem)
head(sort(table(pa_humangem$pathway.name), decreasing = TRUE))
}
\keyword{datasets}
