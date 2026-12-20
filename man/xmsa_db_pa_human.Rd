\name{xmsa_db_pa_human}
\alias{xmsa_db_pa_human}
\alias{xmsa_db_pa_human_flag1}
\alias{xmsa_db_humangem}
\alias{pa_humangem_full}
\docType{data}
\title{
xMSannotator compound databases for the pathway tables, and Human-GEM keyed on Human-GEM metabolite IDs
}
\description{
One compound database per pathway table, each built from that table's compounds only, for
\code{\link{annotate_pathway_features}}; and \code{pa_humangem_full}, Human-GEM 2.2.0 subsystems keyed on the
Human-GEM metabolite ID so that metabolites without an HMDB ID are kept.
}
\usage{
data("xmsa_db_pa_human")
data("xmsa_db_pa_human_flag1")
data("xmsa_db_humangem")
data("pa_humangem_full")
}
\format{
\code{xmsa_db_pa_human} (2,624 compounds; \code{\link{pa_human}} / \code{\link{pa}}, 2,655 HMDB IDs),
\code{xmsa_db_pa_human_flag1} (2,173; \code{pa_human} rows with flag 1, 2,203 IDs), \code{xmsa_db_humangem}
(3,066; \code{pa_humangem_full}). Columns: \code{compound_id} (HMDB ID, or Human-GEM metabolite ID such as
\code{MAM02348}, L-carnitine), \code{name}, \code{molecular_formula} (charged compounds end in "+" or "-", as the CLUES
libraries), \code{monoisotopic_mass} (ion mass for charged compounds), \code{charge} and cross-reference columns.

\code{pa_humangem_full}: 5,537 rows, 119 subsystems with >= 5 metabolites, 3,066 metabolites (1,557 with an HMDB ID).
Columns as \code{\link{pa}} with column 3 \code{ID} = Human-GEM metabolite ID, plus \code{HMDB.ID}.
}
\details{
Built with \code{inst/scripts/build_xmsa_pathway_dbs.R}. Formula, mass and charge of an HMDB ID come from, in order:
the entry of the 11 CLUES xMSannotator libraries (v261119) with the same InChIKey first block (so charged compounds
such as choline are written as in production annotation); the HMDB 5.0 formula, with one H removed where HMDB gives a
protonated formula and metapone's \code{\link{hmdbCompMZ}} M+H row implies the neutral mass, and kept as a permanent
cation for other ion formulas with N, P or S; the KEGG ID through the KEGG library. 31 \code{pa} IDs are not in HMDB
5.0 and have no usable KEGG entry and are left out.

Human-GEM metabolites without an HMDB ID use the Human-GEM formula (given in its charge state at pH 7.3) with H
changed by the negative of the charge; positive charge on a quaternary centre in the SMILES, and metal ions, stay
charged. Checked against HMDB/library formulas for 1,564 Human-GEM metabolites that have an HMDB ID: 98.1\% the same
formula and charge. 577 Human-GEM metabolites are generic (R/X groups, proteins, tRNA, pools) and left out.

For the HMDB-keyed compounds with charge 0, [M+H]+ agrees with \code{hmdbCompMZ} within 0.01 mDa for 2,531 of 2,564;
14 differ by one H (charged vs neutral form) and 14 by a different formula in HMDB 5.0.
}
\source{
HMDB 5.0 (local metabolites XML); Human-GEM 2.2.0 (github.com/SysBioChalmers/Human-GEM); CLUES xMSannotator
libraries v261119.
}
\seealso{
\code{\link{pa_human}}, \code{\link{pa_humangem}}, \code{\link{annotate_pathway_features}}
}
\keyword{datasets}
