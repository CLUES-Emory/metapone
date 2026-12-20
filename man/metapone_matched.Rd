\name{metapone_matched}
\alias{metapone_matched}
\title{
metapone's weighted permutation test on a table of feature-compound matches
}
\description{
Runs the pathway test of \code{\link{metapone}} on matches made elsewhere (for example by xMSannotator through
\code{\link{annotate_pathway_features}} and \code{\link{pathway_matches}}) instead of metapone's own m/z lookup.
}
\usage{
metapone_matched(matches, pa, p.threshold = 0.05, n.permu = 200, fractional.count.power = 0.5,
                 max.match.count = 10, min.mapped = 1, tie = "unit_feature" \%in\% names(matches))
}
\arguments{
  \item{matches}{data frame with one row per feature-compound match and columns \code{feature_id}, \code{mode}
  (e.g. "C18pos"; features are identified by mode and feature_id), \code{p} (the feature's p-value) and \code{id}
  (compound ID, the same kind of ID as column 3 of \code{pa}). Positive and negative mode go in one table.}
  \item{pa}{pathway table in the format of \code{\link{pa}}: column 2 = pathway name, column 3 = compound ID.}
  \item{p.threshold}{features with \code{p <= p.threshold} are significant. An NA p counts as not significant, as in
  \code{metapone}.}
  \item{n.permu}{number of permutations.}
  \item{fractional.count.power}{power of the fractional count, as in \code{metapone}.}
  \item{max.match.count}{cap on the number of matches per feature used for the fractional count.}
  \item{tie}{if TRUE, each row uses the significance of its \code{unit_feature} (from \code{\link{pathway_matches}}:
  the representative feature of its compound in its RT cluster), so a compound's adducts and isotopes count, and are
  permuted, as one unit. Default: TRUE when \code{matches} has a \code{unit_feature} column.}
  \item{min.mapped}{pathways need at least this many distinct mapped compounds to enter lfdr and BH (1 = as
  \code{metapone}).}
}
\details{
The steps are those of \code{metapone}:
\itemize{
  \item a p-value of 0 is replaced by one tenth of the smallest non-zero p-value;
  \item each match gets weight \eqn{(1/k)^{power}}, where \eqn{k} is the number of matches of its feature (capped at
  \code{max.match.count}); a feature's weights are scaled to sum to at most 2; a compound whose weights sum to
  \eqn{w > 1} is scaled to \eqn{\sqrt{w}};
  \item pathway score = sum of the weights of significant matches to the pathway's compounds;
  \item permutation: the significance labels are shuffled among all matched features (positive and negative mode
  together) and the score recomputed; p = share of permutations with a score at least the observed one;
  \item lfdr (fdrtool) and BH over pathways with p < 1 and at least \code{min.mapped} mapped compounds.
}
Differences from \code{metapone}: features are identified by \code{mode} and \code{feature_id} instead of the product
m/z x retention time; the lists of significant and mapped metabolites hold each ID once; the result has an extra
column \code{n_mapped_ids}. Set the random seed with \code{set.seed()} before the call. Checked against
\code{metapone} on its example data: scores and mapped weights equal (difference < 1e-13), permutation p-values
Spearman 0.9996.

With \code{tie = TRUE}, every match row of a compound unit (a compound's adducts and isotopes in one RT cluster) is
significant when the unit's representative feature is, so the unit contributes all of its weight or none, and moves
as one in the permutation. Weights are unchanged. In one test dataset (C18, Confidence >= 1) an isotope feature was
significant in 87\% of pairs where its compound's main ion was, another adduct in 66\% (base rate 17\%).

The permutation treats features (or, with \code{tie}, compound units) as independent. Ion and isotope features of one compound, and correlated
metabolites, become significant together, which this permutation does not reproduce: in one test dataset
8.5-10.6\% of pathways reached p < 0.05 under shuffled sample labels with isotope rows kept,
6.8-8.4\% without them and 6.2-7.0\% with compound units tied, instead of 5\%. Treat BH values as approximate.
}
\value{
A \code{\linkS4class{metaponeResult}} object. \code{ptable()} gives the columns of \code{metapone} plus
\code{n_mapped_ids}; \code{ftable()} the significant matches per pathway.
}
\seealso{
\code{\link{metapone}}, \code{\link{pathway_matches}}, \code{\link{annotate_pathway_features}}
}
\examples{
m <- data.frame(feature_id = c("F1", "F1", "F2", "F3"), mode = "pos", p = c(0.01, 0.01, 0.5, 0.02),
                id = c("A", "B", "A", "C"))
pa_toy <- data.frame(database = "toy", pathway.name = c("P1", "P1", "P2"), ID = c("A", "C", "B"),
                     KEGG.ID = NA, category = "toy")
set.seed(1)
ptable(metapone_matched(m, pa_toy, n.permu = 100))
}
