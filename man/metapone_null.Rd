\name{metapone_null}
\alias{metapone_null}
\title{
Pathway test on a match table with a random-split null distribution
}
\description{
Tests pathways from a final list of feature p-values, with metapone's weights, and takes the null distribution of each
pathway's statistic from the intensity table the feature-level analysis was run on. No sample labels, covariates or
model are needed. Results are raw p-values and a ranking; no multiple-testing correction is applied.
}
\usage{
metapone_null(matches, pa, intensity, batch = NULL, p.threshold = 0.05, n.null = 10000, min.mapped = 5,
              fractional.count.power = 1, max.match.count = 10, seed = NULL)
}
\arguments{
  \item{matches}{data frame with one row per feature-compound match and columns \code{feature_id}, \code{mode},
  \code{p} (the feature's p-value from your analysis) and \code{id} (compound ID, the same kind of ID as column 3 of
  \code{pa}), for example from \code{\link{pathway_matches}}. Positive and negative mode go in one table.}
  \item{pa}{pathway table in the format of \code{\link{pa}}: column 2 = pathway name, column 3 = compound ID.}
  \item{intensity}{the log intensity table of the feature-level analysis (the same samples and the same processing:
  transformation, batch correction, imputation), features in rows and samples in columns, without missing values.
  Either one numeric matrix with row names \code{"<mode> <feature_id>"}, or a list of matrices named by mode with
  row names = \code{feature_id} and the same samples in the same column order. Only matched features are used.
  Leave out samples that were not in the analysis (blanks, quality-control samples).}
  \item{batch}{batch of each sample (column of \code{intensity}), or NULL for one batch. Every batch needs at least
  4 samples.}
  \item{p.threshold}{features with \code{p <= p.threshold} are significant; the same cutoff is used in the random
  splits. An NA p counts as not significant.}
  \item{n.null}{number of random splits. The smallest possible p-value is \code{1 / (n.null + 1)}.}
  \item{min.mapped}{pathways with fewer distinct mapped compounds are left out of the result.}
  \item{fractional.count.power, max.match.count}{as in \code{\link{metapone_matched}}.}
  \item{seed}{random seed for the splits, or NULL to use the current state of the random number generator.}
}
\details{
\code{\link{metapone}} and \code{\link{metapone_matched}} permute significance labels among features as if features
were independent. Adducts and isotopes of one compound, and related metabolites, are correlated, so that permutation
gives too many small p-values. This function keeps the correlation:
\itemize{
  \item match weights as in \code{metapone_matched} without tying (\eqn{(1/k)^{power}}, feature total at most 2,
  compound total \eqn{w > 1} scaled to \eqn{\sqrt{w}});
  \item pathway score = sum of the weights of the matches on significant features; \eqn{\pi} = significant share of
  all matched weight; statistic \eqn{Z = (score - \pi \cdot mapped) / \sqrt{\pi (1 - \pi) \sum w^2}}, which compares
  the pathway with all matched features;
  \item null: the samples are split in half at random within each batch (\code{floor(n / 2)} of each batch in one
  group), every matched feature is tested for the split with the linear model log intensity ~ group + batch,
  features with \code{p <= p.threshold} are significant, and \eqn{Z} is recomputed. This is repeated \code{n.null}
  times;
  \item p-value = (1 + number of splits with \eqn{Z} at least the observed \eqn{Z}) / (\code{n.null} + 1).
}
The random splits carry no real group difference, so they show how large \eqn{Z} gets by chance in data with this
correlation between features. The split test is a plain two-group comparison with batch; the model of your own
analysis (covariates, a continuous exposure) is not reproduced.

Reading the result: use the ranking and p < 0.05 as a list of candidates. Attribute \code{info} gives the number of
pathways expected below 0.05 by chance (0.05 x pathways tested); compare it with the number found.

Measured on two test datasets with no-signal p-values (sample labels shuffled, full analysis model rerun): 4.7-5.3\%
of tested pathways had p < 0.05 at \code{p.threshold} 0.01, 0.05 and 0.1 (5\% expected), against 7.6-10.3\% for the
permutation of \code{metapone_matched} without tying. In the one test dataset with a covariate-adjusted analysis the
pathway p-values agreed with those from rerunning that analysis on shuffled labels (rank correlation 0.998, same top
ten). Limits: checked on reversed-phase data of two datasets; the defaults (\code{min.mapped} 5, power 1) were chosen
by spike-in on one of them.

If no intensity table is available, \code{metapone_matched(tie = TRUE)} is the closest alternative. Its p-values are
too small at \code{p.threshold = 0.05} (5.2-7.7\% under no signal); at \code{p.threshold = 0.01} they were 4.0-4.9\%
in the same two datasets, a cutoff that was looked at after the comparison was run.
}
\value{
A data frame with one row per pathway with at least \code{min.mapped} mapped compounds, ordered by \code{p_value}
(then \code{z}): \code{rank}, \code{pathway}, \code{p_value} (not adjusted), \code{z}, \code{n_significant_metabolites}
(the score), \code{expected} (\eqn{\pi \cdot mapped}), \code{n_mapped_metabolites} (mapped weight),
\code{n_mapped_ids}, \code{n_metabolites}, \code{significant metabolites} and \code{mapped_metabolites}. Attribute
\code{info}: settings, number of samples, batches and matched features, the significant share \eqn{\pi}, the number
of pathways tested and the number expected at p < 0.05 by chance.
}
\seealso{
\code{\link{pathway_matches}}, \code{\link{metapone_matched}}
}
\examples{
set.seed(1)
Y <- matrix(rnorm(6 * 12), 6, 12, dimnames = list(paste("pos", paste0("F", 1:6)), NULL))
m <- data.frame(feature_id = paste0("F", 1:6), mode = "pos", p = c(0.01, 0.2, 0.03, 0.6, 0.8, 0.04),
                id = c("A", "B", "C", "D", "E", "F"))
pw <- data.frame(database = "x", pathway.name = rep(c("P1", "P2"), each = 3), ID = c("A", "B", "C", "D", "E", "F"),
                 KEGG.ID = NA, category = "example")
metapone_null(m, pw, Y, batch = rep(c("b1", "b2"), each = 6), n.null = 200, min.mapped = 3, seed = 1)
}
