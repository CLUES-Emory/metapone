\name{metapone-package}
\alias{metapone-package}
\docType{package}
\title{
\packageTitle{metapone}
}
\description{
\packageDescription{metapone}
The package contains two types of statistical testing that considers matching uncertainty - (1) a permutation test that is based on the hypergeometric test and (2) a GSEA type test with weighted features/metabolites.

%The package conducts a permutation test that is based on the hypergeometric test for metabolic pathway analysis. 
}
\details{
%The package conducts a weighted hypergeometric test using permutations on metabolomics data. The weights are assigned based on how many metabolites each data feature can match to. 
The package conducts (1) a weighted hypergeometric test using permutations on metabolomics data. The weights are assigned based on how many metabolites each data feature can match to, (2) a GSEA type test based on an estimation of importance of metabolites/features. The importance is evluated by the size of matching for each metabolite/feature and the p-value of features.

The user can tune a parameter to change the penalty for multiple-matched features and choose the type of pathway testing. 

Pathway tables: \code{\link{pa}} (SMPDB + mummichog, 372 pathways), \code{\link{pa_human}} (\code{pa} with a flag for 74
pathways that are not human) and \code{\link{pa_humangem}} (Human-GEM 2.2.0 subsystems, 110 pathways). See
\code{\link{metapone}} (section Details) for how the test works.

Scripts in \code{system.file("scripts", package = "metapone")}: \code{run_metapone_pathway_tables.R} runs the example
data with each pathway table and summarises the results; \code{build_pa_humangem.R} rebuilds \code{pa_humangem} from
a Human-GEM release.
}
\author{
Tianwei Yu (\email{yutianwei@cuhk.edu.cn})
}
\keyword{ package }
