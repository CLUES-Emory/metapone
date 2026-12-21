\name{annotate_pathway_features}
\alias{annotate_pathway_features}
\alias{read_step1_tables}
\alias{pathway_matches}
\alias{xmsa_pathway_db}
\title{
Annotate features with CLUES xMSannotator against one pathway database
}
\description{
Functions for running metapone on xMSannotator annotations, one pathway database at a time: the features are
annotated against the compounds of that pathway table only, and the matches are tested against that table's pathways.
}
\usage{
read_step1_tables(step1_dir, study_id, lc_mode, mapfile_dir, blank_names = c("Water", "Blank"))
annotate_pathway_features(peak_table, feature_groups, compounds, charge_type, outloc, n_workers = 1)
pathway_matches(annotation, results, mode, min.conf = 1)
xmsa_pathway_db(pa, compounds)
}
\arguments{
  \item{step1_dir}{folder holding \code{<lc_mode>/} folders of the CLUES Step 1 output (e.g. \code{.../2-Data_Extraction/C18}).}
  \item{study_id}{study ID used in the Step 1 file names.}
  \item{lc_mode}{e.g. "C18pos".}
  \item{mapfile_dir}{folder with \code{*<lc_mode>_sample_mapfile.txt}.}
  \item{blank_names}{sample types (mapfile column 4) left out of the intensity table.}
  \item{peak_table, feature_groups}{from \code{read_step1_tables}.}
  \item{compounds}{compound table: \code{compound_id}, \code{name}, \code{molecular_formula},
  \code{monoisotopic_mass}, \code{charge} (e.g. \code{\link{xmsa_db_pa_human}}).}
  \item{charge_type}{"pos" or "neg".}
  \item{outloc}{folder for xMSannotator's Stage files.}
  \item{n_workers}{xMSannotator workers.}
  \item{annotation}{Stage 4b rows returned by \code{annotate_pathway_features}.}
  \item{results}{feature-level results with columns \code{feature_id} and \code{p} for this mode.}
  \item{mode}{mode label written to the match table (e.g. "C18pos").}
  \item{min.conf}{lowest xMSannotator Confidence kept.}
  \item{pa}{pathway table (column 3 = compound ID).}
}
\details{
\code{read_step1_tables} reads what the CLUES xMSannotator MultiDB runscript reads: the unadjusted raw feature table
(\code{2-<lc_mode>_<study>_BatchCorrection/*Unadjusted*/*_Untargeted_RAW_Feature_Table_*.txt}), the Step 1 Stage 3
feature groups (\code{3-<lc_mode>_<study>_Feature_Grouping/<lc_mode>-<study>_Feature_Groups.txt}, required; only
grouped features are annotated) and the sample mapfile (blanks removed).

\code{annotate_pathway_features} calls \code{CLUES.xMSannotator::advanced_annotation()} with the settings of the
CLUES MultiDB runscript (CLUES.xMSannotator 1.9.7): adducts M+H, M+2H, M+NH4, M+Na, M+ACN+H, 2M+H, M+H-H2O (pos) or
M-H, M-H2O-H, M+Na-2H, M+Cl, M+Hac-H, 2M-H (neg), plus bare ions for charged compounds; primary ion M+H / M-H with
weight 5; mass and isotope tolerance 1.5 ppm; time tolerance 2.5 s; correlation 0.7; multi_rt_clusters TRUE;
pathway step off; no boosted compounds. The Step 1 feature groups replace xMSannotator's own clustering. It returns
the Stage 4b rows. On a C18 test dataset with the HMDB_Endogenous library it gave the same Stage 4b rows as the runscript
(6,436 pos, 6,946 neg, all columns equal).

\code{pathway_matches} keeps rows with Confidence >= \code{min.conf}, keeps isotope rows (\code{Adduct} with
\code{_[+n]}) as matches of their compound (flag column \code{isotope}), joins the feature p-values and keeps one row
per feature, compound and ion. It adds \code{clust} (xMSannotator Module_RTclust) and \code{unit_feature}: the
representative feature of the row's compound unit (compound x RT cluster) = the primary ion (M+H / M-H) row, else
the most intense ion row (mean_int_vec); used by \code{metapone_matched(tie = TRUE)}. Features not in \code{results} are dropped (count in attribute
\code{dropped_not_in_results}).

\code{xmsa_pathway_db} subsets a compound table to the IDs of a pathway table; IDs without a compound are listed in
attribute \code{ids_without_compound}.

Measured on two test datasets with authentic-standard confirmations, Confidence >= 1: share of pathway weight on
confirmed features that lands on the correct compound 0.36-0.40 and 0.39-0.44, against 0.26-0.32 and 0.28-0.32 with metapone's own m/z matching; confirmed ions
matched 0.68-0.73 (0.62-0.70 with metapone's matching). Mass tolerance is 1.5 ppm: check the instrument's mass offset
first (a dataset with a +2 to +4 ppm offset lost most matches).
}
\seealso{
\code{\link{metapone_matched}}, \code{\link{xmsa_db_pa_human}}; \code{inst/scripts/run_metapone_xmsannotator.R}
runs the whole workflow.
}
