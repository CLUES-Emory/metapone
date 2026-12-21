# metapone 1.5.0

* `metapone_null()`: pathway test from a final list of feature p-values with a random-split null. Takes the match
  table, the pathway table and the log intensity table of the feature-level analysis (plus batch); splits the samples
  in half at random within batch (default 10,000 times), tests each matched feature for the split, and compares each
  pathway's competitive Z with its distribution over the splits. Returns rank and raw p-values (no BH, no lfdr),
  pathways with at least `min.mapped` (default 5) mapped compounds; `p.threshold` is an argument (default 0.05).
  Under no signal 4.7-5.3% of pathways had p < 0.05 in two test datasets, against 7.6-10.3% for the permutation of
  `metapone_matched()`.
* `metapone_matched()`: weights moved to an internal helper; results unchanged (checked against 1.4.0).
* `inst/scripts/run_metapone_xmsannotator.R`: optional arguments `intensity`, `batch`, `n.null`; with an intensity
  table it also writes `pathway_results_null.csv`.

# metapone 1.4.0

* Annotation with CLUES xMSannotator, one pathway database at a time (step 1: no boosted / confirmed compounds):
  * `read_step1_tables()`: Step 1 unadjusted feature table, Stage 3 feature groups and sample mapfile of one mode.
  * `annotate_pathway_features()`: `CLUES.xMSannotator::advanced_annotation()` on one pathway table's compounds with
    the CLUES MultiDB runscript settings (1.9.7); same Stage 4b rows as the runscript on a test dataset.
  * `pathway_matches()`: Stage 4b rows -> match table (Confidence >= `min.conf`, isotope rows kept as matches of
    their compound).
  * `metapone_matched()`: metapone's weighting and permutation test on a match table; `min.mapped` for the BH set;
    `tie` (default TRUE with xMSannotator matches): a compound's adducts and isotopes in one RT cluster take the
    significance of one representative feature (`unit_feature` from `pathway_matches()`) and are permuted together.
    `metapone()` is unchanged.
  * `xmsa_pathway_db()`: subset a compound table to a pathway table's IDs.
* New datasets: `xmsa_db_pa_human` (2,624 compounds), `xmsa_db_pa_human_flag1` (2,173), `xmsa_db_humangem` (3,066)
  and `pa_humangem_full` (Human-GEM 2.2.0 keyed on Human-GEM metabolite IDs: 119 subsystems, 3,066 metabolites, of
  which 1,509 have no HMDB ID and were missing from `pa_humangem`).
* New scripts: `inst/scripts/build_xmsa_pathway_dbs.R` (builds the four datasets) and
  `inst/scripts/run_metapone_xmsannotator.R` (whole workflow for one study and LC column).
* First tests (`tests/testthat/`). Imports Matrix; Suggests data.table, CLUES.xMSannotator, testthat.

# metapone 1.3.5

* New pathway tables:
  * `pa_human`: the built-in `pa` plus a `flag` column (from EMERGE-EXPOSOME/Metapone-pathway, `pa_human.rds`,
    unchanged). `flag == 1` leaves out 74 plant, microbial, invertebrate and environmental-degradation pathways.
  * `pa_humangem`: Human-GEM 2.2.0 subsystems (110 pathways, 1,472 HMDB IDs; Human-GEM is CC BY 4.0).
* New scripts in `inst/scripts/`: `run_metapone_pathway_tables.R` (runs each pathway table on the example data,
  counts mapped metabolites, BH over pathways with >= 3) and `build_pa_humangem.R` (rebuilds `pa_humangem`).
* Documentation: README rewritten (how the test works, output columns, pathway tables, settings); `?metapone`
  gains a Details section on the test steps and corrected descriptions of the result columns
  (`n_significant_metabolites` and `n_mapped_metabolites` are sums of weights; the ID columns hold HMDB IDs);
  row counts corrected in `?pa` (9579, was 5395) and `?hmdbCompMZ.metapone` (130850, was 79350); vignette section
  on the other pathway tables (not evaluated during the build).
* No change to the R code.

# metapone 1.3.4

* `metapone()`: the result matrix `rec` is character, so two comparisons were made on text.
  * BH and lfdr: `which(rec[,1] < 1)` left out p-values printed in scientific notation (e.g. "2e-04"), which occur
    with `n.permu` above 1000; those pathways got `adjust.p` NA and were left out of the BH count. Now compared as
    numbers.
  * Permutation p-value: the observed weighted count was read back from text and could come back slightly larger
    than an identical permuted count, so tied permutations were not counted. Pathways with one or two mapped
    metabolites could get p = 0. Now compared with a relative tolerance of 1e-9.
