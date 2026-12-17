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
