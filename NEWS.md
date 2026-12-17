# metapone 1.3.4

* `metapone()`: the result matrix `rec` is character, so two comparisons were made on text.
  * BH and lfdr: `which(rec[,1] < 1)` left out p-values printed in scientific notation (e.g. "2e-04"), which occur
    with `n.permu` above 1000; those pathways got `adjust.p` NA and were left out of the BH count. Now compared as
    numbers.
  * Permutation p-value: the observed weighted count was read back from text and could come back slightly larger
    than an identical permuted count, so tied permutations were not counted. Pathways with one or two mapped
    metabolites could get p = 0. Now compared with a relative tolerance of 1e-9.
