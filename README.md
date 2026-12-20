# metapone (CLUES-Emory fork)

metapone tests metabolic pathways for enrichment in untargeted metabolomics results. It needs only feature-level
results (m/z, retention time, p-value, statistic): features are matched to metabolites by m/z, features that match
several metabolites are down-weighted, and positive and negative mode can be tested together.

This is a fork of [tianwei-yu/metapone](https://github.com/tianwei-yu/metapone) (1.3.3; the code is the same as
Bioconductor release 1.20.0). The fork adds:

| Version | Change |
|---|---|
| 1.3.4 | Two bug fixes in `metapone()`: tied permutations are counted, and p-values printed in scientific notation are included in lfdr/BH. Offered upstream as [tianwei-yu/metapone#1](https://github.com/tianwei-yu/metapone/pull/1). |
| 1.3.5 | Pathway tables `pa_human` and `pa_humangem`; this README; corrected help pages; scripts in `inst/scripts/`. |

Details in [NEWS.md](NEWS.md).

## Install

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("BiocParallel", "fgsea"))
remotes::install_github("CLUES-Emory/metapone")
```

## Input

One data frame per ion mode. metapone uses the columns by position, not by name:

| Column | Content |
|---|---|
| 1 | m/z |
| 2 | retention time |
| 3 | p-value from your feature-level test (regression, t-test, ...) |
| 4 | test statistic (used only by the fgsea options) |

The example data `pos` (10,085 features) and `neg` (6,947 features) come from a study of traffic-related air
pollution (Environment International 120: 145-154).

## Quick start

```r
library(metapone)
library(BiocParallel)
register(MulticoreParam(workers = 4, RNGseed = 1))   # SerialParam() on Windows

data(pos); data(neg); data(pa); data(hmdbCompMZ.metapone)
r <- metapone(list(pos, neg), list("pos", "neg"), pa, hmdbCompMZ = hmdbCompMZ.metapone,
              p.threshold = 0.05, n.permu = 5000)
res <- ptable(r)               # one row per pathway
head(res[order(res$p_value), ])
ftable(r)[["sphingolipid metabolism"]]   # the significant feature matches behind one pathway
```

`metapone()` runs the permutations with `BiocParallel::bplapply`, so the registered backend sets the number of
workers and the random seed.

## How the test works

The default test (`use.fgsea = FALSE`) has six steps. Code references are to `R/metapone.R`.

**1. Match features to metabolites.** Each feature's m/z is compared with the m/z of every metabolite x adduct in
`hmdbCompMZ`, for the adducts in `pos.adductlist` / `neg.adductlist`, within `match.tol.ppm` (default 5). A feature
can match several metabolites (isomers, other compounds of similar mass), or one metabolite through several adducts.
Each metabolite-adduct pair is one match. Features without any match take no further part.

**2. Weight each match.** A feature that matches several things is probably only one of them, so its vote is split:

- a feature with k matches gives each match a weight of (1/k)^`fractional.count.power` (default 0.5, so 1/sqrt(k)),
  with k capped at `max.match.count` (default 10);
- if a feature's weights add up to more than 2, they are scaled down to total 2;
- if one metabolite collects a total weight w > 1 (from several features or adducts), its matches are scaled to
  total sqrt(w).

Illustration (arithmetic, not data): a feature with 5 matches gets 1/sqrt(5) = 0.447 per match, total 2.24; that is
more than 2, so each match ends at 2/5 = 0.4.

**3. Score each pathway.** A feature is significant if its p <= `p.threshold`. The pathway score is the sum of the
weights of significant matches to the pathway's metabolites (`n_significant_metabolites`). The same sum over all
matches, significant or not, is `n_mapped_metabolites`. **Both are sums of weights, not counts.**

**4. Shuffle.** The p-values of the matched features are shuffled among those features (pos and neg together)
`n.permu` times. Matches and weights stay fixed, so every shuffle has the same number of significant features as the
data; only which features they are changes. All pathway scores are recomputed for each shuffle.

**5. p-value.** p = (number of shuffles with score >= observed score) / `n.permu`. The smallest non-zero p is
1/`n.permu`. Pathways with no significant match get p = 1.

**6. Multiple testing.** `lfdr` (fdrtool) and BH `adjust.p` are computed over the pathways with p < 1.

What this means in practice:

- **Small pathways.** A pathway matched by one feature scores either 0 or that feature's weight. Its p is roughly the
  share of matched features that are significant (about 0.14 in one of our data sets) and cannot be small unless the
  data are unusual. In metapone 1.3.3 such pathways could get p = 0 because of the tie bug fixed in 1.3.4.
- **Spurious matches.** A single m/z can match a common ion through an unusual adduct (for example sodium as
  M+2ACN+H) and so add weight to every pathway that contains that ion. Pathways supported by one or two matches are
  mostly this kind of result.
- **Independence.** The shuffle moves features one at a time. Isotopes, adducts and correlated metabolites of the
  same compound move together in real data, so for large pathways the shuffled scores can be too narrow and p too
  small. This has not been measured for any of the pathway tables.

## Output: `ptable(r)`

| Column | Meaning |
|---|---|
| `p_value` | permutation p (step 5) |
| `n_significant_metabolites` | pathway score: sum of weights of significant matches |
| `n_mapped_metabolites` | sum of weights of all matches |
| `n_metabolites` | rows for the pathway in `pa` (pathway size) |
| `significant metabolites` | HMDB IDs matched by a significant feature (comma-separated) |
| `mapped_metabolites` | HMDB IDs matched by any feature; **count these IDs for the number of mapped metabolites** |
| `lfdr`, `adjust.p` | local FDR and BH over pathways with p < 1; NA for p = 1 |

`ftable(r)` gives, per pathway, the significant feature matches: feature m/z, retention time, p, statistic, HMDB
ID, adduct m/z, adduct, weight.

## Pathway tables

All three have the columns database, pathway.name, HMDB.ID, KEGG.ID, category. `metapone()` uses pathway.name and
HMDB.ID.

| Table | Source | Pathways | HMDB IDs | Use for |
|---|---|---|---|---|
| `pa` | SMPDB + mummichog, combined and pruned by the metapone authors | 372 | 2,655 | metapone's default; widest coverage, includes plant, microbial and signalling pathways |
| `pa_human` | `pa` + `flag` column, from [EMERGE-EXPOSOME/Metapone-pathway](https://github.com/EMERGE-EXPOSOME/Metapone-pathway) | 372 (298 with flag 1) | 2,655 (2,203) | `pa_human[pa_human$flag == 1, ]` leaves out 74 plant, microbial, invertebrate and environmental-degradation pathways |
| `pa_humangem` | [Human-GEM](https://github.com/SysBioChalmers/Human-GEM) 2.2.0 subsystems (CC BY 4.0) | 110 | 1,472 | a curated model of human cell metabolism; fewer, larger pathways named by reaction subsystem |

- **`pa_human` flag:** the flag came without documentation. Reading flag 1 as "relevant to human metabolism" fits
  most pathways but not all: lysine biosynthesis and methane metabolism have flag 1, chemical carcinogenesis has
  flag 0. See `?pa_human`.
- **`pa_humangem` build:** 6 non-pathway subsystems and 18 cofactors (H+, H2O, ATP, NAD(P)H, CoA, ...) removed;
  metabolites need an HMDB ID with an m/z in `hmdbCompMZ`; subsystems with at least 5 metabolites. Three pairs of
  subsystems have identical metabolite sets (carnitine shuttle cytosolic / mitochondrial; protein assembly /
  degradation; di-unsaturated fatty acid beta-oxidation mitochondrial / peroxisomal) and give identical results.
  Rebuild for a new Human-GEM release with `inst/scripts/build_pa_humangem.R`. See `?pa_humangem`.
- **m/z table:** give `metapone()` the m/z table limited to the pathway table's HMDB IDs. `hmdbCompMZ.metapone` is
  exactly that for `pa`. 449 of the 1,472 Human-GEM IDs are not in `pa`, so for `pa_humangem` use
  `hmdbCompMZ[hmdbCompMZ$HMDB_ID %in% pa_humangem$HMDB.ID, ]`.

## Running each pathway table

`inst/scripts/run_metapone_pathway_tables.R` runs the example data with `pa`, `pa_human` (flag 1) and
`pa_humangem`, adds the number of mapped metabolite IDs and a BH over pathways with at least 3 of them, and writes
one table per pathway table plus a summary.

```sh
Rscript $(Rscript -e 'cat(system.file("scripts", "run_metapone_pathway_tables.R", package = "metapone"))') \
  metapone_pathway_tables 1000 8      # out_dir, n.permu, workers
```

Edit `dat` / `type` in the script to run your own data. Summary for the example data (n.permu 1000, seed 1, 8
workers; "mapped >= 3" = pathways with at least 3 matched HMDB IDs; BH over those pathways):

| Table | Pathways | Metabolites matched | Pathways mapped >= 3 | p < 0.05 | BH < 0.2 | BH < 0.05 |
|---|---|---|---|---|---|---|
| `pa` | 372 | 1,225 of 2,655 | 298 | 11 | 3 | 1 |
| `pa_human` flag 1 | 298 | 1,007 of 2,203 | 241 | 12 | 1 | 1 |
| `pa_humangem` | 110 | 722 of 1,472 | 103 | 6 | 2 | 0 |

Top pathways: sphingolipid metabolism (`pa`, `pa_human`; p < 0.001), and bile acid, retinol and
phosphatidylcholine pathways in both metapone tables; ubiquinone synthesis, bile acid biosynthesis, fatty acid
metabolism and terpenoid backbone biosynthesis in `pa_humangem`. The tables name and cut pathways differently, so
compare them by the metabolites behind a result (`ftable()`), not by pathway name. 1,000 permutations are enough to
compare tables; use 5,000 or more for reported results.

## Annotation with CLUES xMSannotator, one pathway database at a time (1.4.0)

Instead of metapone's own m/z lookup, the features can be annotated by
[CLUES xMSannotator](https://github.com/CLUES-Emory/CLUES-xMSannotator) against the compounds of one pathway table,
and those matches tested against the same table's pathways. Each pathway table has its own compound database:

| Pathway table | Compound database | Compounds |
|---|---|---|
| `pa_human` (= `pa`) | `xmsa_db_pa_human` | 2,624 (HMDB IDs) |
| `pa_human[pa_human$flag == 1, ]` | `xmsa_db_pa_human_flag1` | 2,173 (HMDB IDs) |
| `pa_humangem_full` (Human-GEM 2.2.0 keyed on Human-GEM metabolite IDs, 119 subsystems) | `xmsa_db_humangem` | 3,066, of which 1,509 have no HMDB ID |

```r
st <- read_step1_tables(".../2-Data_Extraction/C18", "<study_id>", "C18pos", ".../1-mzML/C18")
an <- annotate_pathway_features(st$peak_table, st$feature_groups, xmsa_db_pa_human, "pos", outloc = "xmsa_pos")
m_pos <- pathway_matches(an, results_pos, mode = "C18pos", min.conf = 1)   # results_pos: feature_id, p
# ... same for negative mode, then
set.seed(1)
r <- metapone_matched(rbind(m_pos, m_neg), pa_human[, 1:5], p.threshold = 0.05, n.permu = 1000, min.mapped = 3)
```

`inst/scripts/run_metapone_xmsannotator.R` runs this for both modes and all three tables. It needs the Step 1 Stage 3
feature groups and the package CLUES.xMSannotator.

What was measured (Confidence >= 1, isotope rows kept):
- **Annotation:** on confirmed (authentic-standard) features of two test datasets, the share of pathway weight on the
  correct compound was 0.36-0.40 and 0.39-0.44, against 0.26-0.32 and 0.28-0.32
  with metapone's own matching; confirmed ions matched 0.68-0.73 against 0.62-0.70. About 69-76% of the confirmed
  compounds' isotope features are matched to their own compound.
- **p-values:** metapone's permutation treats features as independent. With shuffled sample labels (one test dataset)
  8.5-10.6% of pathways reached p < 0.05 with isotope rows kept and 6.8-8.4% without them (5% expected), and 66-79% /
  44-64% of shuffles had a pathway at BH < 0.05. BH values from either input are approximate.
- **Mass offset:** annotation uses 1.5 ppm. Check the data's mass offset first; a dataset with an offset of
  +2 to +4 ppm lost most matches.

## Settings

The defaults are those of the original package. CLUES settings will be chosen with a label-permutation check
(shuffling sample labels and rerunning the feature-level test) rather than by tuning on a real result.

| Argument | Default | Notes |
|---|---|---|
| `match.tol.ppm` | 5 | set from your instrument's mass error |
| `p.threshold` | 0.05 | defines "significant feature"; the result depends on it |
| `n.permu` | 200 | smallest non-zero p is 1/n.permu; use >= 5000 for reported results |
| `fractional.count.power` | 0.5 | 0 = no down-weighting of multiple matches; 1 = full split |
| `max.match.count` | 10 | cap on k in the weight |
| `pos.adductlist`, `neg.adductlist` | 9 adducts each | the defaults include ACN adducts (M+ACN+H, M+2ACN+H, ...) |
| `use.fgsea`, `use.meta` | FALSE | GSEA-type test on weighted features / metabolites instead of the permutation test |

Recommended until the settings are chosen: count the IDs in `mapped_metabolites`, keep pathways with at least 3,
and recompute BH over those (the script above does this). Requiring 3 mapped metabolites uses only the m/z matching,
not the p-values, so it does not bias the BH step.

## Original package

Authors: Leqi Tian and Tianwei Yu. Bioconductor: <https://bioconductor.org/packages/metapone>. License
Artistic-2.0. `pa_humangem` is derived from Human-GEM (CC BY 4.0); cite Human-GEM as given in `?pa_humangem`.
