# Pathway-database annotation with CLUES xMSannotator, and the metapone test on a matched table (1.4.0).
#
# Workflow, for one pathway table (e.g. pa_human, pa_human flag 1, pa_humangem_full):
#   1. read_step1_tables(): Step 1 feature table (unadjusted, raw intensities) and Stage 3 feature groups of one mode
#   2. annotate_pathway_features(): xMSannotator on that pathway table's compounds only (xmsa_db_* datasets)
#   3. pathway_matches(): xMSannotator rows -> metapone match table (feature, compound ID, p)
#   4. metapone_matched(): metapone's weighting and permutation test on the match table, or
#      metapone_null(): the same weights with a random-split null from the analysis intensity table (1.5.0)
# Steps 1-3 run per mode; step 4 takes pos and neg together.

# ---------------------------------------------------------------------------------------------------------------------
# 1. Step 1 inputs
# ---------------------------------------------------------------------------------------------------------------------
read_step1_tables <- function(step1_dir, study_id, lc_mode, mapfile_dir, blank_names = c("Water", "Blank"))
{
  if (!requireNamespace("data.table", quietly = TRUE)) stop("read_step1_tables() needs the data.table package")
  base <- file.path(step1_dir, lc_mode)
  bc <- file.path(base, paste0("2-", lc_mode, "_", study_id, "_BatchCorrection"))
  ud <- list.dirs(bc, full.names = TRUE, recursive = FALSE)
  ud <- ud[grepl("Unadjusted", basename(ud))]
  ft <- list.files(ud, pattern = "_Untargeted_RAW_Feature_Table_.*\\.txt$", full.names = TRUE)
  if (length(ft) != 1) stop("Expected one *_Untargeted_RAW_Feature_Table_*.txt in the Unadjusted folder of ", bc,
                            ", found ", length(ft))
  gf <- file.path(base, paste0("3-", lc_mode, "_", study_id, "_Feature_Grouping"),
                  paste0(lc_mode, "-", study_id, "_Feature_Groups.txt"))
  if (!file.exists(gf)) stop("Step 1 Stage 3 feature groups not found: ", gf)
  mf <- list.files(mapfile_dir, pattern = paste0(lc_mode, "_sample_mapfile\\.txt$"), full.names = TRUE)
  if (length(mf) != 1) stop("Expected one *", lc_mode, "_sample_mapfile.txt in ", mapfile_dir, ", found ", length(mf))

  feature_table <- data.table::fread(ft, data.table = FALSE)
  groups <- data.table::fread(gf, data.table = FALSE, colClasses = list(character = "feature_id"))
  groups <- data.frame(feature_id = groups$feature_id, group = groups$feature_group)
  missing_ids <- setdiff(groups$feature_id, feature_table$feature_id)
  if (length(missing_ids)) stop(length(missing_ids), " feature_id values in ", gf, " are not in the feature table")
  feature_table <- feature_table[feature_table$feature_id %in% groups$feature_id, ]

  mapfile <- utils::read.table(mf, sep = "\t", header = TRUE)
  mapfile$File.Name <- gsub("-", ".", mapfile$File.Name)
  samples <- mapfile$File.Name[!mapfile[, 4] %in% blank_names]       # column 4 = sample type
  samples <- intersect(samples, colnames(feature_table))
  peak_table <- unique(feature_table[, c("feature_id", "mz", "time", samples)])
  names(peak_table)[names(peak_table) == "time"] <- "rt"
  list(peak_table = peak_table, feature_groups = groups,
       files = c(feature_table = ft, feature_groups = gf, mapfile = mf))
}

# ---------------------------------------------------------------------------------------------------------------------
# 2. xMSannotator on one pathway database
# ---------------------------------------------------------------------------------------------------------------------
annotate_pathway_features <- function(peak_table, feature_groups, compounds, charge_type, outloc, n_workers = 1)
{
  if (!requireNamespace("CLUES.xMSannotator", quietly = TRUE))
    stop("annotate_pathway_features() needs CLUES.xMSannotator (remotes::install_github(\"CLUES-Emory/CLUES-xMSannotator\"))")
  if (!charge_type %in% c("pos", "neg")) stop("charge_type must be \"pos\" or \"neg\"")
  xa <- asNamespace("CLUES.xMSannotator")
  compound_table <- compounds[, c("compound_id", "name", "molecular_formula", "monoisotopic_mass", "charge")]
  compound_table <- xa$filter_compounds_by_polarity(compound_table, charge_type)
  # adducts and primary-ion weights as the CLUES MultiDB runscript (CLUES.xMSannotator 1.9.7, Section 5)
  if (charge_type == "pos") {
    adducts <- c("M+H", "M+2H", "M+NH4", "M+Na", "M+ACN+H", "2M+H", "M+H-H2O"); filter_by <- "M+H"
  } else {
    adducts <- c("M-H", "M-H2O-H", "M+Na-2H", "M+Cl", "M+Hac-H", "2M-H"); filter_by <- "M-H"
  }
  adduct_table <- xa$get_default_adduct_table()
  adduct_table <- adduct_table[adduct_table$adduct %in% adducts, ]
  adduct_table <- xa$add_bare_ion_adducts(adduct_table, compound_table)
  adduct_weights <- data.frame(adduct = adduct_table$adduct, weight = ifelse(adduct_table$adduct %in% c("M+H", "M-H"), 5, 1))
  dir.create(outloc, recursive = TRUE, showWarnings = FALSE)
  # settings as the CLUES MultiDB runscript (Section 6); boosted compounds not used
  xa$advanced_annotation(
    peak_table = peak_table, compound_table = compound_table, adduct_table = adduct_table, adduct_weights = adduct_weights,
    mass_tolerance = 1.5e-6, time_tolerance = 2.5, correlation_threshold = 0.7, isotope_mass_tolerance = 1.5e-6,
    mass_defect_tolerance = 0.02, mass_defect_precision = 0.01, intensity_deviation_tolerance = 0.3, peak_rt_width = 4,
    deep_split = 2, min_cluster_size = 10, maximum_isotopes = 8, min_ions_per_chemical = 2, filter_by = filter_by,
    network_type = "unsigned", MplusH_abundance_ratio_check = TRUE, multimer_abundance_check = FALSE,
    redundancy_filtering = FALSE, identify_isotopologues_flag = TRUE, level1_primary_adducts = c("M+H", "M-H"),
    charge_type = charge_type, multi_rt_clusters = TRUE, clustering_seed = 12345, pathway_mode = "skip",
    pathway_data = NULL, excluded_pathways = NULL, excluded_pathway_compounds = NULL, boosted_compounds = NULL,
    feature_id_column = "feature_id", feature_groups = feature_groups, outloc = outloc, n_workers = n_workers)
  f <- file.path(outloc, "Stage4b_confidence_levels.txt")
  if (!file.exists(f)) f <- paste0(f, ".gz")
  # Stage files escape a double quote as \" (write.table); read.table needs "" (as the runscript, Section 8)
  utils::read.table(text = gsub('\\"', '""', readLines(f), fixed = TRUE), sep = "\t", header = TRUE)
}

# ---------------------------------------------------------------------------------------------------------------------
# 3. xMSannotator rows -> match table
# ---------------------------------------------------------------------------------------------------------------------
pathway_matches <- function(annotation, results, mode, min.conf = 1)
{
  need <- c("compound_id", "Confidence", "Adduct", "feature_id")
  if (!all(need %in% names(annotation))) stop("annotation lacks: ", paste(setdiff(need, names(annotation)), collapse = ", "))
  if (!all(c("feature_id", "p") %in% names(results))) stop("results needs columns feature_id and p")
  a <- annotation[annotation$Confidence >= min.conf, ]
  r <- results[match(a$feature_id, results$feature_id), ]
  keep <- !is.na(r$feature_id)
  m <- data.frame(feature_id = a$feature_id[keep], mode = mode, mz = a$mz[keep],
                  time = a[[if ("time.x" %in% names(a)) "time.x" else "time"]][keep], p = r$p[keep],
                  id = a$compound_id[keep], ion = a$Adduct[keep],
                  isotope = grepl("_[", a$Adduct[keep], fixed = TRUE), confidence = a$Confidence[keep],
                  stringsAsFactors = FALSE)
  m$clust <- if ("Module_RTclust" %in% names(a)) as.character(a$Module_RTclust[keep]) else NA_character_
  int <- if ("mean_int_vec" %in% names(a)) as.numeric(a$mean_int_vec[keep]) else rep(0, sum(keep))
  # compound unit = compound x RT cluster: its adducts and isotopes. Representative feature = the primary ion
  # (M+H / M-H) row, else the most intense ion row; isotope-only units keep each row's own feature.
  unit <- paste(m$id, m$clust)
  io <- which(!m$isotope)
  io <- io[order(!(m$ion[io] %in% c("M+H", "M-H")), -int[io])]
  rep_f <- m$feature_id[io][match(unit, unit[io])]
  m$unit_feature <- ifelse(is.na(rep_f) | is.na(m$clust), m$feature_id, rep_f)
  # one row per feature x compound x ion (a compound can appear in several RT clusters with the same ion)
  m <- m[order(-m$confidence), ]
  m <- m[!duplicated(paste(m$feature_id, m$id, m$ion)), ]
  attr(m, "dropped_not_in_results") <- length(unique(a$feature_id[!keep]))
  rownames(m) <- NULL
  m
}

# ---------------------------------------------------------------------------------------------------------------------
# 4. metapone test on a match table
# ---------------------------------------------------------------------------------------------------------------------
# weights as metapone(): (1/k)^power with k = matches of the feature (capped), feature total <= 2,
# metabolite total w > 1 scaled to sqrt(w)
match_weights <- function(key, id, fractional.count.power, max.match.count)
{
  k <- pmin(as.vector(table(key)[key]), max.match.count)
  w <- (1 / k)^fractional.count.power
  tot <- stats::ave(w, key, FUN = sum); w <- ifelse(tot > 2, w * 2 / tot, w)
  tm <- stats::ave(w, id, FUN = sum); ifelse(tm > 1, w * sqrt(tm) / tm, w)
}

metapone_matched <- function(matches, pa, p.threshold = 0.05, n.permu = 200, fractional.count.power = 0.5,
                             max.match.count = 10, min.mapped = 1, tie = "unit_feature" %in% names(matches))
{
  need <- c("feature_id", "mode", "p", "id")
  if (!all(need %in% names(matches))) stop("matches needs columns ", paste(need, collapse = ", "))
  if (tie && !"unit_feature" %in% names(matches)) stop("tie = TRUE needs column unit_feature (from pathway_matches())")
  m <- matches
  if (!nrow(m)) { message("No matched features."); return(NA) }
  m$id <- as.character(m$id)
  z <- !is.na(m$p) & m$p == 0
  m$p[z] <- min(m$p[!is.na(m$p) & m$p != 0]) / 10                            # as metapone()
  key <- paste(m$mode, m$feature_id)
  fp_all <- setNames(m$p, key)[!duplicated(key)]                              # p of each matched feature
  # significance key of each row: its own feature, or with tie = TRUE the representative feature of its compound
  # unit (all adducts and isotopes of a compound in one RT cluster count, and are permuted, together)
  skey <- if (tie) paste(m$mode, m$unit_feature) else key
  sp <- unname(fp_all[skey])
  sig_row <- !is.na(sp) & sp <= p.threshold                                  # NA p = not significant, as metapone()
  m$weight <- match_weights(key, m$id, fractional.count.power, max.match.count)

  feats <- names(fp_all); fp <- unname(fp_all)
  pathways <- unique(pa[, 2]); pmem <- split(as.character(pa[, 3]), pa[, 2])[pathways]
  rows <- do.call(rbind, lapply(seq_along(pathways), function(i) {
    j <- which(m$id %in% pmem[[i]]); if (!length(j)) return(NULL)
    data.frame(i = i, f = match(skey[j], feats), w = m$weight[j], id = m$id[j], sig = sig_row[j]) }))
  if (!is.null(rows) && anyNA(rows$f)) stop("unit_feature values that are not matched features of the table")
  if (is.null(rows)) { message("No matched feature maps to a pathway of this table."); return(NA) }
  W <- Matrix::sparseMatrix(i = rows$i, j = rows$f, x = rows$w, dims = c(length(pathways), length(feats)))
  s <- as.numeric(!is.na(fp) & fp <= p.threshold)
  obs <- as.vector(W %*% s); mapped <- as.vector(W %*% rep(1, length(feats)))
  # permutation as metapone(): feature p-values shuffled among all matched features
  S <- vapply(seq_len(n.permu), function(b) s[sample.int(length(s))], numeric(length(s)))
  P <- as.matrix(W %*% S)
  pv <- rowMeans(P >= obs * (1 - 1e-9))
  ids_by <- split(rows$id, factor(rows$i, levels = seq_along(pathways)))
  sig_by <- split(rows$id[rows$sig], factor(rows$i[rows$sig], levels = seq_along(pathways)))
  n_ids <- vapply(ids_by, function(v) length(unique(v)), integer(1))
  pv[mapped == 0] <- 1

  rec <- data.frame(p_value = pv, n_significant_metabolites = obs, n_mapped_metabolites = mapped,
                    n_metabolites = as.vector(table(factor(pa[, 2], levels = pathways))),
                    `significant metabolites` = vapply(sig_by, function(v) paste(unique(v), collapse = ","), character(1)),
                    mapped_metabolites = vapply(ids_by, function(v) paste(unique(v), collapse = ","), character(1)),
                    lfdr = NA_real_, adjust.p = NA_real_, n_mapped_ids = n_ids, check.names = FALSE, row.names = pathways)
  sel <- which(rec$p_value < 1 & rec$n_mapped_ids >= min.mapped)
  if (length(sel)) {
    rec$lfdr[sel] <- fdrtool(rec$p_value[sel], statistic = "pvalue", plot = FALSE, verbose = FALSE)$lfdr
    rec$adjust.p[sel] <- p.adjust(rec$p_value[sel], method = "BH")
  }
  mf <- lapply(seq_along(pathways), function(i) { j <- which(m$id %in% pmem[[i]] & sig_row)
    if (length(j)) m[j, ] else NA })
  names(mf) <- pathways
  new("metaponeResult", test.result = rec, mapped.features = mf)
}

# subset a compound table (e.g. an xmsa_db_* dataset) to the IDs of a pathway table
xmsa_pathway_db <- function(pa, compounds)
{
  ids <- unique(as.character(pa[, 3]))
  db <- compounds[compounds$compound_id %in% ids, ]
  attr(db, "ids_without_compound") <- setdiff(ids, db$compound_id)
  db
}

# ---------------------------------------------------------------------------------------------------------------------
# 5. Pathway test with a random-split null (1.5.0)
# ---------------------------------------------------------------------------------------------------------------------
# Feature p-values come from the user's own analysis. The null distribution of each pathway's statistic comes from
# the intensity table that analysis used: samples are split in half at random within batch, every matched feature is
# tested for the split (log intensity ~ group + batch), and the pathway statistic is recomputed. The splits keep the
# correlation between features (adducts and isotopes of one compound, related metabolites), which metapone's
# permutation of feature p-values does not.

# weights and pathway membership on feature units (no tying)
null_setup <- function(matches, pa, fractional.count.power, max.match.count)
{
  need <- c("feature_id", "mode", "p", "id")
  if (!all(need %in% names(matches))) stop("matches needs columns ", paste(need, collapse = ", "))
  m <- matches
  if (!nrow(m)) stop("matches has no rows")
  m$id <- as.character(m$id)
  key <- paste(m$mode, m$feature_id)
  if (any(tapply(m$p, key, function(v) length(unique(v))) > 1)) stop("a feature has more than one p-value in matches")
  m$weight <- match_weights(key, m$id, fractional.count.power, max.match.count)
  feats <- unique(key)
  pathways <- unique(pa[, 2]); pmem <- split(as.character(pa[, 3]), pa[, 2])[pathways]
  rows <- do.call(rbind, lapply(seq_along(pathways), function(i) {
    j <- which(m$id %in% pmem[[i]]); if (!length(j)) return(NULL)
    data.frame(i = i, j = j) }))
  if (is.null(rows)) stop("no matched feature maps to a pathway of this table")
  W <- Matrix::sparseMatrix(i = rows$i, j = match(key[rows$j], feats), x = m$weight[rows$j],
                            dims = c(length(pathways), length(feats)))
  ids_by <- split(m$id[rows$j], factor(rows$i, levels = seq_along(pathways)))
  list(m = m, key = key, feats = feats, p = m$p[match(feats, key)], pathways = pathways, rows = rows, W = W,
       mapped = Matrix::rowSums(W), sw2 = Matrix::rowSums(W^2), tw = Matrix::colSums(W),
       n_ids = vapply(ids_by, function(v) length(unique(v)), integer(1)),
       n_metabolites = as.vector(table(factor(pa[, 2], levels = pathways))))
}

# competitive Z of every pathway for hit columns S (features x n): (score - pi * mapped) / sqrt(pi (1 - pi) sum w^2),
# pi = significant share of all matched weight in that column
null_z <- function(ctx, S)
{
  S <- as.matrix(S) * 1
  score <- as.matrix(ctx$W %*% S); piv <- as.vector(crossprod(ctx$tw, S)) / sum(ctx$tw)
  Z <- (score - outer(ctx$mapped, piv)) / sqrt(outer(ctx$sw2, piv * (1 - piv)))
  Z[!is.finite(Z)] <- 0
  list(Z = Z, score = score, pi = piv)
}

# p-values of log intensity ~ group + batch for many group columns. Yr: batch-centred data (features x samples),
# Gc: batch-centred 0/1 group columns (samples x n), df: residual degrees of freedom. Zero-variance feature: p = 1.
split_test_p <- function(Yr, Gc, df)
{
  g2 <- colSums(Gc^2); est <- sweep(Yr %*% Gc, 2, g2, "/")
  rss <- rowSums(Yr^2) - sweep(est^2, 2, g2, "*")
  p <- 2 * stats::pt(-abs(est / sqrt(sweep(pmax(rss, 0) / df, 2, g2, "/"))), df)
  p[is.na(p)] <- 1
  p
}

# matrix (features of ctx x samples) from the intensity input: a matrix with row names "<mode> <feature_id>", or a
# list of matrices named by mode with row names = feature_id and the same samples in the same column order
null_intensity <- function(ctx, intensity)
{
  if (is.list(intensity) && !is.data.frame(intensity)) {
    if (is.null(names(intensity))) stop("intensity list needs names = the mode values of matches")
    nc <- vapply(intensity, ncol, integer(1))
    if (length(unique(nc)) != 1) stop("the intensity tables of the modes need the same samples (same number of columns, same order)")
    intensity <- do.call(rbind, lapply(names(intensity), function(md) {
      x <- as.matrix(intensity[[md]]); if (is.null(rownames(x))) stop("intensity tables need row names = feature_id")
      rownames(x) <- paste(md, rownames(x)); colnames(x) <- NULL; x }))
  }
  intensity <- as.matrix(intensity)
  if (!is.numeric(intensity)) stop("intensity must be numeric (log intensities)")
  i <- match(ctx$feats, rownames(intensity))
  if (anyNA(i)) stop(sum(is.na(i)), " matched features are not in the intensity table (row names \"<mode> <feature_id>\"), e.g. ",
                     ctx$feats[is.na(i)][1])
  Y <- intensity[i, , drop = FALSE]
  if (anyNA(Y)) stop("the intensity table has missing values in ", sum(rowSums(is.na(Y)) > 0), " matched features")
  Y
}

# null Z (pathways x n.null) from random half splits within batch
null_split_z <- function(ctx, Y, batch, p.threshold, n.null, seed = NULL, chunk = 1000L)
{
  n <- ncol(Y)
  if (is.null(batch)) batch <- rep(1L, n)
  if (length(batch) != n) stop("batch needs one value per sample (column of the intensity table): ", length(batch), " vs ", n)
  if (anyNA(batch)) stop("batch has missing values")
  lev <- unique(batch); nb <- length(lev)
  if (any(table(batch) < 4)) stop("every batch needs at least 4 samples for the random splits")
  if (!is.null(seed)) set.seed(seed)
  idx <- lapply(lev, function(b) which(batch == b))
  G <- vapply(seq_len(n.null), function(j) { g <- numeric(n)
    for (i in idx) g[sample(i, floor(length(i) / 2))] <- 1
    g }, numeric(n))
  bmean <- function(M) { for (i in idx) M[i, ] <- sweep(M[i, , drop = FALSE], 2, colMeans(M[i, , drop = FALSE])); M }
  Yr <- t(bmean(t(Y))); df <- n - nb - 1
  do.call(cbind, lapply(split(seq_len(n.null), ceiling(seq_len(n.null) / chunk)), function(cols)
    null_z(ctx, split_test_p(Yr, bmean(G[, cols, drop = FALSE]), df) <= p.threshold)$Z))
}

metapone_null <- function(matches, pa, intensity, batch = NULL, p.threshold = 0.05, n.null = 10000, min.mapped = 5,
                          fractional.count.power = 1, max.match.count = 10, seed = NULL)
{
  ctx <- null_setup(matches, pa, fractional.count.power, max.match.count)
  Y <- null_intensity(ctx, intensity)
  s <- !is.na(ctx$p) & ctx$p <= p.threshold                                 # NA p = not significant, as metapone()
  obs <- null_z(ctx, s)
  Zn <- null_split_z(ctx, Y, batch, p.threshold, n.null, seed)
  pv <- (1 + rowSums(Zn >= obs$Z[, 1] - 1e-9)) / (n.null + 1)
  m <- ctx$m; sig_row <- s[match(ctx$key, ctx$feats)][ctx$rows$j]; f <- factor(ctx$rows$i, levels = seq_along(ctx$pathways))
  ids <- m$id[ctx$rows$j]
  res <- data.frame(pathway = ctx$pathways, p_value = pv, z = obs$Z[, 1], n_significant_metabolites = obs$score[, 1],
                    expected = obs$pi * ctx$mapped, n_mapped_metabolites = ctx$mapped, n_mapped_ids = ctx$n_ids,
                    n_metabolites = ctx$n_metabolites,
                    `significant metabolites` = vapply(split(ids[sig_row], f[sig_row]), function(v) paste(unique(v), collapse = ","), character(1)),
                    mapped_metabolites = vapply(split(ids, f), function(v) paste(unique(v), collapse = ","), character(1)),
                    check.names = FALSE, stringsAsFactors = FALSE)
  res <- res[res$n_mapped_ids >= min.mapped, ]
  res <- res[order(res$p_value, -res$z), ]
  res <- cbind(rank = seq_len(nrow(res)), res); rownames(res) <- NULL
  attr(res, "info") <- list(p.threshold = p.threshold, n.null = n.null, min.mapped = min.mapped, samples = ncol(Y),
                            batches = if (is.null(batch)) 1L else length(unique(batch)), matched_features = length(ctx$feats),
                            significant_share = obs$pi, pathways_tested = nrow(res),
                            expected_p05_by_chance = 0.05 * nrow(res))
  res
}
