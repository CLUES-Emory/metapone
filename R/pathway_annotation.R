# Pathway-database annotation with CLUES xMSannotator, and the metapone test on a matched table (1.4.0).
#
# Workflow, for one pathway table (e.g. pa_human, pa_human flag 1, pa_humangem_full):
#   1. read_step1_tables(): Step 1 feature table (unadjusted, raw intensities) and Stage 3 feature groups of one mode
#   2. annotate_pathway_features(): xMSannotator on that pathway table's compounds only (xmsa_db_* datasets)
#   3. pathway_matches(): xMSannotator rows -> metapone match table (feature, compound ID, p)
#   4. metapone_matched(): metapone's weighting and permutation test on the match table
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
  # weights as metapone(): (1/k)^power with k = matches of the feature (capped), feature total <= 2,
  # metabolite total w > 1 scaled to sqrt(w)
  k <- pmin(as.vector(table(key)[key]), max.match.count)
  w <- (1 / k)^fractional.count.power
  tot <- stats::ave(w, key, FUN = sum); w <- ifelse(tot > 2, w * 2 / tot, w)
  tm <- stats::ave(w, m$id, FUN = sum); w <- ifelse(tm > 1, w * sqrt(tm) / tm, w)
  m$weight <- w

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
