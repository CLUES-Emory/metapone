# metapone with CLUES xMSannotator annotation, one pathway database at a time (metapone 1.5.0).
#
# For each pathway table (pa_human = metapone pa, pa_human flag 1, Human-GEM 2.2.0 keyed on Human-GEM metabolite IDs):
#   xMSannotator annotates the Step 1 features (Stage 3 feature groups) against that table's compounds only
#   (xmsa_db_* datasets), the annotation rows become metapone matches (Confidence >= min.conf, isotope rows kept), and
#   metapone's weighted permutation test runs on that table's pathways. Nothing is shared between the tables.
#   With the intensity table of the feature-level analysis, metapone_null() also runs (random-split null: p-values
#   that hold their level; read as p < 0.05 and a ranking, no BH). Without it, only the permutation test runs.
#
# Usage:
#   Rscript run_metapone_xmsannotator.R <step1_dir> <study_id> <lc_column> <mapfile_dir> <results> <out_dir>
#                                       [n_cores] [p.threshold] [n.permu] [min.conf] [tables]
#                                       [intensity] [batch] [n.null]
#   step1_dir    folder holding <lc_column>pos/ and <lc_column>neg/ (Step 1 output, e.g. .../2-Data_Extraction/C18)
#   study_id     study ID used in the Step 1 file names
#   lc_column    e.g. C18 or HILIC
#   mapfile_dir  folder with <lc_mode>_sample_mapfile.txt files
#   results      feature-level results (csv or tsv) with columns feature_id, mode (e.g. C18pos / C18neg), p
#   out_dir      output folder (one subfolder per pathway table)
#   n_cores      xMSannotator workers (default 4); p.threshold (0.05); n.permu (1000); min.conf (1);
#   tables       comma list of pa_human, pa_human_flag1, humangem (default all three)
#   intensity    log intensity table of the feature-level analysis (csv or tsv): columns feature_id, mode, then one
#                column per sample; same samples and processing as the analysis, no missing values ("" = none)
#   batch        table (csv or tsv) with columns sample (the intensity column names) and batch ("" = one batch)
#   n.null       random splits for metapone_null() (10000)
# Outputs per table: <table>/<lc_mode>_xMSannotator_Stage4b.tsv (annotation rows), <table>/matches.tsv,
#   <table>/pathway_results.csv (metapone test; BH over pathways with >= 3 mapped compounds), <table>/run_info.txt;
#   with intensity: <table>/pathway_results_null.csv (metapone_null(): rank, raw p, pathways with >= 5 mapped compounds).
suppressMessages(library(metapone))
a <- commandArgs(TRUE)
if (length(a) < 6) stop("Usage: Rscript run_metapone_xmsannotator.R <step1_dir> <study_id> <lc_column> <mapfile_dir> <results> <out_dir> [n_cores] [p.threshold] [n.permu] [min.conf] [tables] [intensity] [batch] [n.null]")
step1_dir <- a[1]; study_id <- a[2]; lc_column <- a[3]; mapfile_dir <- a[4]; results_file <- a[5]; out_dir <- a[6]
n_cores <- if (length(a) >= 7) as.integer(a[7]) else 4L
p_thr <- if (length(a) >= 8) as.numeric(a[8]) else 0.05
n_permu <- if (length(a) >= 9) as.integer(a[9]) else 1000L
min_conf <- if (length(a) >= 10) as.numeric(a[10]) else 1
tabs <- if (length(a) >= 11) strsplit(a[11], ",")[[1]] else c("pa_human", "pa_human_flag1", "humangem")
intensity_file <- if (length(a) >= 12) a[12] else ""
batch_file <- if (length(a) >= 13) a[13] else ""
n_null <- if (length(a) >= 14) as.integer(a[14]) else 10000L
seed <- 20261217
read_tab <- function(f) if (grepl("\\.csv$", f)) utils::read.csv(f, check.names = FALSE) else utils::read.delim(f, check.names = FALSE)

data(pa_human); data(pa_humangem_full); data(xmsa_db_pa_human); data(xmsa_db_pa_human_flag1); data(xmsa_db_humangem)
tables <- list(
  pa_human = list(pa = pa_human[, 1:5], db = xmsa_db_pa_human),
  pa_human_flag1 = list(pa = pa_human[pa_human$flag == 1, 1:5], db = xmsa_db_pa_human_flag1),
  humangem = list(pa = pa_humangem_full, db = xmsa_db_humangem))
if (!all(tabs %in% names(tables))) stop("unknown table: ", paste(setdiff(tabs, names(tables)), collapse = ", "))

res <- if (grepl("\\.csv$", results_file)) utils::read.csv(results_file) else utils::read.delim(results_file)
if (!all(c("feature_id", "mode", "p") %in% names(res))) stop(results_file, " needs columns feature_id, mode, p")
modes <- paste0(lc_column, c("pos", "neg"))
intensity <- NULL; batch <- NULL
if (nzchar(intensity_file)) {
  it <- read_tab(intensity_file)
  if (!all(c("feature_id", "mode") %in% names(it))) stop(intensity_file, " needs columns feature_id, mode and one column per sample")
  intensity <- as.matrix(it[, setdiff(names(it), c("feature_id", "mode"))]); rownames(intensity) <- paste(it$mode, it$feature_id)
  if (nzchar(batch_file)) {
    bt <- read_tab(batch_file)
    if (!all(c("sample", "batch") %in% names(bt))) stop(batch_file, " needs columns sample and batch")
    if (!all(colnames(intensity) %in% bt$sample)) stop(sum(!colnames(intensity) %in% bt$sample), " intensity columns are not in the sample column of ", batch_file)
    batch <- bt$batch[match(colnames(intensity), bt$sample)]
  }
  cat("intensity table:", nrow(intensity), "features x", ncol(intensity), "samples | batches", if (is.null(batch)) 1 else length(unique(batch)), "\n")
} else cat("no intensity table: metapone_null() not run; the permutation p-values below are too small when features are correlated\n")
cat("metapone", as.character(packageVersion("metapone")), "| CLUES.xMSannotator", as.character(packageVersion("CLUES.xMSannotator")), "\n")
cat("results:", nrow(res), "features |", paste(names(table(res$mode)), table(res$mode), collapse = ", "), "\n")

st <- list()
for (md in modes) {
  if (!md %in% res$mode) { cat(md, ": no results, skipped\n"); next }
  st[[md]] <- read_step1_tables(step1_dir, study_id, md, mapfile_dir)
  cat(md, ": peak table", nrow(st[[md]]$peak_table), "features in", length(unique(st[[md]]$feature_groups$group)), "groups\n")
}

for (tn in tabs) {
  tb <- tables[[tn]]; od <- file.path(out_dir, tn); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  cat("\n==", tn, ": pathways", length(unique(tb$pa[, 2])), "| compounds in database", nrow(tb$db), "\n")
  mt <- list()
  for (md in names(st)) {
    ch <- sub(".*(pos|neg)$", "\\1", md); t0 <- Sys.time()
    an <- annotate_pathway_features(st[[md]]$peak_table, st[[md]]$feature_groups, tb$db, ch,
                                    outloc = file.path(od, paste0(md, "_intermediate")), n_workers = n_cores)
    data.table::fwrite(an, file.path(od, paste0(md, "_xMSannotator_Stage4b.tsv")), sep = "\t")
    m <- pathway_matches(an, res[res$mode == md, ], mode = md, min.conf = min_conf)
    cat(sprintf("  %s: %.1f min | annotation rows %d | matches %d (isotope rows %d) on %d features | features not in results %d\n",
                md, as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(an), nrow(m), sum(m$isotope),
                length(unique(m$feature_id)), attr(m, "dropped_not_in_results")))
    mt[[md]] <- m
  }
  m <- do.call(rbind, mt); rownames(m) <- NULL
  data.table::fwrite(m, file.path(od, "matches.tsv"), sep = "\t")
  set.seed(seed)
  r <- metapone_matched(m, tb$pa, p.threshold = p_thr, n.permu = n_permu, min.mapped = 3)
  if (!is(r, "metaponeResult")) { cat("  no result\n"); next }
  pt <- ptable(r); pt <- data.frame(pathway = rownames(pt), pt, check.names = FALSE)
  pt <- pt[order(pt$p_value, -pt$n_significant_metabolites), ]
  utils::write.csv(pt, file.path(od, "pathway_results.csv"), row.names = FALSE)
  cat(sprintf("  pathways with >= 3 mapped compounds %d | p < 0.05 %d | BH < 0.05 %d | BH < 0.2 %d\n", sum(pt$n_mapped_ids >= 3),
              sum(pt$p_value < 0.05 & pt$n_mapped_ids >= 3), sum(pt$adjust.p < 0.05, na.rm = TRUE), sum(pt$adjust.p < 0.2, na.rm = TRUE)))
  if (!is.null(intensity)) {
    e <- metapone_null(m, tb$pa, intensity, batch = batch, p.threshold = p_thr, n.null = n_null, seed = seed)
    utils::write.csv(e, file.path(od, "pathway_results_null.csv"), row.names = FALSE)
    cat(sprintf("  metapone_null: pathways with >= 5 mapped compounds %d | p < 0.05 %d (%.1f expected by chance) | no BH\n",
                nrow(e), sum(e$p_value < 0.05), attr(e, "info")$expected_p05_by_chance))
  }
  writeLines(c(paste("date:", format(Sys.time())), paste("metapone:", packageVersion("metapone")),
               paste("CLUES.xMSannotator:", packageVersion("CLUES.xMSannotator")), paste("step1_dir:", step1_dir),
               paste("study_id:", study_id), paste("results:", results_file), paste("table:", tn),
               paste("p.threshold:", p_thr), paste("n.permu:", n_permu), paste("min.conf:", min_conf),
               paste("seed:", seed), "min.mapped (BH set): 3",
               paste("intensity:", if (nzchar(intensity_file)) intensity_file else "none"), paste("batch:", if (nzchar(batch_file)) batch_file else "none"),
               paste("n.null:", if (nzchar(intensity_file)) n_null else "not run"), "metapone_null min.mapped: 5, fractional.count.power: 1"), file.path(od, "run_info.txt"))
}
