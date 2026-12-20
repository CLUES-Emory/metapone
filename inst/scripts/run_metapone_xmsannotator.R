# metapone with CLUES xMSannotator annotation, one pathway database at a time (metapone 1.4.0).
#
# For each pathway table (pa_human = metapone pa, pa_human flag 1, Human-GEM 2.2.0 keyed on Human-GEM metabolite IDs):
#   xMSannotator annotates the Step 1 features (Stage 3 feature groups) against that table's compounds only
#   (xmsa_db_* datasets), the annotation rows become metapone matches (Confidence >= min.conf, isotope rows kept), and
#   metapone's weighted permutation test runs on that table's pathways. Nothing is shared between the tables.
#
# Usage:
#   Rscript run_metapone_xmsannotator.R <step1_dir> <study_id> <lc_column> <mapfile_dir> <results> <out_dir>
#                                       [n_cores] [p.threshold] [n.permu] [min.conf] [tables]
#   step1_dir    folder holding <lc_column>pos/ and <lc_column>neg/ (Step 1 output, e.g. .../2-Data_Extraction/C18)
#   study_id     study ID used in the Step 1 file names
#   lc_column    e.g. C18 or HILIC
#   mapfile_dir  folder with <lc_mode>_sample_mapfile.txt files
#   results      feature-level results (csv or tsv) with columns feature_id, mode (e.g. C18pos / C18neg), p
#   out_dir      output folder (one subfolder per pathway table)
#   n_cores      xMSannotator workers (default 4); p.threshold (0.05); n.permu (1000); min.conf (1);
#   tables       comma list of pa_human, pa_human_flag1, humangem (default all three)
# Outputs per table: <table>/<lc_mode>_xMSannotator_Stage4b.tsv (annotation rows), <table>/matches.tsv,
#   <table>/pathway_results.csv (metapone test; BH over pathways with >= 3 mapped compounds), <table>/run_info.txt.
suppressMessages(library(metapone))
a <- commandArgs(TRUE)
if (length(a) < 6) stop("Usage: Rscript run_metapone_xmsannotator.R <step1_dir> <study_id> <lc_column> <mapfile_dir> <results> <out_dir> [n_cores] [p.threshold] [n.permu] [min.conf] [tables]")
step1_dir <- a[1]; study_id <- a[2]; lc_column <- a[3]; mapfile_dir <- a[4]; results_file <- a[5]; out_dir <- a[6]
n_cores <- if (length(a) >= 7) as.integer(a[7]) else 4L
p_thr <- if (length(a) >= 8) as.numeric(a[8]) else 0.05
n_permu <- if (length(a) >= 9) as.integer(a[9]) else 1000L
min_conf <- if (length(a) >= 10) as.numeric(a[10]) else 1
tabs <- if (length(a) >= 11) strsplit(a[11], ",")[[1]] else c("pa_human", "pa_human_flag1", "humangem")
seed <- 20261217

data(pa_human); data(pa_humangem_full); data(xmsa_db_pa_human); data(xmsa_db_pa_human_flag1); data(xmsa_db_humangem)
tables <- list(
  pa_human = list(pa = pa_human[, 1:5], db = xmsa_db_pa_human),
  pa_human_flag1 = list(pa = pa_human[pa_human$flag == 1, 1:5], db = xmsa_db_pa_human_flag1),
  humangem = list(pa = pa_humangem_full, db = xmsa_db_humangem))
if (!all(tabs %in% names(tables))) stop("unknown table: ", paste(setdiff(tabs, names(tables)), collapse = ", "))

res <- if (grepl("\\.csv$", results_file)) utils::read.csv(results_file) else utils::read.delim(results_file)
if (!all(c("feature_id", "mode", "p") %in% names(res))) stop(results_file, " needs columns feature_id, mode, p")
modes <- paste0(lc_column, c("pos", "neg"))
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
  writeLines(c(paste("date:", format(Sys.time())), paste("metapone:", packageVersion("metapone")),
               paste("CLUES.xMSannotator:", packageVersion("CLUES.xMSannotator")), paste("step1_dir:", step1_dir),
               paste("study_id:", study_id), paste("results:", results_file), paste("table:", tn),
               paste("p.threshold:", p_thr), paste("n.permu:", n_permu), paste("min.conf:", min_conf),
               paste("seed:", seed), "min.mapped (BH set): 3"), file.path(od, "run_info.txt"))
}
