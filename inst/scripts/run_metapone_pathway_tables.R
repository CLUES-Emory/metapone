# Run metapone with each pathway table in this package and compare what each one gives.
#
# Usage: Rscript run_metapone_pathway_tables.R [out_dir] [n.permu] [workers]
#   out_dir  folder for the result tables (default "metapone_pathway_tables")
#   n.permu  permutations per run (default 1000; use >= 5000 for final results)
#   workers  parallel workers (default 4; Windows runs serially)
# The script uses the package example data (pos + neg). For your own data, replace `dat` and `type` below with your
# feature tables: one data frame per ion mode, columns in this order: m/z, retention time, p-value, statistic.
#
# Pathway tables (see ?pa, ?pa_human, ?pa_humangem):
#   pa              metapone's built-in table, SMPDB + mummichog pathways (372 pathways)
#   pa_human_flag1  pa_human with flag == 1: pa without 74 plant, microbial and environmental pathways (298)
#   pa_humangem     Human-GEM 2.2.0 subsystems (110)
#
# For each table, the m/z table is hmdbCompMZ limited to that table's HMDB IDs. For `pa` this is the same as the
# shipped hmdbCompMZ.metapone. A feature then only competes between metabolites that are in the pathway table.
#
# Output per table: <out_dir>/<table>_ptable.csv = ptable() plus
#   n_mapped_ids  number of HMDB IDs matched by at least one feature (the ptable columns n_significant_metabolites
#                 and n_mapped_metabolites are sums of feature weights, not counts)
#   BH_min3       Benjamini-Hochberg over pathways with n_mapped_ids >= 3 (NA for the others). metapone's own
#                 adjust.p leaves out pathways with p = 1 and keeps pathways matched by one feature.
# and <out_dir>/summary.csv, one row per table.

suppressMessages({library(metapone); library(BiocParallel)})
a <- commandArgs(TRUE)
out_dir <- if (length(a) >= 1) a[1] else "metapone_pathway_tables"
n_permu <- if (length(a) >= 2) as.integer(a[2]) else 1000L
workers <- if (length(a) >= 3) as.integer(a[3]) else 4L
min_mapped <- 3L
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
register(if (.Platform$OS.type == "windows" || workers < 2) SerialParam(RNGseed = 1)
         else MulticoreParam(workers = workers, RNGseed = 1))

data(pos); data(neg); data(hmdbCompMZ); data(pa); data(pa_human); data(pa_humangem)
dat <- list(pos, neg)
type <- list("pos", "neg")

tables <- list(pa = pa,
               pa_human_flag1 = pa_human[pa_human$flag == 1, ],
               pa_humangem = pa_humangem)

cat("metapone", as.character(packageVersion("metapone")), "| n.permu", n_permu, "| workers", workers,
    "| features:", paste(sapply(dat, nrow), unlist(type), collapse = " + "), "\n")

summ <- list()
for (nm in names(tables)) {
  p <- tables[[nm]]
  mz <- hmdbCompMZ[hmdbCompMZ$HMDB_ID %in% p$HMDB.ID, ]
  t0 <- Sys.time()
  r <- suppressWarnings(metapone(dat, type, p, hmdbCompMZ = mz, n.permu = n_permu))
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  x <- ptable(r)
  ids <- strsplit(ifelse(is.na(x$mapped_metabolites), "", x$mapped_metabolites), ",")
  x$n_mapped_ids <- lengths(ids)
  k <- x$n_mapped_ids >= min_mapped
  x$BH_min3 <- NA_real_
  x$BH_min3[k] <- p.adjust(x$p_value[k], method = "BH")
  x <- x[order(x$p_value, -x$n_mapped_ids), ]
  write.csv(data.frame(pathway = rownames(x), x, check.names = FALSE), file.path(out_dir, paste0(nm, "_ptable.csv")),
            row.names = FALSE)

  s <- data.frame(table = nm,
                  pathways = length(unique(p$pathway.name)),
                  metabolites = length(unique(p$HMDB.ID)),
                  metabolites_with_mz = length(unique(mz$HMDB_ID)),
                  metabolites_matched = length(unique(unlist(ids))),
                  pathways_mapped_ge1 = sum(x$n_mapped_ids >= 1),
                  pathways_mapped_ge3 = sum(k),
                  p_lt_0.05_ge3 = sum(k & x$p_value < 0.05),
                  BH_min3_lt_0.2 = sum(x$BH_min3 < 0.2, na.rm = TRUE),
                  BH_min3_lt_0.05 = sum(x$BH_min3 < 0.05, na.rm = TRUE),
                  minutes = round(mins, 1))
  summ[[nm]] <- s
  cat("\n==", nm, "\n"); print(s[, -1], row.names = FALSE)
  top <- x[k, ][seq_len(min(10, sum(k))), ]
  cat("top pathways with >=", min_mapped, "mapped metabolites:\n")
  print(data.frame(pathway = substr(rownames(top), 1, 55), p = top$p_value, BH_min3 = signif(top$BH_min3, 2),
                   sig_weight = round(top$n_significant_metabolites, 2), mapped_ids = top$n_mapped_ids,
                   size = top$n_metabolites), row.names = FALSE)
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
cat("\n== summary (", file.path(out_dir, "summary.csv"), ")\n"); print(summ, row.names = FALSE)
