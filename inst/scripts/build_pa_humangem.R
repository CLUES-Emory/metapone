# Build a metapone pathway table (same columns as `pa`) from Human-GEM subsystems. This script made `pa_humangem`.
# Usage: Rscript build_pa_humangem.R <Human-GEM dir> <out .rds>
#   <Human-GEM dir> holds Human-GEM.yml and metabolites.tsv from https://github.com/SysBioChalmers/Human-GEM
#   (model/Human-GEM.yml and model/metabolites.tsv; `pa_humangem` used release 2.2.0). Human-GEM is CC BY 4.0.
# Steps: non-pathway subsystems removed (Transport reactions, Exchange/demand reactions, Isolated, Miscellaneous,
# Pool reactions, Artificial reactions); Drug metabolism kept; all reactions kept (with or without a gene rule); a
# fixed list of 18 cofactors removed by name; compartments merged; metabolites without an HMDB ID dropped; only HMDB
# IDs with an m/z in metapone's hmdbCompMZ kept; subsystems with >= 5 metabolites kept.
# The YAML is read line by line (no YAML package needed); it relies on the layout of Human-GEM.yml 2.x.
suppressMessages(library(metapone))
args <- commandArgs(TRUE); d <- args[1]; out <- args[2]
L <- readLines(file.path(d, "Human-GEM.yml"))
ver <- sub("^  - version: ", "", grep("^  - version: ", L, value = TRUE)[1])
m0 <- grep("^- metabolites:", L); r0 <- grep("^- reactions:", L); g0 <- grep("^- genes:", L)
ML <- L[(m0 + 1):(r0 - 1)]; mi <- grep("^    - id: MAM", ML)
mnames <- data.frame(met = sub("^    - id: (MAM[0-9]+)[a-z]+$", "\\1", ML[mi]), name = sub("^    - name: ", "", ML[mi + 1]))
mnames <- mnames[!duplicated(mnames$met), ]
R <- L[(r0 + 1):(g0 - 1)]
id_i <- grep("^    - id: ", R); rid <- sub("^    - id: ", "", R[id_i]); blk <- findInterval(seq_along(R), id_i)
met_i <- grep("^      - MAM[0-9]+[a-z]+: ", R)
rm <- data.frame(rxn = rid[blk[met_i]], met = sub("^      - (MAM[0-9]+)[a-z]+: .*", "\\1", R[met_i]))
ss_h <- grep("^    - subsystem:", R)
ss <- data.frame(rxn = rid[blk[ss_h + 1]], subsystem = sub("^      - ", "", R[ss_h + 1]))
cat("Human-GEM version", ver, "| reactions", length(rid), "| reactions with subsystem", nrow(ss), "| subsystems", length(unique(ss$subsystem)), "\n")
nonpath <- c("Transport reactions", "Exchange/demand reactions", "Isolated", "Miscellaneous", "Pool reactions", "Artificial reactions")
stopifnot(all(nonpath %in% ss$subsystem))
cofactors <- c("H+", "H2O", "ATP", "ADP", "AMP", "Pi", "PPi", "NAD+", "NADH", "NADP+", "NADPH", "FAD", "FADH2", "CoA", "CO2", "O2", "H2O2", "NH3")
cof_ids <- mnames$met[mnames$name %in% cofactors]
cat("cofactor names found:", sum(cofactors %in% mnames$name), "/", length(cofactors), "| IDs:", length(cof_ids), "\n")
x <- unique(merge(rm, ss, by = "rxn")[, c("subsystem", "met")]); cat("subsystem-metabolite pairs:", nrow(x), "\n")
x <- x[!x$subsystem %in% nonpath, ]; cat("after removing", length(nonpath), "non-pathway subsystems:", nrow(x), "\n")
x <- x[!x$met %in% cof_ids, ]; cat("after removing cofactors:", nrow(x), "\n")
M <- read.delim(file.path(d, "metabolites.tsv"), colClasses = "character")
mm <- unique(M[, c("metsNoComp", "metHMDBID", "metKEGGID")]); stopifnot(!anyDuplicated(mm$metsNoComp))
x <- merge(x, mm, by.x = "met", by.y = "metsNoComp")
x <- x[x$metHMDBID != "", ]; cat("with HMDB ID:", nrow(x), "| metabolites", length(unique(x$metHMDBID)), "\n")
data(hmdbCompMZ)
x <- x[x$metHMDBID %in% hmdbCompMZ$HMDB_ID, ]; cat("with m/z in hmdbCompMZ:", nrow(x), "| metabolites", length(unique(x$metHMDBID)), "\n")
x <- unique(x[, c("subsystem", "metHMDBID", "metKEGGID")])
sz <- table(x$subsystem); x <- x[x$subsystem %in% names(sz)[sz >= 5], ]
cat("subsystems with >= 5 metabolites:", length(unique(x$subsystem)), "of", length(sz), "| rows", nrow(x), "| metabolites", length(unique(x$metHMDBID)), "\n")
pa_gem <- data.frame(database = paste("HumanGEM", as.integer(factor(x$subsystem))), pathway.name = x$subsystem,
                     HMDB.ID = x$metHMDBID, KEGG.ID = x$metKEGGID, category = paste0("HumanGEM_", ver), stringsAsFactors = FALSE)
pa_gem <- pa_gem[order(pa_gem$pathway.name, pa_gem$HMDB.ID), ]; rownames(pa_gem) <- NULL
saveRDS(pa_gem, out); cat("written", out, "\n")
