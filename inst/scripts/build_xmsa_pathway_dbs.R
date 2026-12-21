# Build the three xMSannotator compound databases for metapone's pathway tables, each from its own table's IDs only:
#   pa_human (all rows, = metapone pa), pa_human flag 1 (HMDB IDs), Human-GEM 2.2.0 (Human-GEM metabolite IDs, MAM...).
# Also builds pa_humangem_full: Human-GEM subsystems keyed on the Human-GEM metabolite ID (no HMDB ID required).
#
# Formula / mass / charge for an HMDB ID, in this order:
#   1. an entry of the 11 CLUES xMSannotator libraries with the same InChIKey first block (HMDB_Endogenous, KEGG_Human,
#      then the others): same formula, mass and charge as production annotation (e.g. choline C5H14NO+, charge 1);
#   2. HMDB 5.0 formula (primary or secondary accession). A formula with a non-integer ring-and-double-bond count is an
#      ion formula: if metapone's hmdbCompMZ M+H row implies a neutral mass one H lighter, one H is removed (protonated
#      zwitterion, e.g. HMDB 5.0 L-carnitine C7H16NO3); otherwise it is kept as a permanent cation (charge 1);
#   3. pa rows whose HMDB ID is not in HMDB 5.0: KEGG ID -> KEGG_Human library entry;
#   otherwise lost (listed).
# Human-GEM metabolites without an HMDB ID: GEM formula and charge (pH 7.3 form). Neutral formula = formula with H
# changed by -charge; positive charge on a quaternary centre in the SMILES ([N+], [n+], [P+], [S+] without H, more than
# [O-] counter charges) is kept as a permanent cation. Formulas with R/X groups, '*' SMILES or unparsable formulas are
# generic and left out. The rule is checked against step 1/2 formulas for GEM metabolites that have an HMDB ID.
# Usage: Rscript build_xmsa_pathway_dbs.R <metapone rlib> <hmdb5_index.tsv> <Human-GEM dir> <library bundle dir> <out dir>
a <- commandArgs(TRUE)
suppressMessages(library(metapone, lib.loc = a[1]))
hidx <- a[2]; gem_dir <- a[3]; libdir <- a[4]; out <- a[5]
E_MASS <- 0.000548579909; H_MASS <- MetaboCoreUtils::calculateMass("H")
data(pa_human); data(pa_humangem); data(hmdbCompMZ)
blank <- function(x) is.na(x) | trimws(x) %in% c("", "NA")

# ---- element helpers ----
els <- function(f) MetaboCoreUtils::countElements(f)
rdbe <- function(f) vapply(els(f), function(e) { g <- function(s) if (s %in% names(e)) e[[s]] else 0
  1 + g("C") + g("Si") - (g("H") + g("F") + g("Cl") + g("Br") + g("I")) / 2 + (g("N") + g("P")) / 2 }, numeric(1))
add_h <- function(f, n) vapply(seq_along(f), function(i) { e <- els(f[i])[[1]]; e[["H"]] <- (if ("H" %in% names(e)) e[["H"]] else 0) + n[i]
  e <- e[e != 0]; MetaboCoreUtils::pasteElements(e) }, character(1))
fmass <- function(f) unname(MetaboCoreUtils::calculateMass(f))

# ---- 1. library entries by InChIKey first block ----
mf <- as.data.frame(readxl::read_excel(file.path(libdir, list.files(libdir, pattern = "^Compound_Database_Mapfile"))))
ord <- c(grep("HMDB", mf$File_name_out), grep("KEGG", mf$File_name_out)); ord <- c(ord, setdiff(seq_len(nrow(mf)), ord))
lib <- do.call(rbind, lapply(ord, function(i) { x <- as.data.frame(readxl::read_excel(file.path(libdir, mf$DB_name[i])))
  m <- as.data.frame(readxl::read_excel(file.path(libdir, mf$Meta_File[i])))
  kegg <- if ("kegg_id" %in% names(m)) m$kegg_id[match(x$compound_id, m$compound_id)] else NA
  data.frame(key = x$compound_id, formula = x$molecular_formula, mass = as.numeric(x$monoisotopic_mass),
             charge = if ("charge" %in% names(x)) as.integer(x$charge) else 0L, kegg = kegg, library = mf$File_name_out[i]) }))
lib <- lib[!grepl("^HMF_", lib$key), ]
lib_ik <- lib[!duplicated(lib$key), ]
lib_kegg <- lib[!blank(lib$kegg) & grepl("KEGG", lib$library), ]; lib_kegg <- lib_kegg[!duplicated(lib_kegg$kegg), ]
cat("library entries (11 libraries, structure rows):", nrow(lib), "| unique InChIKey first blocks:", nrow(lib_ik), "\n")

# ---- 2. HMDB 5.0 ----
h <- data.table::fread(hidx, data.table = FALSE, na.strings = "", quote = "")
sl <- strsplit(ifelse(is.na(h$secondary_accessions), "", h$secondary_accessions), ";")
sec <- data.frame(id = unlist(sl), acc = rep(h$accession, lengths(sl)))
mh <- hmdbCompMZ[hmdbCompMZ$ion.type == "M+H", ]

resolve_hmdb <- function(ids, kegg_of = NULL) {
  acc <- ifelse(ids %in% h$accession, ids, sec$acc[match(ids, sec$id)]); hi <- h[match(acc, h$accession), ]
  r <- data.frame(compound_id = ids, hmdb5_accession = acc, name = hi$name, inchikey14 = substr(hi$inchikey, 1, 14),
                  molecular_formula = NA_character_, monoisotopic_mass = NA_real_, charge = 0L, source = NA_character_)
  li <- match(r$inchikey14, lib_ik$key); s1 <- !is.na(li)
  r$molecular_formula[s1] <- sub("[+-][0-9]*$", "", lib_ik$formula[li[s1]]); r$monoisotopic_mass[s1] <- lib_ik$mass[li[s1]]
  r$charge[s1] <- lib_ik$charge[li[s1]]; r$source[s1] <- paste("library", lib_ik$library[li[s1]])
  s2 <- !s1 & !blank(hi$chemical_formula) & !is.na(suppressWarnings(fmass(ifelse(blank(hi$chemical_formula), "C", hi$chemical_formula))))
  if (any(s2)) {
    f <- hi$chemical_formula[s2]; rd <- rdbe(f); ion <- abs(rd - round(rd)) > 0.25
    Mimp <- mh$m.z[match(ids[s2], mh$HMDB_ID)] - 1.007276467
    dropH <- ion & !is.na(Mimp) & abs(fmass(f) - H_MASS - Mimp) < 0.002
    f[dropH] <- add_h(f[dropH], rep(-1L, sum(dropH)))
    onium <- vapply(els(f), function(e) any(c("N", "P", "S") %in% names(e)), logical(1))
    perm <- ion & !dropH & onium                       # quaternary N / P / S centre
    rad <- ion & !dropH & !onium                       # odd-electron formula without an onium atom: radical, kept neutral
    r$molecular_formula[s2] <- f; r$charge[s2] <- ifelse(perm, 1L, 0L)
    r$monoisotopic_mass[s2] <- fmass(f) - ifelse(perm, E_MASS, 0)
    r$source[s2] <- ifelse(dropH, "HMDB 5.0, one H removed (protonated formula)", ifelse(perm, "HMDB 5.0, permanent cation", ifelse(rad, "HMDB 5.0, odd-electron formula (radical)", "HMDB 5.0")))
  }
  if (!is.null(kegg_of)) { k <- kegg_of[ids]; s3 <- is.na(r$source) & !blank(k) & k %in% lib_kegg$kegg
    if (any(s3)) { j <- match(k[s3], lib_kegg$kegg); r$molecular_formula[s3] <- sub("[+-][0-9]*$", "", lib_kegg$formula[j])
      r$monoisotopic_mass[s3] <- lib_kegg$mass[j]; r$charge[s3] <- lib_kegg$charge[j]; r$source[s3] <- "KEGG ID -> KEGG_Human library"
      r$name[s3] <- ifelse(blank(r$name[s3]), paste("KEGG", k[s3]), r$name[s3]) } }
  r$source[is.na(r$source)] <- "lost: not in HMDB 5.0 and no usable KEGG entry"
  r
}

# formula with sign for charged compounds, as the libraries write it
signed <- function(f, ch) ifelse(ch == 0, f, paste0(f, ifelse(ch > 0, "+", "-"), ifelse(abs(ch) > 1, abs(ch), "")))
finish <- function(r, label) {
  cat("\n==", label, ": compounds", nrow(r), "\n"); print(table(source = r$source))
  lost <- r[grepl("^lost", r$source), ]; if (nrow(lost)) cat("lost IDs:", paste(lost$compound_id, collapse = ", "), "\n")
  r <- r[!grepl("^lost", r$source), ]
  # consistency: mass vs formula
  chk <- abs(fmass(r$molecular_formula) - ifelse(r$charge != 0, r$charge * E_MASS, 0) - r$monoisotopic_mass)
  cat("formula mass vs monoisotopic_mass: max |diff|", signif(max(chk, na.rm = TRUE), 3), "Da | > 0.001 Da:", sum(chk > 0.001), "\n")
  rd <- rdbe(r$molecular_formula); cat("neutral (charge 0) formulas with non-integer RDBE:", sum(r$charge == 0 & abs(rd - round(rd)) > 0.25), "\n")
  na <- is.na(chk); if (any(na)) { cat("formula mass NA:", sum(na), "\n"); print(r[na, c("compound_id", "name", "molecular_formula")]) }
  r$molecular_formula <- signed(r$molecular_formula, r$charge)
  cat("charge:", paste(names(table(r$charge)), table(r$charge), collapse = ", "), "\n")
  r
}

# ---- pa_human (all) and flag 1 ----
kegg_pa <- tapply(pa_human$KEGG.ID, pa_human$HMDB.ID, function(v) { v <- v[!blank(v)]; if (length(v)) v[1] else NA })
db_all <- finish(resolve_hmdb(unique(pa_human$HMDB.ID), kegg_pa), "pa_human (all rows)")
f1 <- unique(pa_human$HMDB.ID[pa_human$flag == 1])
db_f1 <- db_all[db_all$compound_id %in% f1, ]
cat("\n== pa_human flag 1: IDs in table", length(f1), "| in database", nrow(db_f1), "\n")

# ---- Human-GEM ----
L <- readLines(file.path(gem_dir, "Human-GEM.yml"))
ver <- sub("^  - version: ", "", grep("^  - version: ", L, value = TRUE)[1])
m0 <- grep("^- metabolites:", L); r0 <- grep("^- reactions:", L); g0 <- grep("^- genes:", L)
ML <- L[(m0 + 1):(r0 - 1)]; mi <- grep("^    - id: MAM", ML)
field <- function(tag) { fi <- grep(paste0("^    - ", tag, ": "), ML); v <- rep(NA_character_, length(mi)); v[findInterval(fi, mi)] <- sub(paste0("^    - ", tag, ": "), "", ML[fi]); v }
gm <- data.frame(met = sub("^    - id: (MAM[0-9]+)[a-z]+$", "\\1", ML[mi]), name = sub("^    - name: ", "", ML[mi + 1]),
                 charge = as.numeric(field("charge")), formula = field("formula"))
gm <- gm[!duplicated(gm$met), ]
R <- L[(r0 + 1):(g0 - 1)]
id_i <- grep("^    - id: ", R); rid <- sub("^    - id: ", "", R[id_i]); blk <- findInterval(seq_along(R), id_i)
met_i <- grep("^      - MAM[0-9]+[a-z]+: ", R)
rm <- data.frame(rxn = rid[blk[met_i]], met = sub("^      - (MAM[0-9]+)[a-z]+: .*", "\\1", R[met_i]))
ss_h <- grep("^    - subsystem:", R)
ss <- data.frame(rxn = rid[blk[ss_h + 1]], subsystem = sub("^      - ", "", R[ss_h + 1]))
nonpath <- c("Transport reactions", "Exchange/demand reactions", "Isolated", "Miscellaneous", "Pool reactions", "Artificial reactions")
cofactors <- c("H+", "H2O", "ATP", "ADP", "AMP", "Pi", "PPi", "NAD+", "NADH", "NADP+", "NADPH", "FAD", "FADH2", "CoA", "CO2", "O2", "H2O2", "NH3")
cof_ids <- gm$met[gm$name %in% cofactors]
x <- unique(merge(rm, ss, by = "rxn")[, c("subsystem", "met")])
x <- x[!x$subsystem %in% nonpath & !x$met %in% cof_ids, ]
M <- read.delim(file.path(gem_dir, "metabolites.tsv"), colClasses = "character")
M <- M[!duplicated(M$metsNoComp), c("metsNoComp", "metHMDBID", "metKEGGID", "metChEBIID", "metSmiles")]
g <- merge(gm[gm$met %in% x$met, ], M, by.x = "met", by.y = "metsNoComp", all.x = TRUE)
cat("\n== Human-GEM", ver, ": metabolites in pathway subsystems", nrow(g), "| with HMDB ID", sum(!blank(g$metHMDBID)), "\n")

# HMDB-linked metabolites: same derivation as pa
hr <- resolve_hmdb(unique(g$metHMDBID[!blank(g$metHMDBID)]))
# rule for metabolites without HMDB ID
gen <- blank(g$formula) | grepl("R|X", gsub("Rb|Re|Rh|Ru|Ra|Rn|Xe", "", g$formula)) | grepl("\\*", ifelse(is.na(g$metSmiles), "", g$metSmiles))
okf <- !gen & !is.na(suppressWarnings(vapply(ifelse(gen, "C", g$formula), function(f) tryCatch(fmass(f), error = function(e) NA_real_), numeric(1))))
gen <- gen | !okf
cnt <- function(s, p) lengths(regmatches(s, gregexpr(p, s)))
sm <- ifelse(is.na(g$metSmiles), "", g$metSmiles)
quat <- g$charge > 0 & (cnt(sm, "\\[N\\+\\]|\\[n\\+\\]|\\[P\\+\\]|\\[S\\+\\]|\\[s\\+\\]") > cnt(sm, "\\[O-\\]"))
hcount <- vapply(ifelse(gen, "C", g$formula), function(f) { e <- els(f)[[1]]; if ("H" %in% names(e)) e[["H"]] else 0 }, numeric(1))
quat <- quat | (g$charge > 0 & hcount - g$charge < 0)        # e.g. Fe2+, Na+: no H to remove, kept as charged ions
rule <- data.frame(met = g$met, formula = NA_character_, charge = 0L)
k <- !gen
rule$formula[k] <- ifelse(quat[k], g$formula[k], add_h(g$formula[k], as.integer(-round(g$charge[k]) * !quat[k])))
rule$charge[k] <- ifelse(quat[k], as.integer(round(g$charge[k])), 0L)
# check the rule where an HMDB-derived formula exists
cmp <- data.frame(met = g$met, hmdb = g$metHMDBID, rule = rule$formula, rule_ch = rule$charge)
cmp$ref <- hr$molecular_formula[match(cmp$hmdb, hr$compound_id)]; cmp$ref_ch <- hr$charge[match(cmp$hmdb, hr$compound_id)]
cc <- cmp[!blank(cmp$hmdb) & !is.na(cmp$rule) & !is.na(cmp$ref), ]
same <- mapply(function(a1, b1) isTRUE(all.equal(els(a1)[[1]][sort(names(els(a1)[[1]]))], els(b1)[[1]][sort(names(els(b1)[[1]]))])), cc$rule, cc$ref) & cc$rule_ch == cc$ref_ch
cat("rule check vs HMDB/library formula (GEM metabolites with an HMDB ID and a defined GEM formula): n", nrow(cc), "| same formula and charge", sum(same), sprintf("(%.3f)", mean(same)), "\n")
if (any(!same)) { cat("examples of disagreement:\n"); print(head(data.frame(cc[!same, c("met", "hmdb", "rule", "rule_ch", "ref", "ref_ch")], name = g$name[match(cc$met[!same], g$met)]), 15), row.names = FALSE) }

gdb <- data.frame(compound_id = g$met, name = g$name, hmdb_id = ifelse(blank(g$metHMDBID), NA, g$metHMDBID), kegg_id = ifelse(blank(g$metKEGGID), NA, g$metKEGGID),
                  chebi_id = ifelse(blank(g$metChEBIID), NA, g$metChEBIID), molecular_formula = NA_character_, monoisotopic_mass = NA_real_, charge = 0L, source = NA_character_)
j <- match(g$metHMDBID, hr$compound_id); s <- !is.na(j) & !grepl("^lost", hr$source[j])
gdb$molecular_formula[s] <- hr$molecular_formula[j[s]]; gdb$charge[s] <- hr$charge[j[s]]; gdb$monoisotopic_mass[s] <- hr$monoisotopic_mass[j[s]]
gdb$source[s] <- paste("HMDB ID ->", hr$source[j[s]])
s2 <- !s & !gen
gdb$molecular_formula[s2] <- rule$formula[s2]; gdb$charge[s2] <- rule$charge[s2]
gdb$monoisotopic_mass[s2] <- fmass(rule$formula[s2]) - ifelse(rule$charge[s2] != 0, rule$charge[s2] * E_MASS, 0)
gdb$source[s2] <- ifelse(quat[s2], "Human-GEM formula, permanent cation", "Human-GEM formula, neutralised by charge")
gdb$source[is.na(gdb$source)] <- ifelse(gen[is.na(gdb$source)], "lost: generic (R/X group, '*' SMILES or no formula)", "lost: HMDB ID not resolved")
gdb <- finish(gdb, "Human-GEM (Human-GEM metabolite IDs)")

# pa_humangem_full: subsystems with >= 5 metabolites of the database
xx <- x[x$met %in% gdb$compound_id, ]; sz <- table(xx$subsystem); xx <- xx[xx$subsystem %in% names(sz)[sz >= 5], ]
cr <- gdb[match(xx$met, gdb$compound_id), ]
pa_full <- data.frame(database = paste("HumanGEM", as.integer(factor(xx$subsystem))), pathway.name = xx$subsystem, ID = xx$met,
                      KEGG.ID = cr$kegg_id, category = paste0("HumanGEM_", ver), HMDB.ID = cr$hmdb_id, stringsAsFactors = FALSE)
pa_full <- pa_full[order(pa_full$pathway.name, pa_full$ID), ]; rownames(pa_full) <- NULL
cat("\npa_humangem_full: subsystems with >= 5 metabolites", length(unique(pa_full$pathway.name)), "of", length(sz), "| rows", nrow(pa_full),
    "| metabolites", length(unique(pa_full$ID)), "(with HMDB ID", length(unique(pa_full$ID[!is.na(pa_full$HMDB.ID)])), ")\n")
cat("existing pa_humangem (HMDB-keyed): subsystems", length(unique(pa_humangem$pathway.name)), "| rows", nrow(pa_humangem), "| metabolites", length(unique(pa_humangem$HMDB.ID)), "\n")
gdb_used <- gdb[gdb$compound_id %in% pa_full$ID, ]
cat("Human-GEM database restricted to metabolites of pa_humangem_full:", nrow(gdb_used), "\n")

keep <- c("compound_id", "name", "molecular_formula", "monoisotopic_mass", "charge")
dir.create(out, showWarnings = FALSE)
saveRDS(db_all[, c(keep, "inchikey14")], file.path(out, "xmsa_db_pa_human.rds"))
saveRDS(db_f1[, c(keep, "inchikey14")], file.path(out, "xmsa_db_pa_human_flag1.rds"))
saveRDS(gdb_used[, c(keep, "hmdb_id", "kegg_id", "chebi_id")], file.path(out, "xmsa_db_humangem.rds"))
saveRDS(pa_full, file.path(out, "pa_humangem_full.rds"))
cat("\nwritten:", paste(list.files(out, pattern = "^(xmsa_db_|pa_humangem_full)"), collapse = ", "), "\n")
