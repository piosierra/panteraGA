#!/usr/bin/env Rscript
# score_library.R -- scores the elements of a run against a curated library of the species. Every element of the
# run (accepted and rejected) is compared with the library (blastn) and given the family it matches best and one
# category:
#
#   full-length                    the family is covered over 90% and at most 10% of the element is something else
#   fragment or variant            at least 80% of the element is the family, which is not covered over 90%
#   full-length + other sequence   the family is covered over 90%, with more than 10% of the element unmatched
#   piece + other sequence         less than 80% of the element is the family, the rest unmatched
#   mosaic (two or more families)  other families cover, outside the best one, 10% of the element or 300 bp
#   diverged relative only         matches below 80% identity only, over half of the element
#   no match
#
#   Rscript scripts/score_library.R [--split-ltr] [-o prefix] <run folder> <library.fa>
#
# The library headers are ">name#class", ">name<tab>class<tab>species" or those of Dfam (">accession name"). With
# --split-ltr the internal part and the LTR of an element given as two entries (X_I and X_LTR, X-I and X-LTR,
# Gypsy1-I_DM and Gypsy1-LTR_DM; or, as in RepeatMasker, RLTR10-int and RLTR10) are one family, and an element is
# full-length only with the LTR at both ends.
# Only matches of 80% identity and 50 bp count. Writes <prefix>.scores.tsv (one row per element) and prints the
# categories of the accepted elements (by structure rule or by the call alone) and of the rejected ones, and the
# families found full-length. blastn and makeblastdb must be on the PATH. Default prefix: <run folder>/score.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
split_ltr <- "--split-ltr" %in% args
args <- setdiff(args, "--split-ltr")
out <- NULL
if (length(args) >= 2 && args[1] == "-o") { out <- args[2]; args <- args[-(1:2)] }
if (length(args) != 2) {
  cat("Usage: score_library.R [--split-ltr] [-o prefix] <run folder> <library.fa>\n", file = stderr())
  quit(status = 1)
}
run <- args[1]; lib <- args[2]
if (is.null(out)) out <- file.path(run, "score")
min_ident <- 80; min_len <- 50          # matches that count
full_cover <- 0.90; max_extra <- 0.10   # full-length: family covered, element not something else
frag_extra <- 0.20                      # fragment or variant: at most this fraction of the element unmatched
mosaic_frac <- 0.10; mosaic_bp <- 300   # mosaic: other families outside the best one

one_file <- function(pat) {
  f <- list.files(run, pat, full.names = TRUE)
  if (length(f) != 1) stop(run, ": expected one file matching ", pat, ", found ", length(f))
  f
}
read_fasta <- function(f) {             # sequences on one or several lines
  l <- readLines(f)
  l <- l[nzchar(l)]
  h <- startsWith(l, ">")
  id <- cumsum(h)
  s <- data.table(id = id[!h], x = l[!h])[, .(seq = paste(x, collapse = "")), by = id]
  d <- data.table(id = seq_len(sum(h)), header = sub("^>", "", l[h]))
  d <- merge(d, s, by = "id", all.x = TRUE)
  d[is.na(seq), seq := ""]
  d[]
}
# length of the union of intervals
ulen <- function(s, e) {
  if (length(s) == 0) return(0)
  o <- order(s, e); s <- s[o]; e <- e[o]
  prev <- c(0, cummax(e)[-length(e)])
  sum(pmax(0, e - pmax(s - 1, prev)))
}
stats <- fread(one_file("-pantera-final\\.stats\\.tsv$"), sep = "\t", quote = "")
qs <- rbind(read_fasta(one_file("-pantera-final\\.fa$")), read_fasta(one_file("-pantera-rejected\\.fa$")))
qs[, `:=`(name = sub("[ \t].*", "", header), len = nchar(seq), qid = paste0("q", .I))]

ref <- read_fasta(lib)
hp <- strsplit(ref$header, "\t", fixed = TRUE)
field <- function(i) vapply(hp, function(x) if (length(x) >= i) x[i] else NA_character_, "")
ref[, `:=`(name = field(1), class = field(2), species = field(3))]
# Dfam headers (">DF000001340.1 Tx1-9_DR"): the name is the second word
ref[, name := fifelse(grepl("^D[FR][0-9]+(\\.[0-9]+)? +[^ ]", name), sub("^[^ ]+ +([^ ]+).*", "\\1", name), sub(" .*", "", name))]
ref[is.na(class), class := fifelse(grepl("#", name, fixed = TRUE), sub(".*#", "", name), "")]
ref[, name := sub("#.*", "", name)]   # RepeatMasker headers (name#class): the class is not part of the name
ref[is.na(species), species := ""]
ref[, `:=`(family = name, part = "whole", len = nchar(seq), rid = paste0("r", .I))]
if (split_ltr) {
  # the token I, INT, IN, int or LTR between separators (or after a digit: COPIA2I_DM), or LTR as a prefix
  # (LTRMDG3_DM)
  re <- "(?:(?<=[-_])|(?<=[0-9]))(LTR|I|INT|IN|int)(?=$|[-_])"
  m <- regexpr(re, ref$name, perl = TRUE)
  tok <- fifelse(m > 0, substr(ref$name, m, m + attr(m, "match.length") - 1), "")
  ref[m > 0, `:=`(part = fifelse(tok[m > 0] == "LTR", "LTR", "I"),
                  family = gsub("^[-_]+|[-_]+$", "", gsub("[-_]{2,}", "_",
                                paste0(substr(name, 1, m[m > 0] - 1),
                                       substr(name, m[m > 0] + attr(m, "match.length")[m > 0], nchar(name))))))]
  ref[m < 0 & startsWith(name, "LTR") & nchar(name) > 4, `:=`(part = "LTR", family = substr(name, 4, nchar(name)))]
  # RepeatMasker names (RLTR10-int and RLTR10): the entry named as the family of an internal part is its LTR
  ref[part == "whole" & family %in% ref[part == "I", family] & (class == "" | startsWith(class, "LTR")), part := "LTR"]
}
fam <- ref[, .(fam_len = sum(len), class = class[1], species = species[1], has_ltr = any(part == "LTR")), by = family]

tmp <- tempfile("score"); dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE))
writeLines(c(rbind(paste0(">", ref$rid), ref$seq)), file.path(tmp, "ref.fa"))
writeLines(c(rbind(paste0(">", qs$qid), qs$seq)), file.path(tmp, "q.fa"))
for (tool in c("makeblastdb", "blastn")) if (!nzchar(Sys.which(tool))) stop(tool, " not found on the PATH")
system2("makeblastdb", c("-in", file.path(tmp, "ref.fa"), "-dbtype", "nucl", "-out", file.path(tmp, "db")),
        stdout = FALSE)
bst <- system2("blastn", c("-task", "blastn", "-query", file.path(tmp, "q.fa"), "-db", file.path(tmp, "db"),
                           "-evalue", "1e-10", "-dust", "no", "-max_target_seqs", max(5000L, nrow(ref)),
                           "-num_threads", max(1L, parallel::detectCores()),
                           "-outfmt", shQuote("6 qseqid sseqid pident length qstart qend sstart send"),
                           "-out", file.path(tmp, "bl")), stderr = FALSE)
if (bst != 0) stop("blastn failed (exit status ", bst, ")")
bl <- if (file.size(file.path(tmp, "bl")) > 0) {
  fread(file.path(tmp, "bl"), sep = "\t", col.names = c("qid", "rid", "pident", "length", "qs", "qe", "ss", "se"))
} else data.table(qid = character(), rid = character(), pident = numeric(), length = integer(),
                  qs = integer(), qe = integer(), ss = integer(), se = integer())
bl <- bl[length >= min_len]
bl[ss > se, c("ss", "se") := .(se, ss)]
bl[ref, on = "rid", `:=`(family = i.family, part = i.part, rlen = i.len)]
low <- bl[pident < min_ident, .(low_cov = ulen(qs, qe)), by = qid]
bl <- bl[pident >= min_ident]

# per element and family: bases of the element, bases of the family (each entry of the family apart)
qf <- bl[, .(qbases = ulen(qs, qe), ident = sum(pident * (qe - qs + 1)) / sum(qe - qs + 1)), by = .(qid, family)]
rf <- bl[, .(rb = ulen(ss, se)), by = .(qid, family, rid)][, .(rbases = sum(rb)), by = .(qid, family)]
qf <- merge(qf, rf, by = c("qid", "family"))
setorder(qf, qid, -qbases, -ident, family)   # ties: the closer family, then by name
best <- qf[, .SD[1], by = qid]
allcov <- bl[, .(all_bases = ulen(qs, qe)), by = qid]
# other families: their bases outside the best one, the largest first
bl[best, on = "qid", best_family := i.family]
bq <- bl[family == best_family, .(bs = list(qs), be = list(qe)), by = qid]
oth <- bl[family != best_family]
if (nrow(oth) > 0) {
  oth <- merge(oth[, .(os = list(qs), oe = list(qe)), by = .(qid, family)], bq, by = "qid")
  oth[, extra := mapply(function(os, oe, bs, be) ulen(c(os, bs), c(oe, be)) - ulen(bs, be), os, oe, bs, be)]
  oth <- oth[extra > 0][order(qid, -extra, family)]
  oth <- oth[, .(other = paste(head(paste0(family, ":", extra), 4), collapse = ";")), by = qid]
} else oth <- data.table(qid = character(), other = character())
# the LTR at both ends: two separate matches of at least half of an LTR entry, more than 200 bp apart
two <- data.table(qid = character(), two_ltr = logical())
if (bl[family == best_family & part == "LTR", .N] > 0) {
  # gap between the first and the last block
  two <- bl[family == best_family & part == "LTR" & (se - ss + 1) >= 0.5 * rlen, {
    o <- order(qs, qe); s <- qs[o]; e <- qe[o]
    prev <- c(-Inf, cummax(e)[-length(e)]); new <- s > prev + 1
    first_end <- if (sum(new) > 1) max(e[seq_len(which(new)[2] - 1)]) else NA_real_
    .(two_ltr = sum(new) >= 2 && s[max(which(new))] - first_end > 200)
  }, by = qid]
}

res <- merge(qs[, .(qid, name, len)], best, by = "qid", all.x = TRUE)
res <- merge(res, allcov, by = "qid", all.x = TRUE)
res <- merge(res, low, by = "qid", all.x = TRUE)
res <- merge(res, oth, by = "qid", all.x = TRUE)
res <- merge(res, two, by = "qid", all.x = TRUE)
res <- merge(res, fam, by = "family", all.x = TRUE)
res[is.na(low_cov), low_cov := 0]
res[, `:=`(qcov = qbases / len, refcov = rbases / fam_len, other_cov = (all_bases - qbases) / len,
           unmatched = 1 - all_bases / len)]
res[, extra := 1 - qcov]
res[, cat := fcase(
  is.na(family) & low_cov / len >= 0.5, "diverged relative only",
  is.na(family), "no match",
  other_cov * len >= pmax(mosaic_bp, mosaic_frac * len), "mosaic (two or more families)",
  refcov >= full_cover & extra <= max_extra & (!has_ltr | two_ltr %in% TRUE), "full-length",
  refcov >= full_cover & extra <= max_extra, "fragment or variant",       # one LTR missing
  refcov >= full_cover, "full-length + other sequence",
  extra <= frag_extra, "fragment or variant",
  default = "piece + other sequence")]
res <- merge(res, stats[, .(name, accepted = pass, reason, loci, domain_flag = if ("domain_flag" %in% names(stats)) domain_flag else "")],
             by = "name", all.x = TRUE)
res[, reason := gsub("[^ ,;]+#[^ ,;]+", "<element>", reason)]
res[, two_ltr := fifelse(!has_ltr | is.na(has_ltr), "", fifelse(two_ltr %in% TRUE, "yes", "no"))]
setorder(res, -len)
tab <- res[, .(name, len, accepted, reason, loci, domain_flag, cat, best = fifelse(is.na(family), "", family),
               best_class = fifelse(is.na(class), "", class), best_species = fifelse(is.na(species), "", species),
               qcov = round(fifelse(is.na(qcov), 0, qcov), 3), refcov = round(fifelse(is.na(refcov), 0, refcov), 3),
               ident = round(fifelse(is.na(ident), 0, ident), 1), two_ltr,
               other_cov = round(fifelse(is.na(other_cov), 0, other_cov), 3),
               unmatched = round(fifelse(is.na(unmatched), 1, unmatched), 3),
               other = fifelse(is.na(other), "", other))]
fwrite(tab, paste0(out, ".scores.tsv"), sep = "\t")

cats <- c("full-length", "fragment or variant", "full-length + other sequence", "piece + other sequence",
          "mosaic (two or more families)", "diverged relative only", "no match")
tab[, group := fifelse(!accepted, "rejected",
                       fifelse(grepl("protein call|TIR call", reason), "accepted: call alone", "accepted: structure rule"))]
tab[, cat := factor(cat, cats)]
w <- dcast(tab, group ~ cat, value.var = "name", fun.aggregate = length, drop = FALSE)
w[, total := rowSums(.SD), .SDcols = cats]
options(width = 250)
print(w, row.names = FALSE)
full_acc <- tab[accepted & cat == "full-length", .N, by = best]
full_rej <- setdiff(tab[!accepted & cat == "full-length", unique(best)], full_acc$best)
frag <- tab[accepted & cat == "fragment or variant"]
cat(sprintf("\n%d elements, %d accepted; library of %d families (%d entries)\n", nrow(tab), sum(tab$accepted),
            nrow(fam), nrow(ref)))
cat(sprintf("Families full-length among the accepted: %d (%d of them more than once, %d extra elements)\n",
            nrow(full_acc), sum(full_acc$N > 1), sum(full_acc$N - 1)))
cat(sprintf("Families full-length only among the rejected: %d%s\n", length(full_rej),
            if (length(full_rej)) paste0(" (", paste(sort(full_rej), collapse = ", "), ")") else ""))
cat(sprintf("Accepted fragments or variants: %d, %d of a family also accepted full-length\n", nrow(frag),
            sum(frag$best %in% full_acc$best)))
cat("Scores written to ", out, ".scores.tsv\n", sep = "")
