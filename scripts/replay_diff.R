#!/usr/bin/env Rscript
# replay_diff.R -- what a rule change does: the elements whose acceptance differs between two replays (-S) of
# one run. Elements are matched by their sequence, since names are numbered again in each replay.
#
#   Rscript scripts/replay_diff.R [-s scores.tsv [-r scored run]] [-o table.tsv] <run folder A (before)> <run folder B (after)>
#
# With -s (scores from scripts/score_library.R) each element carries its category and best family, and the
# summary counts the categories removed and added, and the families left without a full-length element. The
# scores are joined by sequence, through the names of the run that was scored: run A, or the folder given with
# -r when it is another replay of the same run (names are not the same in two replays).
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
scores <- NULL; out <- NULL; scored <- NULL
while (length(args) >= 2 && args[1] %in% c("-s", "-o", "-r")) {
  if (args[1] == "-s") scores <- args[2] else if (args[1] == "-r") scored <- args[2] else out <- args[2]
  args <- args[-(1:2)]
}
if (length(args) != 2) {
  cat("Usage: replay_diff.R [-s scores.tsv [-r scored run]] [-o table.tsv] <run folder A> <run folder B>\n", file = stderr())
  quit(status = 1)
}
one_file <- function(run, pat) {
  f <- list.files(run, pat, full.names = TRUE)
  if (length(f) != 1) stop(run, ": expected one file matching ", pat, ", found ", length(f))
  f
}
read_fasta <- function(f) {
  l <- readLines(f)
  l <- l[nzchar(l)]
  h <- startsWith(l, ">")
  s <- data.table(id = cumsum(h)[!h], x = l[!h])[, .(seq = paste(x, collapse = "")), by = id]
  merge(data.table(id = seq_len(sum(h)), name = sub("[ \t].*", "", sub("^>", "", l[h]))), s, by = "id")[, id := NULL][]
}
load_run <- function(run) {
  st <- fread(one_file(run, "-pantera-final\\.stats\\.tsv$"), sep = "\t", quote = "",
              select = c("name", "TE_len", "pass", "reason", "loci"))
  fa <- rbind(read_fasta(one_file(run, "-pantera-final\\.fa$")), read_fasta(one_file(run, "-pantera-rejected\\.fa$")))
  merge(st, fa, by = "name")
}
a <- load_run(args[1]); b <- load_run(args[2])
if (anyDuplicated(a$seq) || anyDuplicated(b$seq)) stop("two elements of a run have the same sequence")
m <- merge(a, b, by = "seq", all = TRUE, suffixes = c(".a", ".b"))
if (anyNA(m$name.a) || anyNA(m$name.b)) stop("the two folders do not hold the same elements: not replays of one run")
short <- function(x) gsub("[^ ,;]+#[^ ,;]+", "<element>", x)
ch <- m[pass.a != pass.b, .(seq, name = name.a, len = TE_len.a, loci = loci.a, change = fifelse(pass.a, "removed", "added"),
                            reason_before = reason.a, reason_after = reason.b)]
if (!is.null(scores)) {
  sc <- fread(scores, sep = "\t", quote = "", select = c("name", "len", "cat", "best"))
  sr <- if (is.null(scored)) a[, .(name, seq)] else load_run(scored)[, .(name, seq)]
  sc <- merge(sc, sr, by = "name", all.x = TRUE)
  # names are numbered again in each replay: scores of another replay would be joined to the wrong elements
  if (anyNA(sc$seq) || any(sc$len != nchar(sc$seq)) || !all(m$seq %in% sc$seq))
    stop("the scores are not of ", if (is.null(scored)) "run A (give the folder of the run that was scored with -r)"
         else scored)
  sc <- sc[, .(seq, cat, best)]
  ch <- merge(ch, sc, by = "seq", all.x = TRUE)
}
ch[, seq := NULL]
setorder(ch, change, -len)
if (!is.null(out)) fwrite(ch, out, sep = "\t")
cat(sprintf("Accepted: %d before, %d after (%d removed, %d added); %d elements with another reason, same acceptance\n",
            sum(m$pass.a), sum(m$pass.b), sum(ch$change == "removed"), sum(ch$change == "added"),
            m[pass.a == pass.b & short(reason.a) != short(reason.b), .N]))
options(width = 250)
if (nrow(ch) > 0) {
  cat("\nBy rule before and after:\n")
  print(ch[, .N, by = .(change, before = short(reason_before), after = short(reason_after))][order(change, -N)],
        row.names = FALSE)
}
if (!is.null(scores) && nrow(ch) > 0) {
  cat("\nBy category:\n")
  print(dcast(ch, cat ~ change, value.var = "name", fun.aggregate = length), row.names = FALSE)
  m2 <- merge(m[, .(seq, pass.a, pass.b)], sc, by = "seq")
  lost <- setdiff(m2[pass.a & cat == "full-length", unique(best)], m2[pass.b & cat == "full-length", unique(best)])
  cat(sprintf("\nFamilies full-length among the accepted: %d before, %d after%s\n",
              m2[pass.a & cat == "full-length", uniqueN(best)], m2[pass.b & cat == "full-length", uniqueN(best)],
              if (length(lost)) paste0("; lost: ", paste(sort(lost), collapse = ", ")) else ""))
  full <- ch[change == "removed" & cat == "full-length"]
  if (nrow(full) > 0) { cat("\nFull-length elements removed:\n"); print(full[, .(name, len, loci, best, reason_after)], row.names = FALSE) }
}
