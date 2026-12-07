#!/usr/bin/env Rscript
# rule_coverage.R -- how often each structure rule decides, across runs. Reads the stats file of each run folder
# and counts the elements by their "reason" (the rule that accepted or rejected them), with the element names in
# a reason replaced by <element> (and the class in "DNA: <class> ends and TSD"). A rule that decides in one run only, or for a handful of elements, is a rule to
# look at before trusting it on other genomes.
#
#   Rscript scripts/rule_coverage.R [-o table.tsv] <run folder> [<run folder> ...]
#
# Prints the table (one row per reason, one column per run, then the number of runs where it decides and the
# total) and, with -o, writes it as TSV.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
out <- NULL
if (length(args) >= 2 && args[1] == "-o") { out <- args[2]; args <- args[-(1:2)] }
if (length(args) == 0 || args[1] %in% c("-h", "--help")) {
  cat("Usage: rule_coverage.R [-o table.tsv] <run folder> [<run folder> ...]\n", file = stderr())
  quit(status = 1)
}
tab <- rbindlist(lapply(args, function(d) {
  f <- list.files(d, "-pantera-final\\.stats\\.tsv$", full.names = TRUE)
  if (length(f) != 1) stop(d, ": expected one *-pantera-final.stats.tsv, found ", length(f))
  s <- fread(f, sep = "\t", quote = "", select = c("name", "pass", "reason"))
  # element names (<class>_<n>-<lib>#<class>) inside a reason
  s[, .(run = basename(normalizePath(d)), pass, reason = sub("^DNA: [^ ]+ ends and TSD", "DNA: <class> ends and TSD",
                                                             gsub("[^ ,;]+#[^ ,;]+", "<element>", reason)))]
}))
runs <- unique(tab$run)
w <- dcast(tab, pass + reason ~ run, value.var = "reason", fun.aggregate = length)
setcolorder(w, c("pass", "reason", runs))
w[, runs_deciding := rowSums(.SD > 0), .SDcols = runs]
w[, total := rowSums(.SD), .SDcols = runs]
setorder(w, -pass, -total)
if (!is.null(out)) fwrite(w, out, sep = "\t")
options(width = 250)
print(w, nrows = nrow(w), row.names = FALSE)
cat(sprintf("\n%d reasons in %d runs; %d decide in one run only; %d decide for fewer than 5 elements in all\n",
            nrow(w), length(runs), sum(w$runs_deciding == 1), sum(w$total < 5)))
