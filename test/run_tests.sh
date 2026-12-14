#!/bin/bash
# Runs panteraGA on the two test genomes (about 4 minutes with 2 threads), exports the library for Dfam, checks
# every output against the genomes with test/check_run.R, and checks that the structure rules run alone (-S) on
# the files the run kept give the same library.
#
#   test/run_tests.sh [output folder] [threads]
#
# Uses the panteraGA of this clone with the tools of an installed environment (see scripts/run_dev.sh; PANTERA_ENV
# selects the environment). The output folder (default: a new temporary one) must not exist.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_PREFIX="${PANTERA_ENV:-$HOME/miniconda/envs/pantera}"
OUT="${1:-$(mktemp -d)/run}"
THREADS="${2:-2}"
if [ -e "$OUT" ]; then echo "$OUT exists: give a new folder" >&2; exit 1; fi

cd "$REPO"
# A genome file name with a space must stop the run at the start (its segments would be lost in the clustering)
SP="$(mktemp -d)"
ln -s "$REPO/test/Amel.fa.gz" "$SP/A mel.fa.gz"; ln -s "$REPO/test/Amau.fa.gz" "$SP/Amau.fa.gz"
printf '%s\n' "$SP/A mel.fa.gz" "$SP/Amau.fa.gz" > "$SP/glist"
if scripts/run_dev.sh -g "$SP/glist" -b test -o "$SP/out" -T "$THREADS" 2> "$SP/err"; then
  echo "FAIL a genome file name with a space did not stop the run" >&2; exit 1
fi
if ! grep -q "with spaces or #: 'A mel.fa.gz'" "$SP/err"; then
  echo "FAIL genome file name with a space: the message does not name the file" >&2; cat "$SP/err" >&2; exit 1
fi
echo "ok   genome names a file name with a space stops the run"
rm -rf "$SP"
scripts/run_dev.sh -g test/glist -b test -o "$OUT" -T "$THREADS" -A -P -d
printf 'Amel.fa.gz\tGCA_003254395.2\nAmau.fa.gz\tGCA_000000000.1\n' > "$OUT/accessions.tsv"   # the second is a placeholder
"$ENV_PREFIX/bin/Rscript" scripts/pantera_dfam_export.R -i "$OUT" -u "Test Author" -t "Apis mellifera" -a "$OUT/accessions.tsv" -n
"$ENV_PREFIX/bin/Rscript" test/check_run.R -i "$OUT" -g test/glist -s "$OUT/test-dfam.stk" -a "$OUT/accessions.tsv"
n=$(find "$OUT/plots" -type f 2>/dev/null | wc -l)
if [ "$n" -eq 0 ]; then echo "FAIL no plots in $OUT/plots" >&2; exit 1; fi
echo "ok   plots        $n files"
# The plots of a FASTA library alone (domains searched by the plot script, with the tools and the HMM libraries of
# the environment, as scripts/run_dev.sh sets them)
PATH="$ENV_PREFIX/bin:$PATH" PANTERA_HOME="$(ls -d "$ENV_PREFIX"/share/panteraga-* | head -n 1)" \
  "$ENV_PREFIX/bin/Rscript" scripts/pantera_plot.R -i "$OUT/test-pantera-final.fa" -o "$OUT/plots_fasta" -T "$THREADS" -e 'Gypsy' 2> "$OUT/plots_fasta.log" || { cat "$OUT/plots_fasta.log" >&2; echo "FAIL plots from a FASTA file" >&2; exit 1; }
n=$(find "$OUT/plots_fasta" -type f 2>/dev/null | wc -l)
if [ "$n" -eq 0 ] || grep -q "without domains" "$OUT/plots_fasta.log"; then cat "$OUT/plots_fasta.log" >&2; echo "FAIL plots from a FASTA file: none, or without domains" >&2; exit 1; fi
echo "ok   plots fasta  $n files, domains searched"
# A FASTA library alone (-F): the library of the run, classified again without its copies and TSDs. Every sequence
# must come back, with its name, and nearly all with the class the run gave them.
scripts/run_dev.sh -F "$OUT/test-pantera-final.fa" -b testlib -o "$OUT.lib" -T "$THREADS" -d
"$ENV_PREFIX/bin/Rscript" -e '
  suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
  s <- fread(file.path(a[1], "testlib-classified.stats.tsv"), sep = "\t", quote = "")
  n_in <- sum(startsWith(readLines(a[2]), ">")); n_fa <- sum(startsWith(readLines(file.path(a[1], "testlib-classified.fa")), ">"))
  same <- sum(sub("^[^#]*#", "", s$name) == s$input_class)
  ok <- nrow(s) == n_in && n_fa == n_in && same >= 0.9 * n_in && all(is.na(s$loci)) &&
    setequal(s$name, sub("^>", "", grep("^>", readLines(file.path(a[1], "testlib-classified.fa")), value = TRUE)))
  cat(if (ok) "ok  " else "FAIL", "library -F  ", nrow(s), "of", n_in, "sequences classified,", same, "with the class of the run\n")
  if (!ok) quit(status = 1)' "$OUT.lib" "$OUT/test-pantera-final.fa"
# ... and its rules replay (-S) must give the same files
scripts/run_dev.sh -b testlib -o "$OUT.lib.rules" -T "$THREADS" -S "$OUT.lib"
for f in testlib-classified.stats.tsv testlib-classified.fa testlib-classified.accepted.fa testlib-classified.domains.tsv; do
  if ! cmp -s "$OUT.lib/$f" "$OUT.lib.rules/$f"; then echo "FAIL rules replay of -F: $f differs" >&2; exit 1; fi
done
echo "ok   library -S   4 files equal to those of the -F run"
# The families of a HiRepEat run (-H): test/hirepeat, part of a real output folder. Copies, copies per genome and
# TSD must be those HiRepEat gives.
scripts/run_dev.sh -H test/hirepeat -b testhre -o "$OUT.hre" -T "$THREADS"
"$ENV_PREFIX/bin/Rscript" -e '
  suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
  s <- fread(file.path(a[1], "testhre-classified.stats.tsv"), sep = "\t", quote = "")
  m <- fread("test/hirepeat/all_rounds/genomes_all_rounds_membership.tsv", sep = "\t")
  k <- match(sub("#.*", "", s$name), m$consensus); mem <- strsplit(m$members[k], ",")
  ok <- nrow(s) == nrow(m) && !anyNA(k) && all(s$cluster_size == lengths(mem)) &&
    all(s$Amel == vapply(mem, function(x) sum(endsWith(x, "_Amel")), 0L)) &&
    all(s$Amau == vapply(mem, function(x) sum(endsWith(x, "_Amau")), 0L)) &&
    all(s$TSD_length == as.integer(sub("_.*", "", sub(".*_tsdl", "", s$name)))) &&
    all(startsWith(s$input_class, "LTR")) && all(startsWith(sub("^[^#]*#", "", s$name), "LTR"))
  cat(if (ok) "ok  " else "FAIL", "library -H  ", nrow(s), "families,", sum(s$cluster_size), "copies in 2 genomes,", sum(s$TSD_length > 0), "with a TSD\n")
  if (!ok) quit(status = 1)' "$OUT.hre"
# The structure rules alone, on what the run kept in rules_replay/ (-d), must give the same files
scripts/run_dev.sh -b test -o "$OUT.rules" -T "$THREADS" -S "$OUT"
for f in test-pantera-final.stats.tsv test-pantera-final.fa test-pantera-rejected.fa test-pantera-copies.tsv test-pantera-domains.tsv; do
  if ! cmp -s "$OUT/$f" "$OUT.rules/$f"; then echo "FAIL rules replay: $f differs from the run" >&2; exit 1; fi
done
echo "ok   rules replay 5 files equal to those of the run"
echo "Output kept in $OUT and $OUT.rules"
