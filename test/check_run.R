#!/usr/bin/env Rscript
# check_run.R -- checks the outputs of a panteraGA run against the genomes it was made from. It tests what the
# run says about positions, with no reference to an earlier run:
#   copies       every copy of <lib>-pantera-copies.tsv, read from the genome at its coordinates and strand, is
#                on the strand of its family's consensus (shared 12-mers, forward against reverse complement);
#                the copies of a family's own cluster that span the whole consensus start and end as it does
#   annotations  (run made with -A) annotations/<genome>.bed is the copies file split by genome
#   alignments   the "consensus" row of each alignment, without gaps, is the consensus in the library
#   domains      the domains of <lib>-pantera-domains.tsv are inside their element, and those found in an open
#                reading frame are open at their coordinates
#   Dfam export  (-s) every row of the Stockholm file is the genome sequence at the coordinates in its name
#
#   Rscript test/check_run.R -i <run folder> -g <genomes list> [-s <file.stk> [-a <accessions.tsv>]]
#
# The genomes list is the one given to panteraGA (-g). Exit status 1 if a check fails. The limits are below:
# strands and exported rows must be right for all but a few palindromic elements; ends and frames vary with the
# biology (ragged LINE 5' ends, polyA tails, pseudogenes), so their limits are loose and the figures are printed.
suppressPackageStartupMessages({
  library(data.table)
  library(stringi)
  library(getopt)
})
MIN_STRAND  <- 0.98   # copies on the strand of their consensus
MIN_ENDS    <- 0.85   # full-length copies of the own cluster whose ends match the consensus
MIN_FRAME   <- 1      # domains of open reading frames with no stop codon in frame
MIN_ROWS    <- 1      # exported rows equal to the genome
END_LEN     <- 15L    # bases compared at each end
END_MISMATCH <- 6L    # mismatches allowed over both ends

spec <- matrix(c(
  "input",      "i", 1, "character", "panteraGA output folder [required]",
  "genomes",    "g", 1, "character", "Genomes list given to panteraGA [required]",
  "lib_name",   "b", 1, "character", "Library name [autodetected]",
  "stk",        "s", 1, "character", "Stockholm file of pantera_dfam_export.R to check [none]",
  "accessions", "a", 1, "character", "TSV given to pantera_dfam_export.R -a: genome file <tab> accession [from GCA_/GCF_ file names]",
  "help",       "h", 0, "logical",   "This help"
), byrow = TRUE, ncol = 5)
opt <- getopt(spec)
if (!is.null(opt$help) || is.null(opt$input) || is.null(opt$genomes)) {
  cat(getopt(spec, usage = TRUE, command = "check_run.R"), file = stderr())
  quit(status = if (is.null(opt$help)) 1 else 0)
}
inp <- opt$input
if (is.null(opt$lib_name)) {
  fas <- list.files(inp, "-pantera-final\\.fa$")
  if (length(fas) != 1) stop("cannot autodetect the library name; use -b")
  opt$lib_name <- sub("-pantera-final\\.fa$", "", fas)
}
lib <- opt$lib_name
p <- function(...) file.path(inp, paste0(lib, ...))

read_fasta <- function(f) {
  x <- (if (grepl("\\.gz$", f)) fread(cmd = paste("gzip -dc", shQuote(f)), header = FALSE, sep = "\n", col.names = "l")
        else fread(f, header = FALSE, sep = "\n", col.names = "l"))$l
  h <- startsWith(x, ">")
  s <- tapply(x[!h], cumsum(h)[!h], paste, collapse = "")
  setNames(toupper(as.character(s)), sub(" .*", "", sub("^>", "", x[h]))[as.integer(names(s))])
}
rc <- function(x) stri_reverse(chartr("ACGTN", "TGCAN", x))
kmers <- function(s, k = 12L) if (nchar(s) < k) character() else unique(stri_sub(s, seq_len(nchar(s) - k + 1L), length = k))
results <- list()
report <- function(check, ok, total, limit, note = "") {
  frac <- if (total > 0) ok / total else 1
  pass <- frac >= limit
  cat(sprintf("%-4s %-12s %d of %d (%.1f%%, at least %.0f%% needed)%s\n", if (pass) "ok" else "FAIL", check, ok, total,
              100 * frac, 100 * limit, if (nzchar(note)) paste0("  ", note) else ""))
  results[[length(results) + 1]] <<- pass
}

gl <- trimws(readLines(opt$genomes)); gl <- gl[nzchar(gl)]
cat("Reading", length(gl), "genomes\n")
genomes <- setNames(lapply(gl, read_fasta), basename(gl))
cons <- c(read_fasta(p("-pantera-final.fa")),
          if (file.exists(p("-pantera-rejected.fa")) && file.size(p("-pantera-rejected.fa")) > 0) read_fasta(p("-pantera-rejected.fa")))
# names keep everything after ">" up to the first space: element names have none
piece <- function(genome, contig, start, end, strand) {
  s <- stri_sub(genomes[[genome]][[contig]], start + 1L, end)
  if (strand == "-") rc(s) else s
}

## copies
cp <- fread(p("-pantera-copies.tsv"), sep = "\t", quote = "")
if (nrow(cp)) {
  st <- vapply(seq_len(nrow(cp)), function(i) {
    s <- piece(cp$genome[i], cp$contig[i], cp$start[i], cp$end[i], cp$strand[i])
    k <- kmers(s); cs <- cons[[cp$family[i]]]
    fw <- sum(k %chin% kmers(cs)); rv <- sum(k %chin% kmers(rc(cs)))
    full <- cp$relation[i] == "self" && !is.na(cp$cons_start[i]) && cp$cons_start[i] == 1 && cp$cons_end[i] == nchar(cs)
    ends <- if (!full) NA else {
      a <- stri_sub(s, 1, END_LEN) ; b <- stri_sub(cs, 1, END_LEN)
      c2 <- stri_sub(s, -END_LEN) ; d <- stri_sub(cs, -END_LEN)
      mm <- sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]]) + sum(strsplit(c2, "")[[1]] != strsplit(d, "")[[1]])
      mm <= END_MISMATCH
    }
    c(fw >= rv, ends)
  }, c(TRUE, NA))
  report("copies", sum(st[1, ]), ncol(st), MIN_STRAND, "on the strand of their consensus")
  report("copy ends", sum(st[2, ], na.rm = TRUE), sum(!is.na(st[2, ])), MIN_ENDS, "full-length copies whose ends match the consensus")
  by_rel <- cp[, .N, by = relation][order(-N)]
  cat("     relations:", paste(by_rel$relation, by_rel$N, collapse = ", "), "\n")
} else cat("     no copies\n")

## annotations
if (dir.exists(file.path(inp, "annotations"))) {
  beds <- list.files(file.path(inp, "annotations"), "\\.bed$", full.names = TRUE)
  bed <- rbindlist(lapply(beds[file.size(beds) > 0], function(f)
    fread(f, header = FALSE, sep = "\t", quote = "")[, genome := sub("\\.bed$", "", basename(f))]))
  found <- if (nrow(bed)) sum(paste(sub("\\.(fa|fasta|fna)$", "", sub("\\.gz$", "", cp$genome), ignore.case = TRUE),
                                    cp$contig, cp$start, cp$end, cp$family, cp$strand) %chin%
                              paste(bed$genome, bed$V1, bed$V2, bed$V3, bed$V4, bed$V6)) else 0L
  report("annotations", if (nrow(bed) == nrow(cp)) found else 0L, nrow(cp), 1, paste(nrow(bed), "rows in", length(beds), "files, equal to the copies"))
  # GFF3: every copy, and for each empty site it names (empty_site) a site feature of that genome that names it back
  gffs <- list.files(file.path(inp, "annotations"), "\\.gff3$", full.names = TRUE)
  gf <- rbindlist(lapply(gffs, function(f) {
    l <- readLines(f); l <- l[!startsWith(l, "#")]
    if (!length(l)) return(NULL)
    x <- as.data.table(tstrsplit(l, "\t", fixed = TRUE))[, .(contig = V1, type = V3, start = V4, end = V5, attr = V9)]
    x[, genome := sub("\\.gff3$", "", basename(f))]
  }))
  at <- function(a, key) { o <- rep("", length(a)); h <- grepl(paste0("(^|;)", key, "="), a)
    o[h] <- sub(";.*", "", sub(paste0("^(.*;)?", key, "="), "", a[h])); o }
  if (nrow(gf)) {
    bn <- function(g) sub("\\.(fa|fasta|fna)$", "", sub("\\.gz$", "", g), ignore.case = TRUE)
    gfile <- unique(cp$genome)
    gf[, key := paste0(gfile[match(genome, bn(gfile))], ":", contig, ":", start, "-", end)]
    cpy <- gf[type == "dispersed_repeat"]; st <- gf[type == "insertion_site"]
    sites <- strsplit(at(cpy$attr, "empty_site"), ",", fixed = TRUE)
    links <- data.table(self = rep(cpy$key, lengths(sites)), site = unlist(sites))
    back <- strsplit(at(st$attr, "present_at"), ",", fixed = TRUE)
    k <- match(links$site, st$key)
    ok <- !is.na(k) & mapply(function(x, i) !is.na(i) && x %in% back[[i]], links$self, k)
    report("gff3", if (nrow(cpy) == nrow(cp)) sum(ok) else 0L, nrow(links), 1,
           paste(nrow(cpy), "copies,", nrow(st), "empty sites; each copy's empty site names the copy back"))
  }
}

## alignments
st <- fread(p("-pantera-final.stats.tsv"), sep = "\t", quote = "")
ok <- 0L; tot <- 0L
for (nm in st$name) {
  f <- file.path(inp, "alignments", paste0(make.names(nm), ".fa"))
  if (!file.exists(f)) next
  a <- read_fasta(f)
  tot <- tot + 1L
  if ("consensus" %in% names(a) && gsub("-", "", a[["consensus"]]) == cons[[nm]]) ok <- ok + 1L
}
report("alignments", ok, tot, 1, "consensus row equal to the library")

## domains
# A domain found in an open reading frame ("orf") must be open at its coordinates. One found by aligning a protein
# to the consensus (miniprot) can cross a frameshift or a stop codon of a degraded copy, so those are only counted.
fd <- p("-pantera-domains.tsv")
if (file.exists(fd)) {
  d <- fread(fd, sep = "\t", quote = "")
  if (nrow(d)) {
    open <- vapply(seq_len(nrow(d)), function(i) {
      s <- stri_sub(cons[[d$name[i]]], d$start[i], d$end[i])
      if (d$strand[i] == "-") s <- rc(s)
      nchar(s) %% 3 == 0 && !any(stri_sub(s, seq.int(1L, nchar(s) - 2L, by = 3L), length = 3L) %chin% c("TAA", "TAG", "TGA"))
    }, TRUE)
    inside <- d$start >= 1 & d$end <= nchar(cons[d$name]) & d$start < d$end
    orf <- d$product == "orf"
    report("domains", sum(inside), length(inside), 1, "inside their element")
    if (any(orf)) report("domain ORFs", sum(open[orf]), sum(orf), MIN_FRAME, "domains of open reading frames, open at their coordinates")
    if (any(!orf)) cat(sprintf("     %d of %d domains of protein alignments have no frameshift or stop codon\n", sum(open[!orf]), sum(!orf)))
  }
}

## Dfam export
if (!is.null(opt$stk)) {
  acc <- setNames(names(genomes), ifelse(grepl("^GC[AF]_[0-9]+\\.[0-9]+", names(genomes)),
                                         sub("^(GC[AF]_[0-9]+\\.[0-9]+).*", "\\1", names(genomes)), names(genomes)))
  if (!is.null(opt$accessions)) {
    a <- fread(opt$accessions, header = FALSE, sep = "\t")
    acc <- setNames(basename(a$V1), a$V2)
  }
  l <- readLines(opt$stk)
  l <- l[nzchar(l) & !startsWith(l, "#") & l != "//"]
  f <- stri_split_regex(l, " +", n = 2)
  id <- vapply(f, `[`, "", 1); sq <- gsub(".", "", vapply(f, `[`, "", 2), fixed = TRUE)
  m <- stri_match_first_regex(id, "^([^:]+):(.+):([0-9]+)-([0-9]+)_([+-])$")
  same <- vapply(seq_along(id), function(i) {
    g <- acc[[m[i, 2]]]
    !is.null(g) && identical(piece(g, m[i, 3], as.integer(m[i, 4]) - 1L, as.integer(m[i, 5]), m[i, 6]), sq[i])
  }, TRUE)
  report("Dfam rows", sum(same), length(same), MIN_ROWS, "equal to the genome at their coordinates")
}

failed <- sum(!unlist(results))
cat(if (failed) paste0(failed, " check(s) FAILED\n") else "All checks passed\n")
quit(status = if (failed) 1 else 0)
