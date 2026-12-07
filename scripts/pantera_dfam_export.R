#!/usr/bin/env Rscript
# pantera_dfam_export.R -- writes a Dfam submission (Stockholm seed alignments) from a finished panteraGA run
# (2.2 or later). Reads the run folder only; changes nothing in it but the output file.
#
# For every accepted element:
#   * its alignment in alignments/ is cut to the element: the columns from the first to the last base of the
#     consensus (the "consensus" row panteraGA writes in each alignment), so the flanks are left out.
#     --columns all (default) keeps every column in between; --columns consensus keeps only the columns where
#     the consensus has a base, so the rows lose the bases they have in other columns (insertions).
#   * rows are the copies of the element's own alignment, named as Dfam asks,
#     accession:sequence:start-end_strand (1-based, both ends included), with the coordinates and strand of
#     <lib>-pantera-copies.tsv. Rows with no base in the consensus columns are left out.
#   * #=GC RF is the consensus on its columns. --consensus pantera (default) writes panteraGA's, the one in the
#     library, with #=GF CT handbuilt: Dfam's word for a consensus that is not the one its own caller gives for
#     the alignment (stk lint then does not compare the two). --consensus dfam has dfam-curator's `stk` call
#     Dfam's own (stk edit --update-consensus), and needs stk; the consensus submitted then differs from the
#     library's. With stk available the file is also checked (stk lint).
#   * Format and fields follow Dfam_Seeds.md of dfam-curator (https://github.com/Dfam-consortium/dfam-curator).
#   * #=GF TD is the TSD motif (Ns of its length when only the length is known) for TSDs in at least -c of the
#     copies; a CC line gives the TSD's length, motif, confidence, p-value and source for every element with one.
#   * #=GF TP is the full path of the class in the Dfam classification (model/dfam_classes.tsv, columns dfam_id
#     and dfam_path of the stats). Non-autonomous elements ("-NA" classes of panteraGA) have the path of their
#     superfamily and a CC line. An accepted element whose class is not in the classification stops the export.
#
# Requires: R >= 4.1, data.table, getopt (all in the pantera environment).

suppressPackageStartupMessages({
  library(data.table)
  library(getopt)
})

spec <- matrix(c(
  "input",        "i", 1, "character", "panteraGA output folder [required]",
  "lib_name",     "b", 1, "character", "Library name (-b of panteraGA) [autodetected]",
  "output",       "o", 1, "character", "Output Stockholm file, or an existing folder to write <lib>-dfam.stk in [<input>/<lib>-dfam.stk]",
  "authors",      "u", 1, "character", "Authors, 'First Last; First Last', optional ORCID:xxxx-xxxx-xxxx-xxxx prefix [required]",
  "taxa",         "t", 1, "character", "NCBI scientific name(s) for OC, ';'-separated [required]",
  "accessions",   "a", 1, "character", "TSV: genome file <tab> assembly accession [derived from GCA_/GCF_ file names]",
  "consensus",    "s", 1, "character", "Consensus in #=GC RF: pantera (panteraGA's) or dfam (called by stk) [pantera]",
  "names",        "m", 0, "logical",   "Write the element names as #=GF ID (the name before '#', 45 characters at most) [no ID]",
  "columns",      "l", 1, "character", "Columns kept between the consensus ends: all, or consensus (only those with a consensus base) [all]",
  "description",  "e", 1, "character", "DE template; {class} and {taxon} are replaced [\"{class} element identified by panteraGA in {taxon}\"]",
  "doi",          "d", 1, "character", "DOI to cite (RN/RD) [none]",
  "min_tsd_conf", "c", 1, "double",    "Min TSD_confidence to write TD [0.67]",
  "stk",          "k", 1, "character", "Path to dfam-curator's stk [stk in PATH, if any]",
  "no_stk",       "n", 0, "logical",   "Do not run stk lint even if stk is found (not with --consensus dfam)",
  "help",         "h", 0, "logical",   "This help"
), byrow = TRUE, ncol = 5)
opt <- getopt(spec)
usage <- function(msg = NULL) {
  if (!is.null(msg)) cat("Error:", msg, "\n\n", file = stderr())
  cat(getopt(spec, usage = TRUE, command = "pantera_dfam_export.R"), file = stderr())
  quit(status = if (is.null(msg)) 0 else 1)
}
if (!is.null(opt$help)) usage()
for (req in c("input", "authors", "taxa")) if (is.null(opt[[req]])) usage(paste0("--", req, " is required"))
if (is.null(opt$min_tsd_conf)) opt$min_tsd_conf <- 0.67
if (is.null(opt$consensus)) opt$consensus <- "pantera"
if (is.null(opt$columns)) opt$columns <- "all"
if (!opt$consensus %in% c("pantera", "dfam")) usage("--consensus must be pantera or dfam")
if (!opt$columns %in% c("all", "consensus")) usage("--columns must be all or consensus")
if (is.null(opt$description)) opt$description <- "{class} element identified by panteraGA in {taxon}"
msg <- function(...) message("[dfam-export] ", ...)
die <- function(...) { message("[dfam-export] ERROR: ", ...); quit(status = 1) }

stk <- if (!is.null(opt$stk)) opt$stk else Sys.which("stk")
if (opt$consensus == "dfam") {
  if (!nzchar(stk) || !file.exists(stk)) die("--consensus dfam needs dfam-curator's stk (not found; give its path with -k)")
  if (!is.null(opt$no_stk)) die("--no_stk cannot be used with --consensus dfam")
}

# Aligned FASTA -> data.table(header, seq)
read_afa <- function(file) {
  x <- readLines(file, warn = FALSE)
  x <- x[nzchar(x)]
  h <- startsWith(x, ">")
  if (!any(h)) stop("no FASTA records in ", basename(file))
  grp <- cumsum(h)
  dt <- data.table(grp = grp[!h], line = x[!h])[, .(seq = paste(line, collapse = "")), by = grp]
  dt <- merge(data.table(grp = seq_len(sum(h)), header = sub("^>", "", x[h])), dt, by = "grp", all.x = TRUE)
  if (anyNA(dt$seq)) stop("header without sequence in ", basename(file))
  if (length(unique(nchar(dt$seq))) != 1) stop("rows of different length in ", basename(file))
  dt[, grp := NULL][]
}

# Cuts an alignment to the element. afa: read_afa of an alignment of panteraGA (first row "consensus"); cons:
# the element's consensus in the library; columns: "all" or "consensus". Returns the rows (segment names without
# "_R_", sequences with "." for gaps), the RF line, and the columns kept.
cut_to_consensus <- function(afa, cons, columns) {
  k <- which(afa$header == "consensus")
  if (length(k) != 1) stop("no \"consensus\" row: the run was made with panteraGA before 2.2")
  crow <- strsplit(toupper(afa$seq[k]), "")[[1]]
  has <- crow != "-"
  if (paste(crow[has], collapse = "") != toupper(cons)) stop("the consensus row is not the consensus of the library")
  c1 <- which(has)[1]; c2 <- tail(which(has), 1)
  keep <- if (columns == "all") c1:c2 else which(has)
  rows <- afa[-k]
  mat <- do.call(rbind, strsplit(toupper(rows$seq), ""))[, keep, drop = FALSE]
  mat[mat == "-"] <- "."
  rf <- crow[keep]; rf[rf == "-"] <- "."
  list(segment = sub("^_R_", "", rows$header), seq = apply(mat, 1, paste, collapse = ""),
       rf = paste(rf, collapse = ""), aln_width = length(crow), kept = length(keep),
       n_insert_cols = sum(!has[c1:c2]))
}

inp <- normalizePath(opt$input, mustWork = FALSE)
if (!dir.exists(inp)) die("input folder not found: ", inp)
if (is.null(opt$lib_name)) {
  fas <- list.files(inp, "-pantera-final\\.fa$")
  if (length(fas) != 1) die("cannot autodetect the library name (", length(fas), " *-pantera-final.fa files); use -b")
  opt$lib_name <- sub("-pantera-final\\.fa$", "", fas)
}
lib <- opt$lib_name
need <- function(f, what) { if (!file.exists(f)) die(what, " not found: ", f); f }
fa_file <- need(file.path(inp, paste0(lib, "-pantera-final.fa")), "library")
st_file <- need(file.path(inp, paste0(lib, "-pantera-final.stats.tsv")), "stats file")
cp_file <- file.path(inp, paste0(lib, "-pantera-copies.tsv"))
aln_dir <- file.path(inp, "alignments")
if (!dir.exists(aln_dir)) die("alignments/ folder not found")
# -o: a file, or a folder (then <folder>/<lib>-dfam.stk)
out_file <- if (is.null(opt$output)) file.path(inp, paste0(lib, "-dfam.stk")) else
  if (dir.exists(opt$output)) file.path(opt$output, paste0(lib, "-dfam.stk")) else opt$output

# What the export needs from the run, all written by panteraGA 2.2 or later: checked together, so that a run made
# with an earlier version is reported once, with what to do
old_run <- character(0)
if (!file.exists(cp_file)) old_run <- c(old_run, paste0("no copies file (", basename(cp_file), ")"))
if (!all(c("dfam_id", "dfam_path") %in% names(fread(st_file, sep = "\t", quote = "", nrows = 0))))
  old_run <- c(old_run, "no dfam_id and dfam_path columns in the stats file")
afa1 <- list.files(aln_dir, "\\.fa$", full.names = TRUE)
if (length(afa1) && !any(readLines(afa1[1], n = 1, warn = FALSE) == ">consensus"))
  old_run <- c(old_run, "no \"consensus\" row in the alignments")
if (length(old_run)) {
  die("the run in ", inp, " was made with a version of panteraGA before 2.2:\n  ", paste(old_run, collapse = "\n  "),
      "\n  Run panteraGA again with the current version. Into the same folder (-o), FastGA alignments kept with -k",
      "\n  are used again (move alignments/ away first); a run made with -d can be replayed into a new folder (-R).")
}

read_fasta <- function(f) {
  x <- readLines(f, warn = FALSE); h <- startsWith(x, ">")
  s <- tapply(x[!h], cumsum(h)[!h], paste, collapse = "")
  setNames(toupper(as.character(s)), sub("^>", "", x[h])[as.integer(names(s))])
}
cons <- read_fasta(fa_file)

stats <- fread(st_file, sep = "\t", quote = "", colClasses = list(character = c("name", "TSD_motif")))
stats[, pass := as.logical(pass)]
sel <- stats[pass == TRUE]
msg(nrow(stats), " elements in ", basename(st_file), ", ", nrow(sel), " accepted")
if (!nrow(sel)) die("no accepted element")
sel[, `:=`(dfam_id = as.character(dfam_id), dfam_path = as.character(dfam_path))]
no_class <- sel[is.na(dfam_path) | dfam_path == ""]
if (nrow(no_class)) die("class not in the Dfam classification: ",
                        paste(unique(sub("^[^#]*#", "", no_class$name)), collapse = ", "),
                        " (", nrow(no_class), " accepted elements, e.g. ", no_class$name[1], ")")

copies <- fread(cp_file, sep = "\t", quote = "", colClasses = list(character = c("family", "genome", "contig", "segment")))
copies <- copies[relation == "self" & copy == "aligned"]

authors <- trimws(strsplit(opt$authors, ";")[[1]]); authors <- authors[nzchar(authors)]
if (any(grepl(",", authors))) die("separate authors with ';', not ','")
# An ORCID goes before the name (Dfam_Seeds.md); no other colon, no period (initials)
bad_au <- authors[!grepl("^(ORCID:[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X] )?[^ .:]{2,}( [^ .:]+)+$", authors)]
if (length(bad_au)) die("authors must be 'First Last' or 'ORCID:0000-0000-0000-0000 First Last' (the ORCID first, ",
                        "given names in full, no periods): ", paste(bad_au, collapse = "; "))
taxa <- trimws(strsplit(opt$taxa, ";")[[1]]); taxa <- taxa[nzchar(taxa)]
odd_taxa <- taxa[grepl("_", taxa) | (!grepl(" ", taxa) & grepl("-", taxa))]
if (length(odd_taxa)) die("taxa must be NCBI scientific names, with spaces (e.g. 'Caenorhabditis elegans'): ",
                          paste(odd_taxa, collapse = "; "))

acc_tab <- if (!is.null(opt$accessions)) {
  if (!file.exists(opt$accessions))
    die("accessions file not found: ", opt$accessions,
        "\n  It is a two-column TSV: genome file <tab> assembly accession, e.g.\n",
        "  Amel.fa.gz<tab>GCA_003254395.2")
  a <- fread(opt$accessions, header = FALSE, sep = "\t")
  if (ncol(a) < 2) die("accessions file needs two tab-separated columns: ", opt$accessions)
  a <- a[, 1:2]; setnames(a, c("genome", "acc"))
  setNames(a$acc, a$genome)
} else character(0)
accession_for <- function(g) {
  if (g %in% names(acc_tab)) return(acc_tab[[g]])
  if (basename(g) %in% names(acc_tab)) return(acc_tab[[basename(g)]])
  m <- regmatches(basename(g), regexec("^(GC[AF]_[0-9]+\\.[0-9]+)", basename(g)))[[1]]
  if (length(m) == 2) m[2] else NA_character_
}

version <- {
  lg <- file.path(inp, "pantera.log")
  ll <- if (file.exists(lg)) readLines(lg, n = 50, warn = FALSE) else character(0)
  v <- regmatches(ll, regexpr("panteraGA [0-9][0-9.]*", ll))
  if (length(v)) v[1] else "panteraGA"
}
dfam_version <- {
  f <- file.path(dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))),
                 "model", "dfam_classes.tsv")
  if (file.exists(f)) fread(f, sep = "\t", quote = "", nrows = 1, colClasses = "character")$dfam_classification else NA
}

iupac_ok <- function(s) grepl("^[ACGTRYSWKMBDHVN]+$", s)
# CC line for the TSD of an element (s: its row of the stats): length, motif, confidence (the fraction of the
# copies with it), p-value, the evidence it comes from, and what makes it doubtful (TSD_flag, TSD_target_tandem)
tsd_cc <- function(s, len, motif) {
  has <- function(col) col %in% names(s) && !is.na(s[[col]]) && nzchar(as.character(s[[col]]))
  src <- c(flanks = "flanks of the copies", svfind = "empty-site overlap (svfind)", null = "flanks, cross-copy test")
  x <- sprintf("TSD: %d bp%s, confidence %s (fraction of the copies with it)", len,
               if (!is.na(motif) && nzchar(motif)) paste0(" (", motif, ")") else "",
               format(as.numeric(s$TSD_confidence), nsmall = 2))
  if (has("TSD_pvalue")) x <- paste0(x, ", p-value ", format(as.numeric(s$TSD_pvalue), digits = 3))
  if (has("TSD_source") && s$TSD_source %in% names(src)) x <- paste0(x, ", from the ", src[[s$TSD_source]])
  if (has("TSD_flag")) x <- paste0(x, "; motif is a ", s$TSD_flag)
  if (has("TSD_target_tandem") && as.numeric(s$TSD_target_tandem) >= 0.5)
    x <- paste0(x, "; ", round(100 * as.numeric(s$TSD_target_tandem)), "% of the copies in a short tandem repeat")
  paste0(x, ".")
}
genome_cols <- if ("Ns" %in% names(stats)) names(stats)[(match("Ns", names(stats)) + 1):ncol(stats)] else character(0)

records <- character(0); report <- list(); missing_acc <- character(0)
for (k in seq_len(nrow(sel))) {
  s <- sel[k]; nm <- s$name
  if (is.na(cons[nm])) { msg("WARNING ", nm, ": not in ", basename(fa_file), ", skipped"); next }
  f <- file.path(aln_dir, paste0(make.names(nm), ".fa"))
  if (!file.exists(f)) { msg("WARNING ", nm, ": no alignment, skipped"); report[[nm]] <- data.table(name = nm, status = "no alignment"); next }
  r <- tryCatch(cut_to_consensus(read_afa(f), cons[[nm]], opt$columns),
                error = function(e) { msg("WARNING ", nm, ": ", conditionMessage(e), ", skipped"); NULL })
  if (is.null(r)) { report[[nm]] <- data.table(name = nm, status = "error"); next }
  cp <- copies[family == nm]
  j <- match(r$segment, cp$segment)
  ok <- !is.na(j) & grepl("[^.]", r$seq)
  if (!any(ok)) { msg("WARNING ", nm, ": no copy inside the consensus columns, skipped"); report[[nm]] <- data.table(name = nm, status = "no copies"); next }
  cp <- cp[j[ok]]; seqs <- r$seq[ok]
  acc <- vapply(cp$genome, accession_for, "")
  missing_acc <- union(missing_acc, cp$genome[is.na(acc)])
  ids <- sprintf("%s:%s:%.0f-%.0f_%s", acc, cp$contig, cp$start + 1, cp$end, cp$strand)
  if (anyDuplicated(ids)) { keep <- !duplicated(ids); ids <- ids[keep]; seqs <- seqs[keep] }

  cls <- sub("^[^#]*#", "", nm)
  de <- gsub("{class}", cls, gsub("{taxon}", taxa[1], opt$description, fixed = TRUE), fixed = TRUE)
  if (nchar(de) > 80) de <- sub(" in .*$", "", de)
  if (nchar(de) > 80) die("DE longer than 80 characters: ", de)

  tsd <- toupper(s$TSD_motif)
  tsd_len <- suppressWarnings(as.integer(s$TSD_length))
  cc <- sprintf("panteraGA element %s, from a comparison of %d genomes.", nm, max(1, length(genome_cols)))
  cc <- c(cc, sprintf("Dfam classification %s%s.", s$dfam_id,
                      if (is.na(dfam_version)) "" else paste0(" (version ", dfam_version, ")")))
  if (!is.na(tsd_len) && tsd_len > 0) cc <- c(cc, tsd_cc(s, tsd_len, tsd))
  if (endsWith(cls, "-NA")) cc <- c(cc, sprintf("Non-autonomous element of this superfamily (panteraGA class %s).", cls))
  if ("homology_label" %in% names(s) && !is.na(s$homology_label) && !s$homology_label %in% c("", "none"))
    cc <- c(cc, sprintf("Protein homology: %s%s.", s$homology_label,
                        if ("homology_confidence" %in% names(s) && !is.na(s$homology_confidence))
                          paste0(" (confidence ", s$homology_confidence, ")") else ""))
  if (length(genome_cols)) {
    cpg <- unlist(s[, ..genome_cols])
    lab <- vapply(genome_cols, function(g) { a <- accession_for(g); if (is.na(a)) g else a }, "")
    cc <- c(cc, paste0("Copies per genome: ", paste(lab, cpg, sep = " ", collapse = ", "), "."))
  }

  gf <- function(tag, val) sprintf("#=GF %-4s  %s", tag, val)
  id <- sub("#.*$", "", nm)
  if (!is.null(opt$names) && (nchar(id) > 45 || !grepl("^[A-Za-z0-9_.:-]+$", id) || grepl("^[0-9]+$", id)))
    die("not a valid #=GF ID (45 characters at most; letters, digits, - _ . :): ", id)
  rec <- c("# STOCKHOLM 1.0",
           if (!is.null(opt$names)) gf("ID", id),
           gf("DE", de),
           gf("AU", paste(authors, collapse = "; ")),
           gf("TP", s$dfam_path),
           gf("OC", taxa),
           gf("SQ", length(ids)),
           if (opt$consensus == "pantera") gf("CT", "handbuilt"),
           gf("SE", version),
           gf("BM", paste0(version, " (https://github.com/piosierra/panteraGA); flanks cut at the consensus ends",
                           if (opt$columns == "consensus") "; only the columns of the consensus" else "")))
  # TD: the TSD motif, or its length as Ns when only the length is known (Dfam_Seeds.md), for TSDs in at least
  # -c of the copies. Its confidence and p-value have no field of their own: they go in a CC line (tsd_cc), for
  # every TSD found.
  if (!is.na(tsd_len) && tsd_len > 0 && !is.na(s$TSD_confidence) && s$TSD_confidence >= opt$min_tsd_conf) {
    if (!is.na(tsd) && nzchar(tsd) && iupac_ok(tsd)) rec <- c(rec, gf("TD", tsd))
    else rec <- c(rec, gf("TD", strrep("N", tsd_len)))
  }
  if (!is.null(opt$doi)) rec <- c(rec, gf("RN", "[1]"), gf("RD", opt$doi))
  rec <- c(rec, gf("CC", cc))
  w <- max(nchar(c(ids, "#=GC RF"))) + 2
  rec <- c(rec, sprintf("%-*s%s", w, "#=GC RF", r$rf), sprintf("%-*s%s", w, ids, seqs), "//")
  records <- c(records, rec)
  report[[nm]] <- data.table(name = nm, status = "ok", copies = length(ids), rows_left_out = length(r$seq) - length(ids),
                             columns = r$kept, flank_columns_cut = r$aln_width - r$kept -
                               if (opt$columns == "consensus") r$n_insert_cols else 0L,
                             insertion_columns = r$n_insert_cols)
}

if (length(missing_acc))
  die("no assembly accession for: ", paste(missing_acc, collapse = ", "),
      "\n  Give a TSV with -a (genome file <tab> accession, e.g. GCA_000002195.1).")
if (!length(records)) die("nothing to write")

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
writeLines(records, out_file)
rep <- rbindlist(report, fill = TRUE)
print(rep, row.names = FALSE)
msg("wrote ", sum(rep$status == "ok"), " families to ", out_file, " (columns: ", opt$columns, ")")

if (opt$consensus == "dfam") {
  tmp <- paste0(out_file, ".tmp")
  if (system2(stk, c("edit", "--update-consensus", "-o", shQuote(tmp), shQuote(out_file))) != 0) {
    unlink(tmp)
    die("stk edit --update-consensus failed; ", out_file, " keeps the panteraGA consensus in #=GC RF")
  }
  file.rename(tmp, out_file)
  msg("#=GC RF: Dfam's consensus (stk edit --update-consensus)")
} else {
  msg("#=GC RF: the panteraGA consensus (#=GF CT handbuilt)")
}
if (is.null(opt$no_stk) && nzchar(stk) && file.exists(stk)) {
  system2(stk, c("lint", "--min-severity", "warn", shQuote(out_file)))
} else {
  msg("stk lint not run. Before submitting: stk lint --genome <assembly> ", out_file)
}
