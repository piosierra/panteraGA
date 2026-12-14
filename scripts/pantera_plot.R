#!/usr/bin/env Rscript
# pantera_plot.R -- one plot per element of a finished panteraGA run (2.2 or later), after
# https://github.com/piosierra/TEplot. Reads the run folder only: the library, the stats, the protein domains
# (<lib>-pantera-domains.tsv) and the copies (<lib>-pantera-copies.tsv).
# With a FASTA file as input (-i library.fa: any TE library) the plots hold what the sequences alone give: the
# dotplot, the ORFs, the ends, GC and internal repeats, and the protein domains, found here with the protein
# step of panteraGA's classifier (miniprot and hmmsearch on the HMM libraries, -L; -n leaves them out). No TSD,
# terminal repeat, tails or copies, which come from a run.
#
# Each plot is the self-dotplot of the consensus as a triangle (the upper half turned 45 degrees: the base is the
# sequence, direct repeats are horizontal lines and inverted repeats vertical ones; the distance between the two
# copies of a repeat is read on the left side of the triangle), and under it, on the same scale:
#   * the terminal repeat found by panteraGA, as bars at both ends in the colour of its kind (LTR: direct, TIR:
#     inverted), and the tails (polyA or a short tandem repeat at an end), in blue;
#   * the ORFs, one lane per strand and frame, with their length above them and the protein domains of the
#     classifier, named, drawn inside them;
#   * the number of copies of the element's own alignment that cover each position, one shade per copy (or per
#     group of copies, over 40): a few copies show as a few bands, many as a gradient. The colour tells the
#     number of copies: black with 3, through dark reds (half way with about 100), to bright red with 200 or more.
# Beside the triangle: the TSD (motif, length, confidence, p-value), copies and loci, the ends of the sequence,
# GC content and the fraction of the sequence in internal repeats.
#
# Requires: R >= 4.1, data.table, stringi, getopt, ggplot2.

suppressPackageStartupMessages({
  library(data.table)
  library(stringi)
  library(getopt)
  library(parallel)
})

spec <- matrix(c(
  "input",     "i", 1, "character", "panteraGA output folder, or a FASTA file of a library [required]",
  "lib_name",  "b", 1, "character", "Library name (-b of panteraGA) [autodetected]",
  "output",    "o", 1, "character", "Folder for the plots [<input>/plots; with a FASTA file, <file>.plots]",
  "libdir",    "L", 1, "character", "FASTA input: folder of the HMM libraries [model/hmm next to panteraGA, or in PANTERA_HOME]",
  "no_domains", "n", 0, "logical",  "FASTA input: do not search the protein domains",
  "elements",  "e", 1, "character", "Only the elements whose name matches this regular expression, e.g. 'Gypsy' or '^L1_3-' [all]",
  "rejected",  "r", 0, "logical",   "Also the rejected elements [accepted only]",
  "kmer",      "k", 1, "integer",   "k-mer length of the dotplot [12]",
  "min_orf",   "a", 1, "integer",   "ORFs longer than this many codons are drawn (ATG to stop) [200]",
  "format",    "f", 1, "character", "png or pdf [png]",
  "threads",   "T", 1, "integer",   "Threads [1]",
  "help",      "h", 0, "logical",   "This help"
), byrow = TRUE, ncol = 5)
opt <- getopt(spec)
usage <- function(msg = NULL) {
  if (!is.null(msg)) cat("Error:", msg, "\n\n", file = stderr())
  cat(getopt(spec, usage = TRUE, command = "pantera_plot.R"), file = stderr())
  quit(status = if (is.null(msg)) 0 else 1)
}
if (!is.null(opt$help)) usage()
if (is.null(opt$input)) usage("--input is required")
if (is.null(opt$kmer)) opt$kmer <- 12L
if (is.null(opt$min_orf)) opt$min_orf <- 200L
if (is.null(opt$format)) opt$format <- "png"
if (!opt$format %in% c("png", "pdf")) usage("--format must be png or pdf")
if (is.null(opt$threads)) opt$threads <- 1L
msg <- function(...) message("[plot] ", ...)
die <- function(...) { message("[plot] ERROR: ", ...); quit(status = 1) }
if (!suppressPackageStartupMessages(requireNamespace("ggplot2", quietly = TRUE))) {
  die("R package ggplot2 not found (conda install -c conda-forge r-ggplot2)")
}
suppressPackageStartupMessages(library(ggplot2))

### Appearance
DOT_SIZE_MM <- 1.0                 # smallest dot diameter, mm
COL_FWD     <- "#4F7A1A"           # direct repeats
COL_RC      <- "#D63384"           # inverted repeats
COL_ORF     <- "#E3E7EC"           # ORF arrows (the domains carry the colour)
COL_ORF_LN  <- "#8B95A1"
COL_TRACK   <- "grey96"            # lane background
COL_INK     <- "#191919"           # text
COL_INK2    <- "#666666"           # secondary text
COL_COVER   <- c("#000000", "#FF1A1A") # copies track: colour of an element with COVER_N[1] copies or fewer, and of
COVER_N     <- c(3, 200)           #   one with COVER_N[2] or more (in between, in proportion to the number)
COVER_LIGHT <- 0.85                #   first copy over a position: the colour mixed with this much white
COVER_BANDS <- 40                  #   at most this many shades (one per copy up to that many copies)
COL_TAIL    <- "#1F6FEB"           # 3' or 5' tail (polyA or short tandem repeat)
TERMINAL_GAP <- 8                  # a repeat within this many bp of both ends is terminal (rules_cfg$end_gap)
PANEL_IN    <- 10                  # width of the sequence axis, inches
AXIS_TICK_IN   <- 0.07             # distance axis along the left side of the triangle: tick length (inches),
AXIS_TITLE_AT  <- 1.15             #   height of the middle of its title above the base
AXIS_TITLE_OFF <- 0.85             #   and distance of the title from the side
DPI         <- 300
LANE_FRAC   <- 0.058               # height of one lane, fraction of the sequence length
N_ENDS      <- 10
# Domain colours: a fixed colour per domain, in this order (the first eight hues told apart with the common colour vision
# deficiencies; checked with the dataviz palette validator). Any other domain is grey; all are named on the plot.
DOMAIN_COLS <- c(GAG = "#257de0", AP = "#f47230", RT = "#00b894", RH = "#ee7fac", INT = "#f2a600",
                 ENV = "#008a17", ENDO = "#6a4ce2", TPase = "#ec4647",
                 HEL = "#e3c800", REP = "#a07d00",   # Helitrons: yellow and ochre (no INT, amber, in them)
                 GIY = "#a23bbf",                    # Penelope nuclease: purple (redder than the violet of ENDO)
                 POLB = "#2ec4e6", ATPase = "#1b3a8a",  # Polintons: polymerase B cyan, packaging ATPase navy
                 YR = "#8b5a2b",                     # tyrosine recombinase of DIRS and Ngaro: brown (beside RT, RH)
                 CHD = "#8fce00")                    # chromodomain after the INT of Gypsy elements: lime
COL_DOMAIN_OTHER <- "#8a8a8a"
# Ink of the name written on each colour: white on the dark ones (relative luminance, WCAG, under 0.3: blue,
# green, violet, red and the grey of the other domains), the text ink on the light ones
rel_lum <- function(hex) {
  v <- col2rgb(hex) / 255
  v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
  as.vector(c(0.2126, 0.7152, 0.0722) %*% v)
}
DOMAIN_INK <- vapply(c(DOMAIN_COLS, other = COL_DOMAIN_OTHER), function(h) {
  if (rel_lum(h) < 0.3) "white" else "#191919"
}, "")

### Sequences, k-mers, ORFs (as in TEplot)
ffasta <- function(f) {
  x <- readLines(f, warn = FALSE); h <- startsWith(x, ">")
  s <- tapply(x[!h], cumsum(h)[!h], paste, collapse = "")
  data.table(name = sub("^>", "", x[h])[as.integer(names(s))], seq = toupper(as.character(s)))
}
rc <- function(x) stri_reverse(chartr("ATGCNatgcn", "TACGNTACGN", x))
get_kmers <- function(s, k) {
  l <- nchar(s)
  if (l < k) return(data.table(pos = integer(), kmer = character()))
  pos <- seq_len(l - k + 1)
  data.table(pos = pos, kmer = stri_sub(s, pos, pos + (k - 1)))
}
# Pairs of positions i < j with the same k-mer (key "kmer": direct) or reverse-complementary ones ("rcc":
# inverted), at the centre of the k-mers
match_pairs <- function(kmers, key, k) {
  a <- kmers[, .(V1 = pos, kmer)]
  b <- kmers[, .(V2 = pos, kmer = get(key))]
  m <- merge(a, b, by = "kmer", allow.cartesian = TRUE)
  m[V1 < V2, .(V1 = V1 + (k - 1) / 2, V2 = V2 + (k - 1) / 2)]
}
# ORFs (ATG to stop, or to the end of the sequence) longer than min_aa codons on one strand; 1-based, the end
# includes the stop codon
orfs_one_strand <- function(s, min_aa) {
  L <- nchar(s)
  out <- list()
  for (f in 1:3) {
    if (L - f + 1 < 3) next
    st  <- seq(f, L - 2, by = 3)
    cod <- stri_sub(s, st, length = 3)
    is_stop <- cod %chin% c("TAA", "TAG", "TGA")
    seg <- c(0L, cumsum(is_stop)[-length(is_stop)])
    dt  <- data.table(st = st, seg = seg, stop = is_stop, atg = cod == "ATG")
    o <- dt[, {
      last_coding <- if (stop[.N]) .N - 1L else .N
      first <- which(atg)[1]
      if (is.na(first) || first > last_coding) NULL else
        list(start = st[first], end = st[.N] + 2L, aa = last_coding - first + 1L)
    }, by = seg]
    if (nrow(o)) out[[length(out) + 1]] <- o[aa > min_aa, .(start, end, aa, frame = f)]
  }
  r <- rbindlist(out)
  if (!nrow(r)) r <- data.table(start = integer(), end = integer(), aa = integer(), frame = integer())
  r
}
find_orfs <- function(s, min_aa) {
  L <- nchar(s)
  plus  <- orfs_one_strand(s, min_aa)[, strand := "+"]
  minus <- orfs_one_strand(rc(s), min_aa)
  minus[, c("start", "end") := .(L - end + 1L, L - start + 1L)]
  minus[, strand := "-"]
  rbind(plus, minus)
}
# Frame of a feature as the ORF lanes count it: from the first base on the + strand, from the last on the - strand
frame_of <- function(start, end, strand, L) ifelse(strand == "+", (start - 1L) %% 3L + 1L, (L - end) %% 3L + 1L)

safe_name <- function(x, max_len = 100) substr(make.names(x), 1, max_len)
wrap <- function(x, width = 80) paste(strwrap(x, width = width), collapse = "\n")
nice_breaks <- function(l, n_ticks = 5) { b <- pretty(c(0, l), n = n_ticks); b[b >= 0 & b <= l] }
fmt_p <- function(p) if (is.na(p)) "NA" else format(p, digits = 2)

# Sequence figures beside the triangle (from the k-mer table)
seq_stats <- function(s, kmers, k) {
  L <- nchar(s)
  ends <- if (L <= 2 * N_ENDS) s else paste0(substr(s, 1, N_ENDS), "...", substr(s, L - N_ENDS + 1, L))
  gc <- stri_count_regex(s, "[GC]"); acgt <- stri_count_regex(s, "[ACGT]")
  covered <- NA
  if (nrow(kmers)) {
    canon <- pmin(kmers$kmer, kmers$rcc)
    rep_pos <- kmers$pos[duplicated(canon) | duplicated(canon, fromLast = TRUE)]
    d <- integer(L + 1)
    if (length(rep_pos)) d <- d + tabulate(rep_pos, nbins = L + 1) - tabulate(rep_pos + k, nbins = L + k + 1)[seq_len(L + 1)]
    covered <- sum(cumsum(d)[seq_len(L)] > 0) / L
  }
  pct <- function(x) if (is.na(x)) "NA" else sprintf("%.1f%%", 100 * x)
  list(list(label = "5' ... 3' ends", value = ends, mono = TRUE),
       list(label = "GC content", value = pct(if (acgt) gc / acgt else NA)),
       list(label = sprintf("In internal repeats (%d-mers)", k), value = pct(covered)))
}

# TSD and copies, from the element's row of the stats
run_stats <- function(st) {
  has <- function(col) col %in% names(st) && !is.na(st[[col]]) && nzchar(as.character(st[[col]]))
  len <- if (has("TSD_length")) suppressWarnings(as.integer(st$TSD_length)) else NA
  if (is.na(len) || len == 0) {
    tsd <- "none found"; conf <- "-"
  } else {
    tsd <- paste0(if (has("TSD_motif")) paste0(st$TSD_motif, "  ") else "", len, " bp")
    conf <- paste0(format(as.numeric(st$TSD_confidence), nsmall = 2), "  /  ",
                   if (has("TSD_pvalue")) fmt_p(as.numeric(st$TSD_pvalue)) else "NA")
  }
  out <- list(list(label = "TSD (motif, length)", value = tsd, mono = TRUE),
              list(label = "TSD confidence / p-value", value = conf))
  if (has("cluster_size")) out <- c(out, list(list(label = "Copies / loci",
                                                   value = paste0(st$cluster_size, "  /  ", if (has("loci")) st$loci else "NA"))))
  out
}

# One plot. s: consensus; st: its row of the stats (or NULL); dom: its domains (start, end, strand, domain);
# cov: consensus spans of its copies (cons_start, cons_end)
plot_element <- function(name, s, st, dom, cov, fname) {
  k <- opt$kmer
  L <- nchar(s)
  kmers <- get_kmers(s, k)
  kmers[, rcc := rc(kmer)]
  dots <- rbind(match_pairs(kmers, "kmer", k)[, type := "fwd"], match_pairs(kmers, "rcc", k)[, type := "rc"])
  dots[, `:=`(x = (V1 + V2) / 2, y = (V2 - V1) / 2, type = factor(type, levels = c("fwd", "rc")))]
  setorder(dots, -type)
  orfs <- find_orfs(s, opt$min_orf)
  orfs[, lab := paste0(strand, frame)]
  dom <- copy(dom)
  dom[, lab := paste0(strand, frame_of(start, end, strand, L))]
  dom[, grp := fifelse(domain %in% names(DOMAIN_COLS), domain, "other")]
  all_lanes <- as.vector(t(outer(c("+", "-"), 1:3, paste0)))
  lanes <- all_lanes[all_lanes %in% c(orfs$lab, dom$lab)]
  orfs[, lane := match(lab, lanes)]
  dom[, lane := match(lab, lanes)]

  pad    <- 0.01 * L
  lane_h <- LANE_FRAC * L
  apex   <- (L - 1) / 2
  loX <- 1 - pad; hiX <- L + pad
  struct_h <- 0.04 * L                        # strip for the terminal repeat bars, under the base
  trackTop <- -struct_h
  cover_h <- if (nrow(cov)) lane_h else 0
  coverTop <- trackTop - length(lanes) * lane_h - (if (length(lanes)) pad else 0)
  loY <- coverTop - cover_h - pad
  hiY <- apex + pad
  u_per_in <- (hiX - loX) / PANEL_IN
  bp_mm    <- PANEL_IN * 25.4 / (hiX - loX)
  dot_size <- min(max(DOT_SIZE_MM, bp_mm), 2)

  brksX <- nice_breaks(L)
  brksD <- nice_breaks(L - 1); brksD <- brksD[brksD > 0]
  grid <- rbind(
    data.table(x = brksX, xend = brksX, y = 0, yend = pmax(0, pmin(brksX - 1, L - brksX)))[yend > 0],
    data.table(x = 1 + brksD / 2, xend = L - brksD / 2, y = brksD / 2, yend = brksD / 2))
  tri <- data.table(x = c(1, (1 + L) / 2, L), y = c(0, apex, 0))

  # Text blocks in the two empty corners beside the triangle: the run's figures on the left, the sequence's on
  # the right. Spacing in inches, so it looks the same whatever the length.
  corner <- function(info, x, hjust) {
    out <- list()
    for (i in seq_along(info)) {
      yl <- hiY - 0.05 * u_per_in - (i - 1) * 0.74 * u_per_in
      out <- c(out, list(
        annotate("text", x = x, y = yl, label = info[[i]]$label, hjust = hjust, vjust = 1, size = 4.1, colour = COL_INK2),
        annotate("text", x = x, y = yl - 0.29 * u_per_in, label = info[[i]]$value, hjust = hjust, vjust = 1, size = 5.1,
                 colour = COL_INK, fontface = "bold", family = if (isTRUE(info[[i]]$mono)) "mono" else "")))
    }
    out
  }

  p <- ggplot() +
    geom_polygon(data = tri, aes(x = x, y = y), fill = "white", colour = NA) +
    geom_segment(data = grid, aes(x = x, xend = xend, y = y, yend = yend), colour = "grey92", linewidth = 0.3) +
    (if (nrow(dots)) geom_point(data = dots, aes(x = x, y = y, colour = type), shape = 16, size = dot_size, stroke = 0,
                                 show.legend = TRUE)) +
    geom_polygon(data = tri, aes(x = x, y = y), fill = NA, colour = "grey40", linewidth = 0.6) +
    # The distance axis runs along the left side of the triangle: a tick where each grid line meets it, its label
    # beside the tick, and the title parallel to the side, beyond the labels
    annotate("segment", x = 1 + brksD / 2 - AXIS_TICK_IN * u_per_in, xend = 1 + brksD / 2, y = brksD / 2,
             yend = brksD / 2, colour = "grey40", linewidth = 0.4) +
    annotate("text", x = 1 + brksD / 2 - (AXIS_TICK_IN + 0.05) * u_per_in, y = brksD / 2, hjust = 1, vjust = 0.5,
             label = scales::comma(brksD), size = 13 / ggplot2::.pt, colour = "grey20") +
    annotate("text", x = 1 + (AXIS_TITLE_AT - AXIS_TITLE_OFF / sqrt(2)) * u_per_in,
             y = (AXIS_TITLE_AT + AXIS_TITLE_OFF / sqrt(2)) * u_per_in, angle = 45, hjust = 0.5, vjust = 0.5,
             label = "Distance between copies (bp)", size = 13 / ggplot2::.pt, colour = "grey20") +
    corner(if (is.null(st)) list() else run_stats(st), loX - 0.75 * u_per_in, 0) +
    corner(seq_stats(s, kmers, k), hiX, 1)

  # Terminal repeat (stats struct_type, struct_len, left_gap, right_gap), in the colour of direct (LTR) or inverted
  # (TIR) repeats, and tails (stats tail5_len, tail3_len and their motifs), in the same strip under the base
  strip_lab <- character()
  if (!is.null(st) && all(c("struct_type", "struct_len") %in% names(st)) && st$struct_type %in% c("LTR", "TIR") &&
      !is.na(st$struct_len) && st$struct_len > 0) {
    lg <- if (is.na(st$left_gap)) 0 else st$left_gap
    rg <- if (is.na(st$right_gap)) 0 else st$right_gap
    bars <- data.table(x0 = c(lg + 1, L - rg - st$struct_len + 1), x1 = c(lg + st$struct_len, L - rg))
    p <- p +
      annotate("rect", xmin = bars$x0, xmax = bars$x1, ymin = -0.72 * struct_h, ymax = -0.36 * struct_h,
               fill = if (st$struct_type == "LTR") COL_FWD else COL_RC, colour = NA)
    # LTR or TIR when it is at the ends; a repeat further in (stats left_gap, right_gap) is not a terminal repeat
    terminal <- lg <= TERMINAL_GAP && rg <= TERMINAL_GAP
    strip_lab <- paste0(if (terminal) st$struct_type else if (st$struct_type == "LTR") "direct" else "inverted",
                        " ", st$struct_len, " bp", if (!terminal) "\n(not terminal)" else "")
  }
  tail_len <- function(col) if (!is.null(st) && col %in% names(st) && !is.na(st[[col]])) as.numeric(st[[col]]) else 0
  tail_motif <- function(col) if (!is.null(st) && col %in% names(st) && !is.na(st[[col]]) && nzchar(st[[col]])) st[[col]] else ""
  t5 <- tail_len("tail5_len"); t3 <- tail_len("tail3_len")
  if (t5 > 0 || t3 > 0) {
    tl <- rbind(if (t5 > 0) data.table(x0 = 1, x1 = t5), if (t3 > 0) data.table(x0 = L - t3 + 1, x1 = L))
    tl[, x1 := pmax(x1, x0 + 0.004 * L)]             # visible when a few bp long
    tl[x1 > L, `:=`(x0 = x0 - (x1 - L), x1 = L)]
    # above the terminal repeat bars when there are both, at their height otherwise
    ty <- if (length(strip_lab)) c(-0.30, -0.06) else c(-0.72, -0.36)
    p <- p + annotate("rect", xmin = tl$x0, xmax = tl$x1, ymin = ty[1] * struct_h, ymax = ty[2] * struct_h,
                      fill = COL_TAIL, colour = NA)
    one <- function(len, motif, end) if (len > 0) paste0(end, " tail ", if (nzchar(motif)) paste0("(", motif, ")n ") else "", len, " bp")
    strip_lab <- c(strip_lab, one(t5, tail_motif("tail5_motif"), "5'"), one(t3, tail_motif("tail3_motif"), "3'"))
  }
  if (length(strip_lab)) {
    p <- p + annotate("text", x = loX - pad, y = -0.54 * struct_h, hjust = 1,
                      size = if (length(strip_lab) > 1 || any(grepl("\n", strip_lab, fixed = TRUE))) 3.3 else 3.9,
                      colour = COL_INK, label = paste(strip_lab, collapse = "\n"), lineheight = 0.85)
  }

  # ORF lanes: each lane has the ORF lengths in its upper part and the ORF arrows, with the named domains in
  # them, below
  if (length(lanes)) {
    top <- trackTop - (seq_along(lanes) - 1) * lane_h
    p <- p +
      annotate("rect", xmin = loX, xmax = hiX, ymin = top - lane_h, ymax = top, fill = COL_TRACK, colour = "white",
               linewidth = 0.6) +
      annotate("text", x = loX - pad, y = top - lane_h / 2, label = lanes, hjust = 1, size = 4.2, colour = COL_INK,
               fontface = "bold")
    a1 <- function(lane) trackTop - (lane - 1) * lane_h - 0.46 * lane_h      # arrow: upper and lower edge
    a0 <- function(lane) trackTop - (lane - 1) * lane_h - 0.94 * lane_h
    if (nrow(orfs)) {
      o <- copy(orfs)
      o[, `:=`(id = .I, y0 = a0(lane), y1 = a1(lane), h = pmin(0.012 * L, (end - start) * 0.4))]
      poly <- o[, {
        a <- if (strand == "+") c(start, end - h, end, end - h, start) else c(end, start + h, start, start + h, end)
        list(x = a, y = c(y0, y0, (y0 + y1) / 2, y1, y1))
      }, by = id]
      p <- p + geom_polygon(data = poly, aes(x = x, y = y, group = id), fill = COL_ORF, colour = COL_ORF_LN,
                            linewidth = 0.3)
      # length of every ORF, above its arrow
      p <- p + annotate("text", x = (o$start + o$end) / 2, y = o$y1 + 0.24 * lane_h, label = paste0(o$aa, " aa"),
                        size = 3.6, colour = COL_INK2)
    }
    if (nrow(dom)) {
      d <- copy(dom)
      d[, `:=`(y0 = a0(lane) + 0.07 * lane_h, y1 = a1(lane) - 0.07 * lane_h,
               grp = factor(grp, levels = c(names(DOMAIN_COLS), "other")))]
      p <- p +
        geom_rect(data = d, aes(xmin = start, xmax = end, ymin = y0, ymax = y1, fill = grp), colour = "white",
                  linewidth = 0.3) +
        # names inside the boxes, white on the dark colours and in the text ink on the light ones; a name wider
        # than its box runs over its edges, in the text ink (white would be lost on the ORF behind)
        annotate("text", x = (d$start + d$end) / 2, y = (d$y0 + d$y1) / 2, label = d$domain, size = 3.7,
                 colour = ifelse(nchar(d$domain) * 0.1 * u_per_in > d$end - d$start + 1, COL_INK,
                                 DOMAIN_INK[as.character(d$grp)]), fontface = "bold") +
        scale_fill_manual(values = c(DOMAIN_COLS, other = COL_DOMAIN_OTHER), name = "Domains", drop = TRUE)
    }
  }

  # Copies of the element's own alignment over each position
  if (nrow(cov)) {
    dd <- tabulate(pmax(1L, cov$cons_start), nbins = L + 1) - tabulate(pmin(L, cov$cons_end) + 1L, nbins = L + 1)
    depth <- cumsum(dd)[seq_len(L)]
    r <- rle(depth)
    xe <- cumsum(r$lengths); xs <- xe - r$lengths + 1
    mx <- max(depth, 1)
    y_of <- function(v) coverTop - cover_h + 0.9 * cover_h * v / mx
    # One band per copy (per group of copies over COVER_BANDS), from light to dark: the positions covered by at
    # least b copies, between the heights of b - 1 and b copies
    nb <- min(mx, COVER_BANDS)
    cuts <- round(seq(0, mx, length.out = nb + 1))
    # the colour of the last copy, by the number of copies; the first one is that colour mixed with white
    tcol <- min(1, max(0, (nrow(cov) - COVER_N[1]) / (COVER_N[2] - COVER_N[1])))
    dark <- grDevices::colorRamp(COL_COVER)(tcol)
    light <- (1 - COVER_LIGHT) * dark + COVER_LIGHT * 255
    hex <- function(v) grDevices::rgb(v[1], v[2], v[3], maxColorValue = 255)
    shade <- grDevices::colorRampPalette(c(hex(light), hex(dark)))(max(nb, 2))
    bands <- rbindlist(lapply(seq_len(nb), function(b) {
      i <- r$values > cuts[b]
      if (!any(i)) return(NULL)
      data.table(xmin = xs[i] - 0.5, xmax = xe[i] + 0.5, ymin = y_of(cuts[b]), ymax = y_of(pmin(r$values[i], cuts[b + 1])),
                 fill = shade[if (nb == 1) 2 else b])
    }))
    p <- p +
      annotate("rect", xmin = loX, xmax = hiX, ymin = coverTop - cover_h, ymax = coverTop, fill = COL_TRACK,
               colour = "white", linewidth = 0.6) +
      annotate("rect", xmin = bands$xmin, xmax = bands$xmax, ymin = bands$ymin, ymax = bands$ymax, fill = bands$fill,
               colour = NA) +
      annotate("text", x = loX - pad, y = coverTop - cover_h / 2, hjust = 1, size = 3.9, colour = COL_INK,
               label = paste0(nrow(cov), if (nrow(cov) == 1) " copy" else " copies"))
  }

  verdict <- if (is.null(st)) "" else paste0(if (isTRUE(as.logical(st$pass))) "accepted" else "rejected",
                                             if ("reason" %in% names(st)) paste0(": ", st$reason) else "")
  # stats domain_flag: a domain that comes back after another one, or domains on both strands (a mosaic?)
  dflag <- if (!is.null(st) && "domain_flag" %in% names(st) && !is.na(st$domain_flag)) st$domain_flag else ""
  dom_note <- if (nzchar(dflag)) paste0("  |  domains: ", gsub("_", " ", gsub(",", ", ", dflag)), " (mosaic?)") else ""
  p <- p +
    (if (nrow(dots)) scale_colour_manual(values = c(fwd = COL_FWD, rc = COL_RC), drop = FALSE, name = "Repeats",
                                         labels = c(fwd = "direct", rc = "inverted"))) +
    scale_x_continuous(breaks = brksX, labels = scales::comma) +
    scale_y_continuous(breaks = NULL) +
    coord_fixed(ratio = 1, xlim = c(loX, hiX), ylim = c(loY, hiY), expand = FALSE, clip = "off") +
    labs(title = wrap(name, 62),
         subtitle = wrap(paste0(scales::comma(L), " bp", if (nzchar(verdict)) paste0("  |  ", verdict) else "",
                                "  |  k = ", k, "  |  ORFs > ", opt$min_orf, " aa (ATG to stop)", dom_note), 96),
         x = "bp", y = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 4)), fill = guide_legend(order = 2, nrow = 1)) +
    theme_minimal(base_size = 15) +
    theme(plot.title = element_text(face = "bold", size = 17, colour = COL_INK),
          plot.subtitle = element_text(colour = COL_INK2, size = 13, margin = margin(b = 10)),
          plot.title.position = "plot",
          axis.title = element_text(size = 14, colour = "grey20"),
          axis.text = element_text(size = 13, colour = "grey20"),
          axis.ticks.x = element_line(colour = "grey40", linewidth = 0.4),
          panel.grid = element_blank(),
          legend.position = "bottom", legend.box = "horizontal", legend.text = element_text(size = 13),
          legend.title = element_text(size = 13, colour = COL_INK2),
          plot.margin = margin(12, 16, 8, 92))
  s_in <- PANEL_IN / (hiX - loX)
  ggsave(fname, plot = p, width = PANEL_IN + 1.9, height = (hiY - loY) * s_in + 2.5, units = "in", dpi = DPI,
         bg = "white", limitsize = FALSE)
}

### Main
inp <- normalizePath(opt$input, mustWork = FALSE)
fasta_mode <- file.exists(inp) && !dir.exists(inp)
if (!fasta_mode && !dir.exists(inp)) die("input folder or FASTA file not found: ", inp)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]), mustWork = FALSE))
no_dom <- data.table(start = integer(), end = integer(), strand = character(), domain = character())
no_cov <- data.table(cons_start = integer(), cons_end = integer())

# FASTA input: the protein domains of the sequences, with the protein step of the classifier (pantera_classify.R,
# next to this script: miniprot of the reference proteins and six-frame ORFs, hmmsearch of the domain models) and
# its domains table. The sequences go in as e1, e2..., so any header will do. NULL, with a warning, when the
# classifier, the libraries or the tools are not there.
fasta_domains <- function(seqs) {
  cls <- file.path(script_dir, "pantera_classify.R")
  home <- Sys.getenv("PANTERA_HOME", unset = dirname(script_dir))
  libdir <- if (!is.null(opt$libdir)) opt$libdir else file.path(home, "model", "hmm")
  need <- c(cls, file.path(libdir, "prot", c("pantera_v5.cal.hmm.gz", "ref.c70.faa.gz")))
  miss <- need[!file.exists(need)]
  tools <- c("miniprot", "hmmsearch")
  tmiss <- tools[!nzchar(Sys.which(tools))]
  if (length(miss) || length(tmiss)) {
    msg("WARNING: plots without domains; not found: ", paste(c(miss, tmiss), collapse = ", "),
        if (length(miss)) " (HMM libraries: -L, or PANTERA_HOME)" else "")
    return(NULL)
  }
  work <- tempfile("pantera_plot_"); dir.create(file.path(work, "chunks"), recursive = TRUE)
  on.exit(unlink(work, recursive = TRUE))
  source(cls, local = TRUE)
  fa <- file.path(work, "in.fa")
  writeLines(paste0(">e", seq_len(nrow(seqs)), "\n", seqs$seq), fa)
  all <- hc_split(fa, max(1L, as.integer(ceiling(nrow(seqs) / opt$threads))))
  lib <- list(prot_hmm = hc_unzip(need[2], work), ref = hc_unzip(need[3], work))
  chs <- split(all, by = "chunk")
  msg("searching the protein domains of ", nrow(seqs), " sequences (miniprot, hmmsearch)")
  res <- mclapply(chs, function(ch) {
    dir <- file.path(work, "chunks", ch$chunk[1]); dir.create(dir)
    hc_piece_prot(ch, dir, lib); TRUE
  }, mc.cores = opt$threads, mc.preschedule = FALSE)
  bad <- !vapply(res, isTRUE, TRUE)
  if (any(bad)) { msg("WARNING: plots without domains; the search failed: ", trimws(as.character(res[bad][[1]]))); return(NULL) }
  d <- hc_domains(work, names(chs), all[, .(id, input_id)])
  if (!nrow(d)) return(cbind(name = character(), no_dom))
  d[, .(name = seqs$name[as.integer(sub("^e", "", id))], start = as.integer(start), end = as.integer(end), strand, domain)]
}

if (fasta_mode) {
  seqs <- ffasta(inp)
  seqs <- seqs[nchar(seq) > 0]
  if (anyDuplicated(seqs$name)) die("sequence names repeated in ", inp, ": ", seqs$name[duplicated(seqs$name)][1])
  if (!is.null(opt$elements)) seqs <- seqs[grepl(opt$elements, name)]
  if (!nrow(seqs)) die("no element to plot")
  stats <- NULL; cops <- NULL
  doms <- if (is.null(opt$no_domains)) fasta_domains(seqs) else NULL
} else {
if (is.null(opt$lib_name)) {
  fas <- list.files(inp, "-pantera-final\\.fa$")
  if (length(fas) != 1) die("cannot autodetect the library name (", length(fas), " *-pantera-final.fa files); use -b")
  opt$lib_name <- sub("-pantera-final\\.fa$", "", fas)
}
lib <- opt$lib_name
fa_file <- file.path(inp, paste0(lib, "-pantera-final.fa"))
if (!file.exists(fa_file)) die("library not found: ", fa_file)
seqs <- ffasta(fa_file)
rj_file <- file.path(inp, paste0(lib, "-pantera-rejected.fa"))
if (!is.null(opt$rejected) && file.exists(rj_file) && file.size(rj_file) > 0) seqs <- rbind(seqs, ffasta(rj_file))
if (!is.null(opt$elements)) seqs <- seqs[grepl(opt$elements, name)]
if (!nrow(seqs)) die("no element to plot")

rd <- function(f, what) {
  if (!file.exists(f)) { msg("WARNING: ", basename(f), " not found (run made before panteraGA 2.2?): plots without ", what); return(NULL) }
  fread(f, sep = "\t", quote = "")
}
stats <- rd(file.path(inp, paste0(lib, "-pantera-final.stats.tsv")), "TSD and copies")
doms <- rd(file.path(inp, paste0(lib, "-pantera-domains.tsv")), "domains")
cops <- rd(file.path(inp, paste0(lib, "-pantera-copies.tsv")), "the copies track")
if (!is.null(cops)) cops <- cops[relation == "self" & !is.na(cons_start) & !is.na(cons_end)]
}

outd <- if (!is.null(opt$output)) opt$output else if (fasta_mode) paste0(inp, ".plots") else file.path(inp, "plots")
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
msg(nrow(seqs), " elements to plot in ", outd)
plot_one <- function(i) {
  nm <- seqs$name[i]
  st <- if (!is.null(stats) && nm %in% stats$name) as.list(stats[name == nm][1]) else NULL
  d <- if (!is.null(doms) && nrow(doms)) doms[name == nm, .(start, end, strand, domain)] else no_dom
  cv <- if (!is.null(cops)) cops[family == nm, .(cons_start, cons_end)] else no_cov
  f <- file.path(outd, paste0(safe_name(nm), ".", opt$format))
  r <- tryCatch({ plot_element(nm, seqs$seq[i], st, d, cv, f); "" }, error = function(e) conditionMessage(e))
  if (nzchar(r)) msg("WARNING ", nm, ": ", r)
  r
}
res <- mclapply(seq_len(nrow(seqs)), plot_one, mc.cores = opt$threads)
# A worker that died (out of memory, or a graphics device that does not survive the fork) returns no message:
# its elements are drawn again here, one at a time, where an error can be reported
lost <- which(vapply(res, function(r) !is.character(r) || inherits(r, "try-error"), TRUE))
if (length(lost) > 0) {
  why <- res[[lost[1]]]
  msg(length(lost), " plots not drawn by the parallel workers (",
      if (inherits(why, "try-error")) trimws(as.character(why)) else "a worker stopped without a message",
      "); drawing them again one at a time")
  res[lost] <- lapply(lost, plot_one)
}
failed <- sum(vapply(res, function(r) !is.character(r) || nzchar(r), TRUE))
msg(nrow(seqs) - failed, " plots written", if (failed) paste0("; ", failed, " failed") else "")
quit(status = if (failed) 1 else 0)
