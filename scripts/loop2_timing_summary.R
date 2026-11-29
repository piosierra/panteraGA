#!/usr/bin/env Rscript
# Summarises the loop 2 timing file that panteraGA writes when run with -d.
#   Rscript scripts/loop2_timing_summary.R <output folder> [threads used]
# loop2_mafft_timing.tsv has one row per loop-2 cluster: cluster (number), n_copies (copies in the cluster),
# n_seqs (sequences aligned, one per locus), mean_len and max_len (bp), aln_len (alignment columns),
# seconds (mafft), total_s (whole task: alignment, consensus, TSD...), t_start and t_end (epoch seconds), pid.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
if (length(args) < 1) stop("Usage: loop2_timing_summary.R <output folder> [threads used]")
m <- fread(file.path(args[1], "loop2_mafft_timing.tsv"))
threads <- if (length(args) > 1) as.numeric(args[2]) else NA

wall <- max(m$t_end) - min(m$t_start)
busy <- sum(m$t_end - m$t_start)
cat(sprintf("Loop 2 alignment wall time: %.0f s (%.1f min)\n", wall, wall / 60))
cat(sprintf("Sum of task times: %.0f s; average busy workers: %.1f%s\n",
            busy, busy / wall, if (is.na(threads)) "" else sprintf(" of %g", threads)))
cat(sprintf("Of the task time: mafft %.0f%%, rest (consensus, TSD...) %.0f%%\n",
            100 * sum(m$seconds, na.rm = TRUE) / busy, 100 * (busy - sum(m$seconds, na.rm = TRUE)) / busy))

# How many tasks were running over time, and the time spent with few running
ev <- rbind(data.table(t = m$t_start, d = 1), data.table(t = m$t_end, d = -1))[order(t, -d)]
ev[, active := cumsum(d)]
ev[, dt := shift(t, type = "lead") - t]
ev <- ev[!is.na(dt)]
for (k in c(1, 2, 4)) {
  cat(sprintf("Time with at most %d task(s) running: %.0f s (%.0f%% of loop 2)\n",
              k, ev[active <= k, sum(dt)], 100 * ev[active <= k, sum(dt)] / wall))
}

cat(sprintf("\nAlignments: %d; mafft total %.0f s\n", nrow(m), sum(m$seconds, na.rm = TRUE)))
setorder(m, -seconds)
top <- head(m, 10)
cat(sprintf("The 10 slowest take %.0f%% of all mafft time:\n",
            100 * sum(top$seconds, na.rm = TRUE) / sum(m$seconds, na.rm = TRUE)))
print(top[, .(cluster, n_seqs, mean_len, aln_len, seconds, total_s)], row.names = FALSE)
