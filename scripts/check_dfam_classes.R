#!/usr/bin/env Rscript
# Checks that every class panteraGA can give (column repeatmasker of model/label_map.tsv) is a class of the Dfam
# classification (https://github.com/Dfam-consortium/dfam-classification) that families can be assigned to.
#
#   Rscript scripts/check_dfam_classes.R                  against the copy in model/dfam_classes.tsv
#   Rscript scripts/check_dfam_classes.R TEClasses.tsv    against a release of the Dfam classification
#                                                         (releases/<version>/TEClasses.tsv); lists what changed
#                                                         from the copy in model/
#   Rscript scripts/check_dfam_classes.R TEClasses.tsv terms.tsv <version> --update
#                                                         also rewrites model/dfam_classes.tsv from that release
#                                                         (terms.tsv of the same version gives `assignable`)
# Exit status 1 when a class of label_map.tsv is missing from Dfam or cannot be assigned.
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
update <- "--update" %in% args
args <- setdiff(args, "--update")
home <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))))
rd <- function(f) fread(f, sep = "\t", quote = "", na.strings = NULL, colClasses = "character")
lmap <- rd(file.path(home, "model", "label_map.tsv"))
have <- rd(file.path(home, "model", "dfam_classes.tsv"))
dfam <- have
if (length(args) >= 1) {
  te <- rd(args[1])
  dfam <- te[, .(dfam_id = id, dfam_path = full_name,
                 repeatmasker = paste0(repeatmasker_type, fifelse(repeatmasker_subtype == "", "", "/"),
                                       repeatmasker_subtype))]
  if (length(args) >= 2) {
    tm <- rd(args[2])
    dfam[, assignable := toupper(tm$assignable[match(dfam_id, tm$id)])]
  } else {
    dfam[, assignable := fifelse(repeatmasker == "", "FALSE", "TRUE")]
  }
  dfam[, dfam_classification := if (length(args) >= 3) args[3] else "unknown"]
  old <- have[!dfam, on = "dfam_id"]
  new <- dfam[!have, on = "dfam_id"]
  ch <- merge(have, dfam, by = "dfam_id")[dfam_path.x != dfam_path.y | repeatmasker.x != repeatmasker.y]
  cat("Compared with model/dfam_classes.tsv (", have$dfam_classification[1], "): ", nrow(new), " new, ", nrow(old),
      " gone, ", nrow(ch), " with another path or RepeatMasker name\n", sep = "")
  if (nrow(new)) cat(paste0("  new   ", new$dfam_id, " ", new$repeatmasker, " ", new$dfam_path), sep = "\n")
  if (nrow(old)) cat(paste0("  gone  ", old$dfam_id, " ", old$repeatmasker, " ", old$dfam_path), sep = "\n")
  if (nrow(ch)) cat(paste0("  moved ", ch$dfam_id, " ", ch$repeatmasker.x, " -> ", ch$repeatmasker.y, " ; ",
                           ch$dfam_path.x, " -> ", ch$dfam_path.y), sep = "\n")
}
used <- unique(lmap$repeatmasker)
missing <- setdiff(used, dfam[repeatmasker != ""]$repeatmasker)
closed <- intersect(used, dfam[repeatmasker != "" & assignable != "TRUE"]$repeatmasker)
dup <- dfam[repeatmasker != ""][duplicated(repeatmasker)]$repeatmasker
cat(length(used), " classes in model/label_map.tsv; ", length(missing), " not in the Dfam classification, ",
    length(closed), " not assignable\n", sep = "")
if (length(missing)) cat(paste0("  missing: ", missing, " (label ", lmap$label[match(missing, lmap$repeatmasker)], ")"),
                         sep = "\n")
if (length(closed)) cat(paste0("  not assignable: ", closed), sep = "\n")
if (length(dup)) cat(paste0("  RepeatMasker name of more than one Dfam class: ", dup), sep = "\n")
bad <- length(missing) + length(closed) + length(dup) > 0
if (update && length(args) >= 1 && !bad) {
  fwrite(dfam[, .(dfam_id, dfam_path, repeatmasker, assignable, dfam_classification)],
         file.path(home, "model", "dfam_classes.tsv"), sep = "\t", quote = FALSE)
  cat("model/dfam_classes.tsv rewritten\n")
}
quit(status = if (bad) 1 else 0)
