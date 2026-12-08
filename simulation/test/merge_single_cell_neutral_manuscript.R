#!/usr/bin/env Rscript
#
# Merge the manuscript-parameter single-cell NEUTRAL runs (no driver,
# -D3 -Chex -k1e6 -Lconst -Pmindrag, mu=5; produced by
#   qsub -v TUMOPP_BIRTH_EFFECT=0,TUMOPP_DRIVER_TIMING=0 test_selection/qsub_single_cell_selection_20x50.sh)
# into one 1000-row table, the replacement for
# test/single_cell_neutral_R_summary_1000.tsv (mu=1, tumopp defaults -k100).
# Keeps every column of single_cell_selection_summary.tsv (incl. run_id,
# seed, index_of_dispersion) plus replicate / summary_file, like the old file.
#
# Usage:
#   Rscript test/merge_single_cell_neutral_manuscript.R

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]),
  mustWork = TRUE
))
repo_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

in_dir <- Sys.getenv("TUMOPP_NEUTRAL_DIR", unset = file.path(
  repo_dir, "test_selection", "results", "qsub_single_cell_selection_20x50_manuscript_mb0_mu5"))
out_file <- Sys.getenv("TUMOPP_OUT_FILE", unset = file.path(
  repo_dir, "test", "single_cell_neutral_manuscript_R_summary_1000.tsv"))

files <- sort(Sys.glob(file.path(in_dir, "*", "single_cell_selection_summary.tsv")))
if (length(files) == 0L) stop("No single_cell_selection_summary.tsv under ", in_dir)
d <- do.call(rbind, lapply(files, read.delim, check.names = FALSE))
d <- d[order(d$seed), , drop = FALSE]
stopifnot(all(d$birth_effect == 0), all(d$n_drivers_recorded == 0), !anyDuplicated(d$seed))
d <- cbind(replicate = seq_len(nrow(d)), d,
           summary_file = substring(files[order(d$seed)], nchar(repo_dir) + 2L))

write.table(d, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("Wrote %d rows to %s (median R = %.3f, mean R = %.3f, P(chisq p<0.05) = %.3f)",
                nrow(d), out_file, stats::median(d$index_of_dispersion),
                mean(d$index_of_dispersion), mean(d$p_value < 0.05)))
if (nrow(d) != 1000L) warning("Expected 1000 replicates, found ", nrow(d))
