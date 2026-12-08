#!/usr/bin/env Rscript
#
# Aggregate single-cell index of dispersion (R) across surface_boost values
# (results/qsub_single_cell_spatial_surface_20x50_x<boost>/, produced by
# qsub_single_cell_spatial_surface_20x50.sh), recomputed at a consistent
# passenger mutation rate (mu=5, matching the rest of the manuscript
# pipelines) directly from each replicate's recorded division depths -- mu
# only scales the independent Poisson draw layered on top of the tree, so
# this doesn't require re-running tumopp even if a batch was generated with
# a different TUMOPP_PASSENGER_MU.
#
# Usage:
#   Rscript test_spatial/compute_spatial_R.R
#   TUMOPP_PASSENGER_MU=5 Rscript test_spatial/compute_spatial_R.R

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]),
  mustWork = TRUE
))
results_dir <- file.path(script_dir, "results")

env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) return(as.numeric(default))
  as.numeric(value)
}
env_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) default else value
}
env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) return(as.integer(default))
  as.integer(value)
}

mu <- env_num("TUMOPP_PASSENGER_MU", 5.0)
seed <- env_int("TUMOPP_ANALYSIS_SEED", 1L)
out_file <- env_chr("TUMOPP_OUT_FILE", file.path(results_dir, "spatial_R_summary.tsv"))

batch_dirs <- list.files(
  results_dir, pattern = "^qsub_single_cell_spatial_surface_20x50_x",
  full.names = TRUE
)
if (length(batch_dirs) == 0L) {
  stop(
    "No qsub_single_cell_spatial_surface_20x50_x* directories found under ", results_dir,
    "\nRun qsub_single_cell_spatial_surface_20x50.sh (e.g. -v TUMOPP_SURFACE_BOOST=1/2/4) first."
  )
}
boost_values <- sub("^.*_x", "", basename(batch_dirs))

one_batch <- function(boost, root) {
  files <- list.files(root, pattern = "^all_single_cell_samples[.]tsv$",
                       recursive = TRUE, full.names = TRUE)
  if (length(files) == 0L) stop("No all_single_cell_samples.tsv found under: ", root)
  tables <- lapply(files, read.delim, check.names = FALSE)
  samples <- do.call(rbind, tables)

  set.seed(seed)
  by_seed <- split(samples$divisions, samples$seed)
  rows <- lapply(names(by_seed), function(s) {
    divisions <- by_seed[[s]]
    passenger_count <- rpois(length(divisions), mu * divisions)
    mean_p <- mean(passenger_count)
    R <- if (mean_p > 0) stats::var(passenger_count) / mean_p else NA_real_
    data.frame(surface_boost = boost, seed = as.integer(s), sample_cells = length(divisions),
               mean_passengers = mean_p, R = R)
  })
  do.call(rbind, rows)
}

out <- do.call(rbind, Map(one_batch, boost_values, batch_dirs))
out$mu <- mu

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message("Replicate counts by surface_boost:")
print(table(out$surface_boost))
agg <- aggregate(R ~ surface_boost, out, function(x) c(mean = mean(x), median = stats::median(x)))
message("Summary (mu = ", mu, "):")
print(agg)
message("Wrote: ", out_file)
