#!/usr/bin/env Rscript
#
# Multi-regional bulk sequencing index of dispersion (R), computed from
# ALREADY-simulated tumopp population.tsv.gz files (no new tumopp runs).
#
# This reproduces the manuscript's multi-region bulk sampling method
# (metal_tumopp_script/figures.R: tumopp::sim_sample_biopsy(), nsam regions of
# ncell cells each, mu passenger mutations per division) applied to the
# existing single-driver-selection / neutral tumopp outputs under
# test_selection/results and test/results.
#
# Usage (env-var driven, matches the style of the other test_selection scripts):
#
#   TUMOPP_RESULTS_DIR=test_selection/results/qsub_single_cell_selection_20x50_mb1_mu5 \
#   TUMOPP_SCENARIO_LABEL="selection s=1" \
#   TUMOPP_BIRTH_EFFECT=1 \
#   TUMOPP_OUT_FILE=test_selection/multi-region/results/multi_region_bulk_mb1.tsv \
#   Rscript test_selection/multi-region/compute_multi_region_bulk_R.R
#
# See run_multi_region_bulk.sh for the driver that runs all four scenarios.

suppressPackageStartupMessages({
  library(tumopp)
  library(parallel)
})

env_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) default else value
}
env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) return(as.integer(default))
  as.integer(value)
}
env_num <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) return(as.numeric(default))
  as.numeric(value)
}

params <- list(
  results_dir    = env_chr("TUMOPP_RESULTS_DIR", NA_character_),
  scenario_label = env_chr("TUMOPP_SCENARIO_LABEL", NA_character_),
  birth_effect   = env_num("TUMOPP_BIRTH_EFFECT", 0),
  out_file       = env_chr("TUMOPP_OUT_FILE", NA_character_),
  n_trees        = env_int("TUMOPP_N_TREES", 100L),
  nrep_per_tree  = env_int("TUMOPP_NREP_PER_TREE", 10L),
  nsam           = env_int("TUMOPP_NSAM", 6L),
  ncell          = env_int("TUMOPP_NCELL", 100L),
  mu             = env_num("TUMOPP_PASSENGER_MU", 5.0),
  accel          = env_num("TUMOPP_ACCEL", 0.0),
  seed           = env_int("TUMOPP_TREE_SEED", 19937L),
  mc_cores       = env_int("TUMOPP_MC_CORES", 6L)
)
stopifnot(!is.na(params$results_dir), !is.na(params$scenario_label), !is.na(params$out_file))

population_files <- list.files(
  params$results_dir, pattern = "^population[.]tsv[.]gz$",
  recursive = TRUE, full.names = TRUE
)
tree_dirs <- dirname(population_files)
if (length(tree_dirs) == 0L) {
  stop("No population.tsv.gz found under: ", params$results_dir)
}

set.seed(params$seed)
n_use <- min(params$n_trees, length(tree_dirs))
tree_dirs <- sample(tree_dirs, n_use)

message(sprintf(
  "[%s] %d trees x %d biopsy resamples/tree (nsam=%d, ncell=%d, mu=%g), %d cores",
  params$scenario_label, n_use, params$nrep_per_tree, params$nsam, params$ncell,
  params$mu, params$mc_cores
))

one_tree <- function(tree_dir) {
  population <- tibble::as_tibble(read.delim(
    gzfile(file.path(tree_dir, "population.tsv.gz")), check.names = FALSE
  ))
  graph <- tumopp::make_igraph(population)
  res <- tumopp::sim_sample_biopsy(
    graph, population,
    mu = params$mu, accel = params$accel,
    nrep = params$nrep_per_tree, nsam = params$nsam, ncell = params$ncell
  )
  res$tree_dir <- basename(tree_dir)
  res
}

results <- parallel::mclapply(tree_dirs, function(d) {
  tryCatch(one_tree(d), error = function(e) {
    message("FAILED on ", d, ": ", conditionMessage(e))
    NULL
  })
}, mc.cores = params$mc_cores)

results <- results[!vapply(results, is.null, logical(1))]
out <- do.call(rbind, lapply(results, as.data.frame))
out$scenario <- params$scenario_label
out$birth_effect <- params$birth_effect
out$ncell <- params$ncell

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf(
  "[%s] wrote %d rows (%d trees) to %s. mean R = %.3f, median R = %.3f",
  params$scenario_label, nrow(out), n_use, params$out_file, mean(out$R), stats::median(out$R)
))
