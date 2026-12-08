#!/usr/bin/env Rscript
#
# Multi-region bulk index of dispersion (R) for the surface_boost spatial
# growth model, reusing the SAME population.tsv.gz trees already produced by
# qsub_single_cell_spatial_surface_20x50.sh (the single-cell pipeline) --
# no tumopp re-run needed, since multi-region bulk sampling (nsam spatial
# regions of ncell cells) is just a different way of sampling the SAME
# underlying genealogy, not something that depends on how it was simulated.
#
# Uses tumopp::sim_sample_biopsy() directly (uniform mu across the whole
# tree), unlike test_mutation_rate/compute_mutator_lineage_multiregion_R.R,
# which needed a custom non-uniform-mu reimplementation because it required
# a different mu before/after a chosen founder cell.
#
# Usage (one TUMOPP_SURFACE_BOOST value per call, matching the directories
# written by qsub_single_cell_spatial_surface_20x50.sh):
#   TUMOPP_SURFACE_BOOST=1 Rscript test_spatial/compute_spatial_multiregion_R.R
#   TUMOPP_SURFACE_BOOST=2 Rscript test_spatial/compute_spatial_multiregion_R.R
#   TUMOPP_SURFACE_BOOST=4 Rscript test_spatial/compute_spatial_multiregion_R.R

suppressPackageStartupMessages({
  library(tumopp)
  library(parallel)
})

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]),
  mustWork = TRUE
))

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
env_chr <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (identical(value, "")) default else value
}

params <- list(
  surface_boost = env_num("TUMOPP_SURFACE_BOOST", 1.0),
  mu = env_num("TUMOPP_PASSENGER_MU", 5.0),
  accel = env_num("TUMOPP_ACCEL", 0.0),
  nsam = env_int("TUMOPP_NSAM", 6L),
  ncell = env_int("TUMOPP_NCELL", 100L),
  n_trees = env_int("TUMOPP_N_TREES", 200L),
  nrep_per_tree = env_int("TUMOPP_NREP_PER_TREE", 5L),
  seed = env_int("TUMOPP_TREE_SEED", 1L),
  mc_cores = env_int("TUMOPP_MC_CORES", max(1L, parallel::detectCores() - 1L))
)
params$results_dir <- env_chr("TUMOPP_RESULTS_DIR", file.path(
  script_dir, "results",
  sprintf("qsub_single_cell_spatial_surface_20x50_x%g", params$surface_boost)
))
params$out_file <- env_chr("TUMOPP_OUT_FILE", file.path(
  script_dir, "results",
  sprintf("spatial_multiregion_R_summary_x%g.tsv", params$surface_boost)
))

population_files <- list.files(
  params$results_dir, pattern = "^population[.]tsv[.]gz$",
  recursive = TRUE, full.names = TRUE
)
if (length(population_files) == 0L) {
  stop("No population.tsv.gz found under: ", params$results_dir)
}
tree_dirs <- dirname(population_files)
set.seed(params$seed)
n_use <- min(params$n_trees, length(tree_dirs))
tree_dirs <- sample(tree_dirs, n_use)

message(sprintf(
  "[surface_boost=%g] %d trees x %d biopsy resamples/tree (nsam=%d, ncell=%d, mu=%g), %d cores",
  params$surface_boost, n_use, params$nrep_per_tree, params$nsam, params$ncell,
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
    message("FAILED on ", d, ": ", conditionMessage(e)); NULL
  })
}, mc.cores = params$mc_cores)
results <- results[!vapply(results, is.null, logical(1))]
out <- do.call(rbind, lapply(results, as.data.frame))
out$surface_boost <- params$surface_boost

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf(
  "[surface_boost=%g] wrote %d rows (%d trees) to %s. mean R = %.3f, median R = %.3f",
  params$surface_boost, nrow(out), n_use, params$out_file, mean(out$R), stats::median(out$R)
))
