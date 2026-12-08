#!/usr/bin/env Rscript
#
# Single-cell index of dispersion (R) when ONE lineage acquires an elevated
# passenger mutation rate partway through growth (a "mutator" phenotype),
# instead of the driver birth-rate advantage used in test_selection/.
#
# No tumopp re-run is needed: the passenger-mutation overlay (mu * divisions,
# Poisson) has always been a post-hoc R-side calculation on the raw
# genealogy (population.tsv.gz: x,y,z,id,ancestor,birth,death) -- tumopp
# itself never simulated these passengers. So "a lineage whose mutation rate
# changes partway through" only requires re-interpreting the EXISTING
# neutral trees under test/results/qsub_single_cell_neutral_20x50 with a
# non-uniform mu, split at a chosen founder cell.
#
# Founder-cell selection mirrors tumopp's own -U semantics (force_mutate on
# the daughter born when extant_cells_.size() first equals U), reconstructed
# from the tree: since the neutral runs have no death, extant count grows by
# exactly 1 per division, so the division event that brings it to
# TUMOPP_MUTATOR_TIMING cells is unambiguous. At that division, both the
# continuing "mother" and the "daughter" get fresh ids sharing the same
# ancestor + birth time; mother's id is assigned first (lower id), daughter
# second (higher id) -- see tissue.cpp's `mother->set_time_of_birth(...,
# ++id_tail_, ...); daughter->set_time_of_birth(..., ++id_tail_, ...)`. We
# pick the higher-id row to match tumopp's own convention of mutating the
# daughter (this choice barely matters under symmetric division, but is kept
# for fidelity to -U's semantics).
#
# Mutation model: every cell's passenger count is still Poisson(mu *
# divisions) in spirit, but divisions are split at the founder: edges from
# the root down to the founder (shared trunk, inherited by everyone) always
# accrue at the baseline rate; edges from the founder onward accrue at the
# baseline rate UNLESS the lineage is a descendant of the founder, in which
# case those edges accrue at the elevated (mutator) rate.
#
#   passenger_count ~ Poisson(mu_base * divisions_before_founder
#                              + mu_mutator * divisions_after_founder)
#
# where divisions_after_founder = 0 for non-descendants of the founder.
#
# Usage:
#   Rscript test_mutation_rate/compute_mutator_lineage_R.R
#   TUMOPP_MUTATOR_TIMING=1024 TUMOPP_MU_MULTIPLIER=2 TUMOPP_N_TREES=1000 \
#     Rscript test_mutation_rate/compute_mutator_lineage_R.R

script_dir <- dirname(normalizePath(
  sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]),
  mustWork = TRUE
))
repo_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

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
  neutral_dir = env_chr("TUMOPP_NEUTRAL_DIR",
    file.path(repo_dir, "test", "results", "qsub_single_cell_neutral_20x50")),
  mutator_timing = env_int("TUMOPP_MUTATOR_TIMING", 2^10),
  mu_base = env_num("TUMOPP_PASSENGER_MU", 5.0),
  mu_multiplier = env_num("TUMOPP_MU_MULTIPLIER", 2.0),
  sample_cells = env_int("TUMOPP_SAMPLE_N", 100L),
  n_trees = env_int("TUMOPP_N_TREES", 1000L),
  seed = env_int("TUMOPP_ANALYSIS_SEED", 1L),
  mc_cores = env_int("TUMOPP_MC_CORES", max(1L, parallel::detectCores() - 1L)),
  out_file = env_chr("TUMOPP_OUT_FILE", "")
)
if (identical(params$out_file, "")) {
  params$out_file <- file.path(
    repo_dir, "test_mutation_rate", "results",
    sprintf("mutator_lineage_R_summary_x%g.tsv", params$mu_multiplier)
  )
}
params$mu_mutator <- params$mu_base * params$mu_multiplier

population_files <- list.files(
  params$neutral_dir, pattern = "^population[.]tsv[.]gz$",
  recursive = TRUE, full.names = TRUE
)
if (length(population_files) == 0L) {
  stop("No population.tsv.gz found under: ", params$neutral_dir)
}
tree_dirs <- dirname(population_files)
set.seed(params$seed)
tree_dirs <- sample(tree_dirs, min(params$n_trees, length(tree_dirs)))

message(sprintf(
  "%d trees, mutator introduced at %d cells, mu_base=%g, mu_mutator=%g (x%g), sample_cells=%d",
  length(tree_dirs), params$mutator_timing, params$mu_base, params$mu_mutator,
  params$mu_multiplier, params$sample_cells
))

one_tree <- function(tree_dir) {
  population <- read.delim(gzfile(file.path(tree_dir, "population.tsv.gz")), check.names = FALSE)

  # ancestor lookup indexed directly by id (ids are a 1..nrow permutation)
  ancestor_vec <- integer(nrow(population))
  ancestor_vec[population$id] <- population$ancestor

  # --- find the founder cell: the division event that brings the extant
  # count (no death in these neutral runs, so this is monotonic) to
  # mutator_timing cells.
  nonorigin <- population[population$ancestor > 0L, , drop = FALSE]
  birth_times <- sort(unique(nonorigin$birth))
  k <- params$mutator_timing - 1L  # origin starts the count at 1
  if (k < 1L || k > length(birth_times)) {
    stop("mutator_timing out of range for tree ", tree_dir)
  }
  target_birth <- birth_times[k]
  at_division <- nonorigin[nonorigin$birth == target_birth, , drop = FALSE]
  founder_id <- at_division$id[which.max(at_division$id)]  # higher id = daughter, per tissue.cpp
  founder_depth <- {
    d <- 0L; cur <- founder_id
    repeat {
      anc <- ancestor_vec[cur]
      if (anc == 0L) break
      d <- d + 1L; cur <- anc
    }
    d
  }

  extant <- population[population$death == 0, , drop = FALSE]
  if (nrow(extant) < params$sample_cells) stop("Fewer extant cells than sample size in ", tree_dir)
  sampled <- extant[sample.int(nrow(extant), params$sample_cells), , drop = FALSE]

  # depth (divisions since root) and whether/where the lineage passes
  # through the founder
  divisions_total <- integer(nrow(sampled))
  divisions_after_founder <- integer(nrow(sampled))
  for (i in seq_len(nrow(sampled))) {
    d <- 0L; cur <- sampled$id[i]; is_desc <- FALSE
    repeat {
      if (!is_desc && cur == founder_id) is_desc <- TRUE
      anc <- ancestor_vec[cur]
      if (anc == 0L) break
      d <- d + 1L; cur <- anc
    }
    divisions_total[i] <- d
    divisions_after_founder[i] <- if (is_desc) d - founder_depth else 0L
  }
  divisions_before_founder <- divisions_total - divisions_after_founder

  lambda <- params$mu_base * divisions_before_founder + params$mu_mutator * divisions_after_founder
  passenger_count <- rpois(nrow(sampled), lambda)

  mean_p <- mean(passenger_count)
  R <- if (mean_p > 0) stats::var(passenger_count) / mean_p else NA_real_

  data.frame(
    tree_dir = basename(tree_dir),
    founder_id = founder_id,
    founder_depth = founder_depth,
    n_mutator_descendants = sum(divisions_after_founder > 0L),
    mean_passengers = mean_p,
    var_passengers = stats::var(passenger_count),
    R = R
  )
}

results <- parallel::mclapply(tree_dirs, function(d) {
  tryCatch(one_tree(d), error = function(e) {
    message("FAILED on ", d, ": ", conditionMessage(e)); NULL
  })
}, mc.cores = params$mc_cores)
results <- results[!vapply(results, is.null, logical(1))]
out <- do.call(rbind, results)
out$mutator_timing <- params$mutator_timing
out$mu_base <- params$mu_base
out$mu_mutator <- params$mu_mutator
out$mu_multiplier <- params$mu_multiplier

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf(
  "Wrote %d rows to %s.\nmean R = %.3f, median R = %.3f, mean mutator-descendant fraction (of 100 sampled) = %.1f%%",
  nrow(out), params$out_file, mean(out$R, na.rm = TRUE), stats::median(out$R, na.rm = TRUE),
  100 * mean(out$n_mutator_descendants) / params$sample_cells
))
