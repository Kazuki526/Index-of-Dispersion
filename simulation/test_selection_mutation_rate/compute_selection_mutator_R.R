#!/usr/bin/env Rscript
#
# Single-cell index of dispersion (R) when the DRIVER clone (birth-rate
# advantage s, test_selection/) ALSO acquires an elevated passenger mutation
# rate (mutator phenotype, test_mutation_rate/) at the same moment -- i.e. the
# combined effect of selection and mutation-rate change.
#
# No tumopp re-run is needed: the existing selection trees under
# test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb<s>_mu5
# are reused (manuscript spatial params, U = 2^10, N = 2^20). Passengers have
# always been a post-hoc R-side overlay on the genealogy, so the mutator is
# applied here exactly as in test_mutation_rate/compute_mutator_lineage_R.R,
# except that the founder is the driver cell recorded by tumopp itself
# (drivers.tsv.gz id), not reconstructed from a neutral tree.
#
#   passenger_count ~ Poisson(mu_base * divisions_before_founder
#                              + mu_base * m * divisions_after_founder)
#
# where divisions_after_founder = 0 for cells outside the driver clone.
#
# The 100 sampled cells are the same ones already drawn in each replicate's
# single_cell_sample.tsv, so the multiplier m = 1 row is the selection-only
# scenario (only the Poisson draw is redone). All multipliers are computed
# from one read of each tree.
#
# Usage:
#   TUMOPP_BIRTH_EFFECT=1 Rscript test_selection_mutation_rate/compute_selection_mutator_R.R
#   TUMOPP_BIRTH_EFFECT=0.5 TUMOPP_MU_MULTIPLIERS=1,2,5 TUMOPP_N_TREES=1000 \
#     Rscript test_selection_mutation_rate/compute_selection_mutator_R.R
# For the full 1000 trees use the array job (TUMOPP_TASK_ID/TUMOPP_N_TASKS
# split the trees; outputs go to results/mb<s>/...task<NN>.tsv):
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5 test_selection_mutation_rate/qsub_selection_mutator_R.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1   test_selection_mutation_rate/qsub_selection_mutator_R.sh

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
  birth_effect = env_chr("TUMOPP_BIRTH_EFFECT", "1"),
  mu_base = env_num("TUMOPP_PASSENGER_MU", 5.0),
  mu_multipliers = as.numeric(strsplit(env_chr("TUMOPP_MU_MULTIPLIERS", "1,2,5"), ",")[[1]]),
  n_trees = env_int("TUMOPP_N_TREES", 1000L),
  task_id = env_int("TUMOPP_TASK_ID", 0L),       # 0 = all trees in one process
  n_tasks = env_int("TUMOPP_N_TASKS", 1L),
  seed = env_int("TUMOPP_ANALYSIS_SEED", 1L),
  mc_cores = env_int("TUMOPP_MC_CORES", max(1L, parallel::detectCores() - 1L)),
  out_file = env_chr("TUMOPP_OUT_FILE", "")
)
params$selection_dir <- env_chr("TUMOPP_SELECTION_DIR", file.path(
  repo_dir, "test_selection", "results",
  sprintf("qsub_single_cell_selection_20x50_manuscript_mb%s_mu5", params$birth_effect)
))
if (identical(params$out_file, "")) {
  params$out_file <- if (params$task_id > 0L) {
    file.path(script_dir, "results", sprintf("mb%s", params$birth_effect),
              sprintf("selection_mutator_R_summary_mb%s_task%02d.tsv", params$birth_effect, params$task_id))
  } else {
    file.path(script_dir, "results",
              sprintf("selection_mutator_R_summary_mb%s.tsv", params$birth_effect))
  }
}

population_files <- list.files(
  params$selection_dir, pattern = "^population[.]tsv[.]gz$",
  recursive = TRUE, full.names = TRUE
)
if (length(population_files) == 0L) {
  stop("No population.tsv.gz found under: ", params$selection_dir)
}
tree_dirs <- sort(dirname(population_files))
tree_dirs <- tree_dirs[seq_len(min(params$n_trees, length(tree_dirs)))]
tree_index <- seq_along(tree_dirs)  # global index -> per-tree RNG seed, independent of chunking
if (params$task_id > 0L) {
  keep <- (tree_index - 1L) %% params$n_tasks == params$task_id - 1L
  tree_dirs <- tree_dirs[keep]
  tree_index <- tree_index[keep]
}

message(sprintf(
  "%d trees from %s\ns=%s, mu_base=%g, multipliers in driver clone: %s, mc_cores=%d",
  length(tree_dirs), params$selection_dir, params$birth_effect, params$mu_base,
  paste0("x", params$mu_multipliers, collapse = ","), params$mc_cores
))

one_tree <- function(i) {
  tree_dir <- tree_dirs[[i]]
  population <- read.delim(
    gzfile(file.path(tree_dir, "population.tsv.gz")),
    colClasses = c("NULL", "NULL", "NULL", "integer", "integer", "NULL", "NULL", "NULL")
  )
  drivers <- read.delim(gzfile(file.path(tree_dir, "drivers.tsv.gz")))
  if (nrow(drivers) != 1L) stop(nrow(drivers), " driver rows in ", tree_dir)
  founder_id <- as.integer(drivers$id[[1]])

  ancestor_vec <- integer(max(population$id))
  ancestor_vec[population$id] <- population$ancestor

  founder_depth <- {
    d <- 0L; cur <- founder_id
    repeat {
      anc <- ancestor_vec[cur]
      if (anc == 0L) break
      d <- d + 1L; cur <- anc
    }
    d
  }

  sampled <- read.delim(file.path(tree_dir, "single_cell_sample.tsv"))
  divisions_total <- integer(nrow(sampled))
  divisions_after_founder <- integer(nrow(sampled))
  for (j in seq_len(nrow(sampled))) {
    d <- 0L; cur <- sampled$id[j]; is_desc <- FALSE
    repeat {
      if (!is_desc && cur == founder_id) is_desc <- TRUE
      anc <- ancestor_vec[cur]
      if (anc == 0L) break
      d <- d + 1L; cur <- anc
    }
    divisions_total[j] <- d
    divisions_after_founder[j] <- if (is_desc) d - founder_depth else 0L
  }
  if (!identical(divisions_total, as.integer(sampled$divisions))) {
    stop("Recomputed division depths differ from single_cell_sample.tsv in ", tree_dir)
  }
  divisions_before_founder <- divisions_total - divisions_after_founder

  set.seed(params$seed + tree_index[[i]])
  do.call(rbind, lapply(params$mu_multipliers, function(m) {
    lambda <- params$mu_base * (divisions_before_founder + m * divisions_after_founder)
    passenger_count <- rpois(nrow(sampled), lambda)
    mean_p <- mean(passenger_count)
    data.frame(
      tree_dir = basename(tree_dir),
      mu_multiplier = m,
      founder_id = founder_id,
      founder_depth = founder_depth,
      n_driver_clone_sampled = sum(divisions_after_founder > 0L),
      mean_passengers = mean_p,
      var_passengers = stats::var(passenger_count),
      R = if (mean_p > 0) stats::var(passenger_count) / mean_p else NA_real_
    )
  }))
}

results <- parallel::mclapply(seq_along(tree_dirs), function(i) {
  tryCatch(one_tree(i), error = function(e) {
    message("FAILED on ", tree_dirs[[i]], ": ", conditionMessage(e)); NULL
  })
}, mc.cores = params$mc_cores)
results <- results[!vapply(results, is.null, logical(1))]
out <- do.call(rbind, results)
out$birth_effect <- as.numeric(params$birth_effect)
out$mu_base <- params$mu_base

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("Wrote %d rows (%d trees) to %s", nrow(out), length(results), params$out_file))
print(aggregate(cbind(R, n_driver_clone_sampled) ~ mu_multiplier, out,
                function(x) round(c(mean = mean(x), median = stats::median(x)), 3)))
