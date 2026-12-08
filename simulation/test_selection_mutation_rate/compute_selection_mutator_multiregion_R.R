#!/usr/bin/env Rscript
#
# Multi-region bulk index of dispersion (R) when the DRIVER clone (birth-rate
# advantage s) ALSO has an elevated passenger mutation rate (mutator
# phenotype) -- the multi-region counterpart of compute_selection_mutator_R.R.
#
# No tumopp re-run is needed: the existing manuscript-spatial-parameter
# selection trees used for the multi-region selection figure
# (test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb<s>,
# -D3 -Chex -k1e6 -Lconst -Pmindrag --mb=<s> -U1024) are reused. The
# statistic is the one derived in
# test_mutation_rate/compute_mutator_lineage_multiregion_R.R (each region's
# value = mean over its ncell cells of their total passenger count, shared
# trunk edges drawn ONCE and reused by every cell inheriting them), except
# that the founder is the driver cell recorded by tumopp (drivers.tsv.gz id)
# instead of a lineage reconstructed from a neutral tree.
#
# Mutation rate per edge (edge = the division that created its child cell):
#   mu_base * m  if the child is a strict descendant of the driver founder
#   mu_base      otherwise (incl. the founder's own edge)
#
# For every tree x region resample, the SAME nsam regions are used for all
# multipliers, so the multiplier m = 1 row is the selection-only scenario
# (should match test_selection/multi-region/results/
# multi_region_bulk_manuscript_mb<s>.tsv, which used tumopp::sim_sample_biopsy).
#
# Usage:
#   TUMOPP_BIRTH_EFFECT=1 TUMOPP_N_TREES=4 TUMOPP_MC_CORES=2 \
#     Rscript test_selection_mutation_rate/compute_selection_mutator_multiregion_R.R
# For all 1000 trees use the array job (TUMOPP_TASK_ID/TUMOPP_N_TASKS split
# the trees; outputs go to results/multiregion_mb<s>/...task<NN>.tsv):
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5 test_selection_mutation_rate/qsub_selection_mutator_multiregion_R.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1   test_selection_mutation_rate/qsub_selection_mutator_multiregion_R.sh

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
  nsam = env_int("TUMOPP_NSAM", 6L),
  ncell = env_int("TUMOPP_NCELL", 100L),
  nrep_per_tree = env_int("TUMOPP_NREP_PER_TREE", 1L),
  n_trees = env_int("TUMOPP_N_TREES", 1000L),
  task_id = env_int("TUMOPP_TASK_ID", 0L),       # 0 = all trees in one process
  n_tasks = env_int("TUMOPP_N_TASKS", 1L),
  seed = env_int("TUMOPP_ANALYSIS_SEED", 1L),
  mc_cores = env_int("TUMOPP_MC_CORES", max(1L, parallel::detectCores() - 1L)),
  out_file = env_chr("TUMOPP_OUT_FILE", "")
)
params$selection_dir <- env_chr("TUMOPP_SELECTION_DIR", file.path(
  repo_dir, "test_selection", "multi-region", "results",
  sprintf("qsub_tumopp_manuscript_20x50_mb%s", params$birth_effect)
))
if (identical(params$out_file, "")) {
  params$out_file <- if (params$task_id > 0L) {
    file.path(script_dir, "results", sprintf("multiregion_mb%s", params$birth_effect),
              sprintf("selection_mutator_multiregion_R_summary_mb%s_task%02d.tsv",
                      params$birth_effect, params$task_id))
  } else {
    file.path(script_dir, "results",
              sprintf("selection_mutator_multiregion_R_summary_mb%s.tsv", params$birth_effect))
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
  paste0("%d trees from %s\ns=%s, mu_base=%g, multipliers in driver clone: %s, ",
         "nsam=%d, ncell=%d, reps/tree=%d, mc_cores=%d"),
  length(tree_dirs), params$selection_dir, params$birth_effect, params$mu_base,
  paste0("x", params$mu_multipliers, collapse = ","), params$nsam, params$ncell,
  params$nrep_per_tree, params$mc_cores
))

one_tree <- function(i) {
  tree_dir <- tree_dirs[[i]]
  population <- read.delim(
    gzfile(file.path(tree_dir, "population.tsv.gz")),
    colClasses = c("integer", "integer", "integer", "integer", "integer",
                   "NULL", "numeric", "NULL")
  )
  drivers <- read.delim(gzfile(file.path(tree_dir, "drivers.tsv.gz")))
  if (nrow(drivers) != 1L) stop(nrow(drivers), " driver rows in ", tree_dir)
  founder_id <- as.integer(drivers$id[[1]])

  ancestor_vec <- integer(max(population$id))
  ancestor_vec[population$id] <- population$ancestor
  extant <- population[population$death == 0, c("x", "y", "z", "id")]
  rm(population)
  xyz <- as.matrix(extant[c("x", "y", "z")])

  set.seed(params$seed + tree_index[[i]])
  do.call(rbind, lapply(seq_len(params$nrep_per_tree), function(rep) {
    # --- nsam uniform regions of ncell nearest cells each (as in
    # compute_mutator_lineage_multiregion_R.R) ---
    cen <- stats::kmeans(xyz, params$nsam, iter.max = 10L)$centers
    region_ids <- lapply(seq_len(params$nsam), function(k) {
      dd <- (xyz[, 1] - cen[k, 1])^2 + (xyz[, 2] - cen[k, 2])^2 + (xyz[, 3] - cen[k, 3])^2
      extant$id[order(dd)[seq_len(params$ncell)]]
    })
    sampled <- unlist(region_ids)

    # --- path (edge child ids, cell -> root) of every sampled cell, and
    # whether each edge lies strictly below the driver founder ---
    paths <- vector("list", length(sampled))
    below <- vector("list", length(sampled))
    for (j in seq_along(sampled)) {
      path <- integer(0); cur <- sampled[j]
      repeat {
        anc <- ancestor_vec[cur]
        if (anc == 0L) break
        path <- c(path, cur); cur <- anc
      }
      p <- match(founder_id, path)
      paths[[j]] <- path
      below[[j]] <- if (is.na(p)) logical(length(path)) else seq_along(path) < p
    }
    edge_ids <- unlist(paths)
    edge_below <- unlist(below)
    first <- !duplicated(edge_ids)
    edges <- edge_ids[first]
    edges_below <- edge_below[first]
    path_idx <- lapply(paths, match, table = edges)
    region_of <- rep(seq_len(params$nsam), each = params$ncell)
    in_clone <- vapply(below, function(b) length(b) > 0L && b[[1]], logical(1)) |
      sampled == founder_id
    n_clone_by_region <- tabulate(region_of[in_clone], nbins = params$nsam)

    # --- shared per-edge passenger counts, one draw per edge per multiplier ---
    do.call(rbind, lapply(params$mu_multipliers, function(m) {
      counts <- stats::rpois(length(edges), params$mu_base * ifelse(edges_below, m, 1))
      totals <- vapply(path_idx, function(ix) sum(counts[ix]), numeric(1))
      region_means <- as.numeric(tapply(totals, region_of, mean))
      mean_r <- mean(region_means)
      data.frame(
        tree_dir = basename(tree_dir),
        repl = rep,
        mu_multiplier = m,
        founder_id = founder_id,
        n_driver_clone_sampled = sum(in_clone),
        n_regions_with_clone = sum(n_clone_by_region > 0L),
        max_region_clone_fraction = max(n_clone_by_region) / params$ncell,
        mean = mean_r,
        var = stats::var(region_means),
        R = if (mean_r > 0) stats::var(region_means) / mean_r else NA_real_
      )
    }))
  }))
}

results <- parallel::mclapply(seq_along(tree_dirs), function(i) {
  tryCatch(one_tree(i), error = function(e) {
    message("FAILED on ", tree_dirs[[i]], ": ", conditionMessage(e)); NULL
  })
}, mc.cores = params$mc_cores)
results <- results[!vapply(results, is.null, logical(1))]
if (length(results) == 0L) stop("All trees failed")
out <- do.call(rbind, results)
out$birth_effect <- as.numeric(params$birth_effect)
out$mu_base <- params$mu_base
out$nsam <- params$nsam
out$ncell <- params$ncell

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf("Wrote %d rows (%d trees) to %s", nrow(out), length(results), params$out_file))
print(aggregate(cbind(R, n_driver_clone_sampled) ~ mu_multiplier, out,
                function(x) round(c(mean = mean(x), median = stats::median(x)), 3)))
