#!/usr/bin/env Rscript
#
# Multi-region bulk index of dispersion (R) when ONE lineage acquires an
# elevated passenger mutation rate partway through growth (a "mutator"
# phenotype), analogous to compute_mutator_lineage_R.R's single-cell
# version but for nsam spatial regions of ncell cells each.
#
# No tumopp re-run is needed, for the same reason as the single-cell script:
# passenger mutations are a post-hoc overlay on the raw genealogy. This
# reuses the manuscript-spatial-parameter NEUTRAL trees already grown for
# the multi-region selection figure (test_selection/multi-region/results/
# qsub_tumopp_manuscript_20x50_mb0 -- i.e. birth_effect=0, no driver, grown
# with -D3 -Chex -k1e6 -Lconst -Pmindrag).
#
# This does NOT use tumopp::sim_sample_biopsy() (which only supports a
# single uniform mu across the whole tree) -- it reimplements the same
# underlying statistic with a non-uniform, edge-level mutation rate instead.
# Derivation: tumopp's own biopsy statistic for one region is
#   dista[region] = colSums(vaf)[region]
#                 = sum_edge (edge_betweenness(edge, region)/ncell * mut_edge)
#                 = (1/ncell) * sum_{cell in region} (sum_{edges on cell's
#                    path to root} mut_edge)
#                 = mean_{cell in region}(total mutation count for that cell)
# i.e. each region's statistic is just the MEAN of its ncell cells' own
# total (shared-ancestry) passenger-mutation counts -- so this can be
# computed directly without building an igraph at all, as long as mutation
# counts on shared trunk edges are drawn ONCE and reused by every cell
# that inherits them (not drawn independently per cell, unlike the
# single-cell script, where only each cell's own marginal count matters and
# sharing can't be observed).
#
# Usage:
#   Rscript test_mutation_rate/compute_mutator_lineage_multiregion_R.R
#   TUMOPP_MUTATOR_TIMING=1024 TUMOPP_MU_MULTIPLIER=5 TUMOPP_N_TREES=1000 \
#     Rscript test_mutation_rate/compute_mutator_lineage_multiregion_R.R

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
    file.path(repo_dir, "test_selection", "multi-region", "results",
              "qsub_tumopp_manuscript_20x50_mb0")),
  mutator_timing = env_int("TUMOPP_MUTATOR_TIMING", 2^10),
  mu_base = env_num("TUMOPP_PASSENGER_MU", 5.0),
  mu_multiplier = env_num("TUMOPP_MU_MULTIPLIER", 2.0),
  nsam = env_int("TUMOPP_NSAM", 6L),
  ncell = env_int("TUMOPP_NCELL", 100L),
  n_trees = env_int("TUMOPP_N_TREES", 1000L),
  seed = env_int("TUMOPP_ANALYSIS_SEED", 1L),
  mc_cores = env_int("TUMOPP_MC_CORES", max(1L, parallel::detectCores() - 1L)),
  out_file = env_chr("TUMOPP_OUT_FILE", "")
)
params$mu_mutator <- params$mu_base * params$mu_multiplier
if (identical(params$out_file, "")) {
  params$out_file <- file.path(
    repo_dir, "test_mutation_rate", "results",
    sprintf("mutator_lineage_multiregion_R_summary_x%g.tsv", params$mu_multiplier)
  )
}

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
  "%d trees, mutator introduced at %d cells, mu_base=%g, mu_mutator=%g (x%g), nsam=%d, ncell=%d",
  length(tree_dirs), params$mutator_timing, params$mu_base, params$mu_mutator,
  params$mu_multiplier, params$nsam, params$ncell
))

one_tree <- function(tree_dir) {
  population <- read.delim(gzfile(file.path(tree_dir, "population.tsv.gz")), check.names = FALSE)
  ancestor_vec <- integer(nrow(population))
  ancestor_vec[population$id] <- population$ancestor
  extant <- population[population$death == 0, , drop = FALSE]

  # --- founder cell: same reconstruction as compute_mutator_lineage_R.R ---
  nonorigin <- population[population$ancestor > 0L, , drop = FALSE]
  birth_times <- sort(unique(nonorigin$birth))
  k <- params$mutator_timing - 1L
  if (k < 1L || k > length(birth_times)) stop("mutator_timing out of range for ", tree_dir)
  target_birth <- birth_times[k]
  at_division <- nonorigin[nonorigin$birth == target_birth, , drop = FALSE]
  founder_id <- at_division$id[which.max(at_division$id)]

  # --- nsam spatial regions of ncell nearest cells each (uniform regions,
  # like tumopp::sample_uniform_regions but with base stats::kmeans) ---
  tbl <- extant[c("x", "y", "z", "id")]
  cen <- stats::kmeans(as.matrix(tbl[c("x", "y", "z")]), params$nsam, iter.max = 10L)$centers
  region_ids <- lapply(seq_len(params$nsam), function(i) {
    dd <- (tbl$x - cen[i, 1])^2 + (tbl$y - cen[i, 2])^2 + (tbl$z - cen[i, 3])^2
    tbl$id[order(dd)[seq_len(params$ncell)]]
  })

  # --- shared per-edge mutation counts (memoized): each edge (identified by
  # its child id) is drawn ONCE and reused by every sampled cell that
  # inherits it, matching real shared ancestry. mu is elevated only for
  # edges strictly below the founder (the founder's OWN edge -- the
  # division that created it -- stays at baseline rate; the mutator
  # phenotype only affects the founder's own subsequent divisions).
  edge_cache <- new.env(parent = emptyenv())
  is_strict_descendant_of_founder <- function(id) {
    cur <- id
    repeat {
      anc <- ancestor_vec[cur]
      if (anc == 0L) return(FALSE)
      if (anc == founder_id) return(TRUE)
      cur <- anc
    }
  }
  get_edge_count <- function(child_id) {
    key <- as.character(child_id)
    cached <- edge_cache[[key]]
    if (!is.null(cached)) return(cached)
    mu <- if (is_strict_descendant_of_founder(child_id)) params$mu_mutator else params$mu_base
    v <- rpois(1, mu)
    edge_cache[[key]] <- v
    v
  }
  total_mutations <- function(cell_id) {
    total <- 0L; cur <- cell_id
    repeat {
      anc <- ancestor_vec[cur]
      if (anc == 0L) break
      total <- total + get_edge_count(cur)
      cur <- anc
    }
    total
  }

  region_means <- vapply(region_ids, function(ids) {
    mean(vapply(ids, total_mutations, numeric(1)))
  }, numeric(1))
  mean_r <- mean(region_means)
  R <- if (mean_r > 0) stats::var(region_means) / mean_r else NA_real_

  # fraction of all nsam*ncell sampled cells that are mutator descendants
  all_ids <- unlist(region_ids)
  n_mutator <- sum(vapply(all_ids, is_strict_descendant_of_founder, logical(1)))

  data.frame(
    tree_dir = basename(tree_dir),
    founder_id = founder_id,
    n_mutator_descendants = n_mutator,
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
out$nsam <- params$nsam
out$ncell <- params$ncell

dir.create(dirname(params$out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, params$out_file, sep = "\t", quote = FALSE, row.names = FALSE)

message(sprintf(
  "Wrote %d rows to %s.\nmean R = %.3f, median R = %.3f, mean mutator-descendant fraction (of %d sampled) = %.1f%%",
  nrow(out), params$out_file, mean(out$R, na.rm = TRUE), stats::median(out$R, na.rm = TRUE),
  params$nsam * params$ncell, 100 * mean(out$n_mutator_descendants) / (params$nsam * params$ncell)
))
