#!/usr/bin/env Rscript
#
# Spatial growth model: surface_boost (custom tumopp build under
# tumopp_surface/, see tumopp_surface_src/). Instead of comparing tumopp's
# built-in -L modes (step/const/linear -- archived under arc/test_spatial/,
# which only affect insertion SUCCESS/FAILURE, never the division rate
# itself: positional_value() was an unimplemented stub always returning 1.0),
# this uses the new --surface_boost option, which multiplies the birth rate
# by a chosen factor for cells with >=1 empty neighbor (surface) relative to
# fully-surrounded (interior) cells -- a clean, explicit rate ratio instead
# of an emergent, unparameterized one.
#
# Always run with -Lconst -Pmindrag: insertion then never fails on its own,
# so surface_boost's rate difference is the only effect in play (-Lstep/
# -Llinear have their own accept/reject logic that would otherwise also
# affect effective growth, confounding the comparison).
#
# Usage (env-var driven, matches the style of the other test_* scripts):
#   TUMOPP_SURFACE_BOOST=2 TUMOPP_REPS=1 TUMOPP_N_MAX=10000 \
#     bash test_spatial/run_single_cell_spatial_once.sh

cmd_args <- commandArgs(trailingOnly = FALSE)
script_arg <- cmd_args[grep("^--file=", cmd_args)][1]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
script_dir <- dirname(script_path)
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
  base_seed = env_int("TUMOPP_SEED", 20260701L),
  reps = env_int("TUMOPP_REPS", 50L),
  max_cells = env_int("TUMOPP_N_MAX", 2^20),
  sample_cells = env_int("TUMOPP_SAMPLE_N", 100L),
  passenger_mu = env_num("TUMOPP_PASSENGER_MU", 5.0),
  gamma_shape = env_num("TUMOPP_GAMMA_SHAPE", 100.0),
  coord_model = env_chr("TUMOPP_COORD", "moore"),
  local_model = env_chr("TUMOPP_LOCAL", "const"),
  path_model = env_chr("TUMOPP_PATH", "mindrag"),
  surface_boost = env_num("TUMOPP_SURFACE_BOOST", 1.0),
  tumopp_bin = env_chr("TUMOPP_BIN",
    file.path(Sys.getenv("HOME"), "IoD", "tumopp_surface", "bin", "tumopp")),
  out_root = env_chr("TUMOPP_OUT_ROOT", file.path(repo_dir, "test_spatial", "results"))
)

if (params$reps < 1L) {
  stop("TUMOPP_REPS must be >= 1.")
}
if (!file.exists(params$tumopp_bin)) {
  stop("tumopp (surface_boost build) not found at: ", params$tumopp_bin,
       "\nBuild it first (see tumopp_surface_src/ and CMAKE_INSTALL_PREFIX=",
       file.path(Sys.getenv("HOME"), "IoD", "tumopp_surface"),
       "), or set TUMOPP_BIN to point at it.")
}

dir.create(params$out_root, recursive = TRUE, showWarnings = FALSE)

batch_id <- sprintf(
  "single_cell_spatial_surface%.3g_%03dreps_N%d_seed%d",
  params$surface_boost,
  params$reps,
  params$max_cells,
  params$base_seed
)
batch_dir <- file.path(params$out_root, batch_id)
if (!dir.exists(batch_dir)) {
  dir.create(batch_dir, recursive = TRUE)
}

division_depths <- function(population, cell_ids) {
  ancestor_by_id <- setNames(as.integer(population$ancestor), as.character(population$id))
  one_depth <- function(cell_id) {
    depth <- 0L
    current <- as.character(cell_id)
    repeat {
      ancestor <- ancestor_by_id[[current]]
      if (is.null(ancestor) || is.na(ancestor) || ancestor == 0L) return(depth)
      depth <- depth + 1L
      current <- as.character(ancestor)
    }
  }
  vapply(cell_ids, one_depth, integer(1))
}

add_radius_columns <- function(df) {
  df$radius <- sqrt(df$x^2 + df$y^2 + df$z^2)
  df
}

run_one_replicate <- function(rep_id) {
  seed <- params$base_seed + rep_id - 1L
  run_id <- sprintf("rep%03d_seed%d", rep_id, seed)
  outdir <- file.path(batch_dir, run_id)

  tumopp_args <- c(
    "-D3",
    sprintf("-C%s", params$coord_model),
    sprintf("-L%s", params$local_model),
    sprintf("-P%s", params$path_model),
    sprintf("-N%d", params$max_cells),
    sprintf("-k%.15g", params$gamma_shape),
    sprintf("--surface_boost=%.15g", params$surface_boost),
    sprintf("--seed=%d", seed),
    "-o", outdir
  )

  message(sprintf("[%d/%d] Running: %s %s",
                  rep_id, params$reps, params$tumopp_bin, paste(tumopp_args, collapse = " ")))
  status <- system2(params$tumopp_bin, tumopp_args)
  if (!identical(status, 0L)) {
    stop("tumopp failed in ", run_id, " with status: ", status)
  }

  population_file <- file.path(outdir, "population.tsv.gz")
  if (!file.exists(population_file)) {
    stop("Missing tumopp output: ", population_file)
  }

  population <- read.delim(gzfile(population_file), check.names = FALSE)
  population <- add_radius_columns(population)
  extant <- population[population$death == 0, , drop = FALSE]
  if (nrow(extant) < params$sample_cells) {
    stop("Fewer extant cells than requested sample size in ", run_id, ".")
  }

  set.seed(seed)
  sampled <- extant[sample.int(nrow(extant), params$sample_cells), , drop = FALSE]
  sampled$replicate <- rep_id
  sampled$seed <- seed
  sampled$divisions <- division_depths(population, sampled$id)
  sampled$passenger_count <- rpois(
    n = nrow(sampled),
    lambda = params$passenger_mu * sampled$divisions
  )

  mean_passengers <- mean(sampled$passenger_count)
  index_of_dispersion <- if (mean_passengers > 0) {
    stats::var(sampled$passenger_count) / mean_passengers
  } else {
    NA_real_
  }
  chisq <- (nrow(sampled) - 1) * index_of_dispersion
  p_value <- stats::pchisq(chisq, df = nrow(sampled) - 1, lower.tail = FALSE)

  extant_radius_q80 <- as.numeric(stats::quantile(extant$radius, probs = 0.8, names = FALSE))
  sampled$is_outer_final <- sampled$radius >= extant_radius_q80

  summary <- data.frame(
    replicate = rep_id,
    run_id = run_id,
    seed = seed,
    max_cells = params$max_cells,
    sample_cells = nrow(sampled),
    passenger_mu = params$passenger_mu,
    gamma_shape = params$gamma_shape,
    coord_model = params$coord_model,
    local_model = params$local_model,
    path_model = params$path_model,
    surface_boost = params$surface_boost,
    mean_passengers = mean_passengers,
    variance_passengers = stats::var(sampled$passenger_count),
    index_of_dispersion = index_of_dispersion,
    chisq = chisq,
    df = nrow(sampled) - 1,
    p_value = p_value,
    mean_divisions = mean(sampled$divisions),
    variance_divisions = stats::var(sampled$divisions),
    mean_sample_radius = mean(sampled$radius),
    max_extant_radius = max(extant$radius),
    extant_radius_q80 = extant_radius_q80,
    sampled_outer_fraction = mean(sampled$is_outer_final),
    tumopp = params$tumopp_bin,
    outdir = outdir
  )

  write.table(summary, file.path(outdir, "single_cell_spatial_summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(sampled, file.path(outdir, "single_cell_sample.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  saveRDS(list(params = params, summary = summary, sampled = sampled),
          file.path(outdir, "single_cell_spatial_result.rds"))

  list(summary = summary, sampled = sampled)
}

results <- lapply(seq_len(params$reps), run_one_replicate)
all_summary <- do.call(rbind, lapply(results, `[[`, "summary"))
all_sampled <- do.call(rbind, lapply(results, `[[`, "sampled"))

write.table(all_summary, file.path(batch_dir, "all_single_cell_spatial_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(all_sampled, file.path(batch_dir, "all_single_cell_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(params = params, summary = all_summary, sampled = all_sampled),
        file.path(batch_dir, "all_single_cell_spatial_results.rds"))

print(all_summary)
message("Finished ", params$reps, " spatial single-cell replicates.")
message("Batch output: ", batch_dir)
