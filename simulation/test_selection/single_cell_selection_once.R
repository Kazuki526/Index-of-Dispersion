#!/usr/bin/env Rscript
#
# Run ONE tumopp replicate + compute single-cell index of dispersion (R).
#
# Uses the manuscript's spatial-growth parameters (metal_tumopp_script/
# figures.R: -D3 -Chex -k1e6 -Lconst -Pmindrag), matching
# test_selection/multi-region/run_tumopp_manuscript_once.R. Earlier runs
# under test_selection/results/qsub_single_cell_selection_20x50_mb<X>[_mu5]
# used tumopp's plain defaults (-Cmoore -Prandom -k100) instead -- those are
# kept for reference/comparison; new runs land under
# qsub_single_cell_selection_20x50_manuscript_mb<X>_mu<mu> (see
# qsub_single_cell_selection_20x50.sh) so the two parameter sets never mix.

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
  seed = env_int("TUMOPP_SEED", 20260701L),
  max_cells = env_int("TUMOPP_N_MAX", 2^20),
  sample_cells = env_int("TUMOPP_SAMPLE_N", 100L),
  passenger_mu = env_num("TUMOPP_PASSENGER_MU", 5.0),
  gamma_shape = env_num("TUMOPP_GAMMA_SHAPE", 1e6),
  driver_timing = env_int("TUMOPP_DRIVER_TIMING", 2^10),
  birth_effect = env_num("TUMOPP_BIRTH_EFFECT", 1.0),
  dimensions = env_int("TUMOPP_DIMENSIONS", 3L),
  coord = env_chr("TUMOPP_COORD", "hex"),
  local = env_chr("TUMOPP_LOCAL", "const"),
  path = env_chr("TUMOPP_PATH", "mindrag"),
  out_root = env_chr("TUMOPP_OUT_ROOT", file.path(repo_dir, "test_selection", "results"))
)

dir.create(params$out_root, recursive = TRUE, showWarnings = FALSE)

run_id <- sprintf(
  "single_cell_selection_N%d_U%d_mb%.3g_seed%d",
  params$max_cells,
  params$driver_timing,
  params$birth_effect,
  params$seed
)
outdir <- file.path(params$out_root, run_id)
if (dir.exists(outdir)) {
  stop("Output directory already exists: ", outdir,
       "\nMove it aside or set a different TUMOPP_SEED/TUMOPP_OUT_ROOT.")
}

tumopp_bin <- Sys.which("tumopp")
if (identical(unname(tumopp_bin), "")) {
  stop("tumopp was not found in PATH. Run test_selection/run_single_cell_selection_once.sh ",
       "so tumopp_env_command.sh is sourced first.")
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

tumopp_args <- c(
  sprintf("-D%d", params$dimensions),
  sprintf("-C%s", params$coord),
  sprintf("-L%s", params$local),
  sprintf("-P%s", params$path),
  sprintf("-N%d", params$max_cells),
  sprintf("-k%.15g", params$gamma_shape),
  sprintf("-U%d", params$driver_timing),
  sprintf("--mb=%.15g", params$birth_effect),
  sprintf("--seed=%d", params$seed),
  "-o", outdir
)

message("Running: ", tumopp_bin, " ", paste(tumopp_args, collapse = " "))
status <- system2(tumopp_bin, tumopp_args)
if (!identical(status, 0L)) {
  stop("tumopp failed with status: ", status)
}

population_file <- file.path(outdir, "population.tsv.gz")
drivers_file <- file.path(outdir, "drivers.tsv.gz")
if (!file.exists(population_file)) {
  stop("Missing tumopp output: ", population_file)
}

population <- read.delim(gzfile(population_file), check.names = FALSE)
extant <- population[population$death == 0, , drop = FALSE]
if (nrow(extant) < params$sample_cells) {
  stop("Fewer extant cells than requested sample size.")
}

drivers <- if (file.exists(drivers_file)) {
  read.delim(gzfile(drivers_file), check.names = FALSE)
} else {
  data.frame()
}

set.seed(params$seed)
sampled <- extant[sample.int(nrow(extant), params$sample_cells), , drop = FALSE]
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

summary <- data.frame(
  run_id = run_id,
  seed = params$seed,
  max_cells = params$max_cells,
  coord = params$coord,
  local = params$local,
  path = params$path,
  sample_cells = nrow(sampled),
  passenger_mu = params$passenger_mu,
  gamma_shape = params$gamma_shape,
  driver_timing = params$driver_timing,
  birth_effect = params$birth_effect,
  n_drivers_recorded = nrow(drivers),
  mean_passengers = mean_passengers,
  variance_passengers = stats::var(sampled$passenger_count),
  index_of_dispersion = index_of_dispersion,
  chisq = chisq,
  df = nrow(sampled) - 1,
  p_value = p_value,
  tumopp = unname(tumopp_bin),
  outdir = outdir
)

write.table(summary, file.path(outdir, "single_cell_selection_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sampled, file.path(outdir, "single_cell_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(params = params, summary = summary, sampled = sampled, drivers = drivers),
        file.path(outdir, "single_cell_selection_result.rds"))

print(summary)
