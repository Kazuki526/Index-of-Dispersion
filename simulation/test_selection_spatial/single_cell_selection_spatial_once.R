#!/usr/bin/env Rscript
#
# Run ONE tumopp replicate combining selection (driver clone with birth-rate
# advantage s, introduced at 2^10 cells; test_selection/) with the
# surface_boost spatial model (surface cells divide surface_boost times faster
# than fully-surrounded interior cells; test_spatial/), then compute the
# single-cell index of dispersion (R).
#
# Uses the surface_boost tumopp build (tumopp_surface/bin/tumopp, see
# test_spatial/README.md). The two effects multiply: a cell's birth rate is
# (1 + s if in the driver clone else 1) * (surface_boost if it has >=1 empty
# neighbor else 1).
#
# Growth parameters are the manuscript's (-D3 -Chex -k1e6 -Lconst -Pmindrag),
# i.e. the same as test_selection/single_cell_selection_once.R -- NOT
# test_spatial's (-Cmoore -k100) -- so that with the same seeds,
# surface_boost = 1 reproduces the existing selection-only trees under
# test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb<s>_mu5
# exactly (surface_boost = 1 is bit-for-bit identical to unmodified tumopp).
# TUMOPP_BIRTH_EFFECT=0 runs without a driver (spatial-only reference under
# the same growth parameters).
#
# population.tsv.gz / drivers.tsv.gz are kept so that multi-region R and the
# mutator overlay can be computed post hoc, like the other test_* analyses.
#
# Usage:
#   TUMOPP_SEED=20260701 TUMOPP_BIRTH_EFFECT=1 TUMOPP_SURFACE_BOOST=2 TUMOPP_N_MAX=10000 \
#     bash test_selection_spatial/run_single_cell_selection_spatial_once.sh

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
  surface_boost = env_num("TUMOPP_SURFACE_BOOST", 2.0),
  dimensions = env_int("TUMOPP_DIMENSIONS", 3L),
  coord = env_chr("TUMOPP_COORD", "hex"),
  local = env_chr("TUMOPP_LOCAL", "const"),
  path = env_chr("TUMOPP_PATH", "mindrag"),
  tumopp_bin = env_chr("TUMOPP_BIN",
    file.path(Sys.getenv("HOME"), "IoD", "tumopp_surface", "bin", "tumopp")),
  out_root = env_chr("TUMOPP_OUT_ROOT", file.path(repo_dir, "test_selection_spatial", "results"))
)
has_driver <- params$birth_effect != 0
driver_timing <- if (has_driver) params$driver_timing else 0L

if (!file.exists(params$tumopp_bin)) {
  stop("tumopp (surface_boost build) not found at: ", params$tumopp_bin,
       "\nSee test_spatial/README.md, or set TUMOPP_BIN.")
}

dir.create(params$out_root, recursive = TRUE, showWarnings = FALSE)

run_id <- sprintf(
  "single_cell_selection_spatial_N%d_U%d_mb%.3g_x%.3g_seed%d",
  params$max_cells,
  driver_timing,
  params$birth_effect,
  params$surface_boost,
  params$seed
)
outdir <- file.path(params$out_root, run_id)
if (dir.exists(outdir)) {
  stop("Output directory already exists: ", outdir,
       "\nMove it aside or set a different TUMOPP_SEED/TUMOPP_OUT_ROOT.")
}

tumopp_args <- c(
  sprintf("-D%d", params$dimensions),
  sprintf("-C%s", params$coord),
  sprintf("-L%s", params$local),
  sprintf("-P%s", params$path),
  sprintf("-N%d", params$max_cells),
  sprintf("-k%.15g", params$gamma_shape),
  if (has_driver) c(sprintf("-U%d", params$driver_timing),
                    sprintf("--mb=%.15g", params$birth_effect)),
  sprintf("--surface_boost=%.15g", params$surface_boost),
  sprintf("--seed=%d", params$seed),
  "-o", outdir
)

message("Running: ", params$tumopp_bin, " ", paste(tumopp_args, collapse = " "))
status <- system2(params$tumopp_bin, tumopp_args)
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
if (has_driver && nrow(drivers) != 1L) {
  stop(nrow(drivers), " driver rows recorded in ", drivers_file, " (expected 1)")
}

# ancestor lookup by integer id; a cell's id is always larger than its
# ancestor's, so depth and driver-clone membership fill in one ascending pass
ancestor_vec <- integer(max(population$id))
ancestor_vec[population$id] <- as.integer(population$ancestor)
if (any(population$ancestor >= population$id)) stop("Found ancestor id >= cell id in ", outdir)
founder_id <- if (has_driver) as.integer(drivers$id[[1]]) else NA_integer_
depth <- integer(length(ancestor_vec))
in_clone <- logical(length(ancestor_vec))
for (id in sort(population$id)) {
  anc <- ancestor_vec[id]
  if (anc > 0L) {
    depth[id] <- depth[anc] + 1L
    in_clone[id] <- in_clone[anc]
  }
  if (!is.na(founder_id) && id == founder_id) in_clone[id] <- TRUE
}

surface_r <- sqrt(extant$x^2 + extant$y^2 + extant$z^2)
outer <- surface_r >= stats::quantile(surface_r, 0.8, names = FALSE)

set.seed(params$seed)
sampled <- extant[sample.int(nrow(extant), params$sample_cells), , drop = FALSE]
sampled$divisions <- depth[sampled$id]
sampled$in_driver_clone <- in_clone[sampled$id]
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
  driver_timing = driver_timing,
  birth_effect = params$birth_effect,
  surface_boost = params$surface_boost,
  n_drivers_recorded = nrow(drivers),
  founder_id = founder_id,
  driver_clone_fraction = mean(in_clone[extant$id]),
  driver_clone_outer_fraction = if (has_driver) mean(in_clone[extant$id[outer]]) else NA_real_,
  n_driver_clone_sampled = sum(sampled$in_driver_clone),
  mean_passengers = mean_passengers,
  variance_passengers = stats::var(sampled$passenger_count),
  index_of_dispersion = index_of_dispersion,
  chisq = chisq,
  df = nrow(sampled) - 1,
  p_value = p_value,
  mean_divisions = mean(sampled$divisions),
  variance_divisions = stats::var(sampled$divisions),
  tumopp = params$tumopp_bin,
  outdir = outdir
)

write.table(summary, file.path(outdir, "single_cell_selection_spatial_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sampled, file.path(outdir, "single_cell_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(summary)
