#!/usr/bin/env Rscript
#
# Run ONE tumopp replicate using the manuscript's exact spatial-growth
# parameters (metal_tumopp_script/figures.R), for multi-region bulk sampling.
#
# figures.R used:
#   neutral:   tumopp("-N1048576 -D3 -Chex -k1e6 -Lconst -Pmindrag")
#   driver:    tumopp("--mb=1 -U1024 -N1048576 -D3 -Chex -k1e6 -Lconst -Pmindrag")
#
# The single_cell_selection_once.R / single_cell_neutral_once.R pipelines
# (used for the single-cell index-of-dispersion figures) left -C/-L/-P at
# tumopp's defaults (moore / const / random). That was fine for single-cell
# sampling (R there depends only on driver-clone FRACTION), but multi-region
# bulk sampling (nsam spatial regions of ncell cells) is sensitive to how
# spatially COMPACT the driver clone is -- confirmed empirically: trees with
# nearly identical driver fractions (~30%) gave very different multi-region R
# depending on whether the clone grew as a compact, off-center sector
# (-Pmindrag-like) or ended up spread diffusely through the tumor. This
# script reproduces the manuscript's actual growth model (-Chex -k1e6
# -Lconst -Pmindrag) instead of the tumopp defaults, so downstream
# compute_multi_region_bulk_R.R sees the same spatial clonal structure the
# manuscript figure was built from.
#
# This only runs tumopp itself (population.tsv.gz / drivers.tsv.gz); the
# passenger-mutation / index-of-dispersion math is done later, from those
# files, by compute_multi_region_bulk_R.R (same as for the existing
# test_selection/results trees).
#
# Usage:
#   TUMOPP_SEED=1 TUMOPP_BIRTH_EFFECT=1 bash-equivalent env vars, see below.

cmd_args <- commandArgs(trailingOnly = FALSE)
script_arg <- cmd_args[grep("^--file=", cmd_args)][1]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
script_dir <- dirname(script_path)
repo_dir <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)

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
  gamma_shape = env_num("TUMOPP_GAMMA_SHAPE", 1e6),
  birth_effect = env_num("TUMOPP_BIRTH_EFFECT", 0.0),
  # Manuscript default: driver introduced at the 2^10-th cell. Neutral runs
  # (birth_effect == 0) disable the forced driver entirely (U=0), matching
  # figures.R's neutral tumopp() call, which passes no --mb/-U at all.
  driver_timing = env_int("TUMOPP_DRIVER_TIMING", if (env_num("TUMOPP_BIRTH_EFFECT", 0.0) > 0) 2^10 else 0L),
  dimensions = env_int("TUMOPP_DIMENSIONS", 3L),
  coord = env_chr("TUMOPP_COORD", "hex"),
  local = env_chr("TUMOPP_LOCAL", "const"),
  path = env_chr("TUMOPP_PATH", "mindrag"),
  out_root = env_chr("TUMOPP_OUT_ROOT", file.path(repo_dir, "test_selection", "multi-region", "results"))
)

dir.create(params$out_root, recursive = TRUE, showWarnings = FALSE)

run_id <- sprintf(
  "tumopp_manuscript_N%d_U%d_mb%.3g_seed%d",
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
  stop("tumopp was not found in PATH. Source tumopp_env_command.sh (or otherwise ",
       "put tumopp_local/bin on PATH) before running this script.")
}

tumopp_args <- c(
  sprintf("-D%d", params$dimensions),
  sprintf("-C%s", params$coord),
  sprintf("-L%s", params$local),
  sprintf("-P%s", params$path),
  sprintf("-N%d", params$max_cells),
  sprintf("-k%.15g", params$gamma_shape),
  if (params$driver_timing > 0) sprintf("-U%d", params$driver_timing),
  if (params$driver_timing > 0) sprintf("--mb=%.15g", params$birth_effect),
  sprintf("--seed=%d", params$seed),
  "-o", outdir
)

message("Running: ", tumopp_bin, " ", paste(tumopp_args, collapse = " "))
status <- system2(tumopp_bin, tumopp_args)
if (!identical(status, 0L)) {
  stop("tumopp failed with status: ", status)
}

population_file <- file.path(outdir, "population.tsv.gz")
if (!file.exists(population_file)) {
  stop("Missing tumopp output: ", population_file)
}

message("Wrote: ", outdir)
