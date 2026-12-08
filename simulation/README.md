# Code for Figure 2 (tumor growth simulations)

This directory contains the simulation, analysis and plotting code used to
produce Figure 2 (panels a–h): the distribution of the index of dispersion
*R* under subclonal selection, a lineage-specific mutation rate, spatially
structured proliferation and their combinations, for single-cell samples
(left column) and multiregion bulk samples (right column).

The directory layout mirrors the original working repository. All scripts
locate each other and their inputs/outputs relative to the repository root
(`${HOME}/IoD` in the job scripts; the R scripts use their own location), so
place the contents of this directory at that root, or change `REPO_DIR` in
the `qsub_*.sh` scripts.

## Software

| Software | Version |
|---|---|
| [tumopp](https://github.com/heavywatal/tumopp) (C++ simulator) | 0.9.3 (commit `fcfa4e24`) |
| tumopp R package (`tumopp::make_igraph`, `tumopp::sim_sample_biopsy`) | 0.9.3 |
| R | 4.6.0 |
| igraphlite | 1.0.1.2 |
| ggplot2 / patchwork / ggrepel | 4.0.3 / 1.3.2 / 0.9.8 |
| dplyr / purrr / tibble | 1.2.1 / 1.2.2 / 3.3.1 |

Spatially structured proliferation (panels c, d, g, h) uses a modified tumopp
build with an extra option `--surface_boost`: the birth rate of cells with at
least one empty neighbouring site is multiplied by this factor
(`positional_value()` in `tissue.hpp`). The modification is
`tumopp_surface_boost/surface_boost.patch`:

```bash
git clone https://github.com/heavywatal/tumopp.git
cd tumopp && git checkout fcfa4e24
git apply /path/to/tumopp_surface_boost/surface_boost.patch
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=${HOME}/IoD/tumopp_surface
cmake --build build && cmake --install build
```

With `--surface_boost=1` (default) the patched build reproduces unmodified
tumopp output bit for bit. The unmodified build is expected on `PATH` as
`tumopp`, the patched one at `${HOME}/IoD/tumopp_surface/bin/tumopp` (or set
`TUMOPP_BIN`).

`tumopp_env_command.sh` sets up the environment (R module, conda environment
providing the tumopp build dependencies). Adapt it to your system.

## Job scheduler

Jobs were run on the SHIROKANE supercomputer (Altair Grid Engine).
`qsub_*.sh` are array-job scripts (`#$` directives; `SGE_TASK_ID` selects
the chunk of replicates). Logs go to `<step directory>/qsub_logs/`, which
must exist before submission. On another scheduler, run the corresponding
`Rscript` command with the same environment variables.

## Pipeline

Growth parameters (unless noted): `-D3 -Chex -k1e6 -Lconst -Pmindrag
-N1048576`, passenger mutation rate μ = 5 per division, driver introduced by
`--mb=<s> -U1024`; 1000 tumors (20 tasks × 50 seeds) per scenario; 100 cells
per single-cell sample; 6 regions × 100 cells per multiregion sample.

### 1. Grow tumors

| Step | Command | Output (`results/` under the script's directory) | Used in |
|---|---|---|---|
| 1a | `qsub -v TUMOPP_BIRTH_EFFECT=<s> test_selection/qsub_single_cell_selection_20x50.sh` for s = 0, 0.5, 1 (s = 0 with `TUMOPP_DRIVER_TIMING=0`, i.e. no driver) | `qsub_single_cell_selection_20x50_manuscript_mb<s>_mu5/` (trees + single-cell *R*) | a, b, d, h |
| 1b | `qsub -v TUMOPP_BIRTH_EFFECT=<s> test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh` for s = 0, 0.5, 1 | `qsub_tumopp_manuscript_20x50_mb<s>/` (trees) | e, f |
| 1c | `qsub -v TUMOPP_SURFACE_BOOST=<x> test_spatial/qsub_single_cell_spatial_surface_20x50.sh` for x = 1, 2, 4 (patched build, no driver; growth parameters `-D3 -Cmoore -k100 -Lconst -Pmindrag`) | `qsub_single_cell_spatial_surface_20x50_x<x>/` | c, g |
| 1d | `qsub -v TUMOPP_BIRTH_EFFECT=<s>,TUMOPP_SURFACE_BOOST=2 test_selection_spatial/qsub_single_cell_selection_spatial_20x50.sh` for s = 0.5, 1 (patched build, same seeds as 1a) | `qsub_single_cell_selection_spatial_20x50_mb<s>_x2/` | d, h |

### 2. Compute *R*

| Step | Command | Output | Panel |
|---|---|---|---|
| 2a | `Rscript test/merge_single_cell_neutral_manuscript.R` | `test/single_cell_neutral_manuscript_R_summary_1000.tsv` | null model, a–d |
| 2b | `qsub test_selection/multi-region/qsub_multi_region_bulk_5x.sh` (tasks 1–5; Figure 2 uses task 1 = neutral, 2 = s 0.5, 4 = s 1; 100 trees × 10 region sets) | `test_selection/multi-region/results/multi_region_bulk_manuscript_{neutral,mb0.5,mb1}.tsv` | null model e–h, e |
| 2c | `qsub -v TUMOPP_MU_MULTIPLIER=<m> test_mutation_rate/qsub_mutator_lineage_R_manuscript.sh` for m = 2, 5, 10 | `test_mutation_rate/results/mutator_lineage_R_summary_manuscript_x<m>.tsv` | b |
| 2d | `TUMOPP_MU_MULTIPLIER=<m> TUMOPP_N_TREES=100 Rscript test_mutation_rate/compute_mutator_lineage_multiregion_R.R` for m = 2, 5, 10 (trees from 1b, s = 0) | `test_mutation_rate/results/mutator_lineage_multiregion_R_summary_x<m>.tsv` | f |
| 2e | `TUMOPP_PASSENGER_MU=5 Rscript test_spatial/compute_spatial_R.R` | `test_spatial/results/spatial_R_summary.tsv` | c |
| 2f | `qsub -v TUMOPP_SURFACE_BOOST=<x> test_spatial/qsub_spatial_multiregion_R.sh` for x = 1, 2, 4 | `test_spatial/results/spatial_multiregion_R_summary_x<x>.tsv` | g |
| 2g | `qsub -v TUMOPP_BIRTH_EFFECT=<s> test_selection_mutation_rate/qsub_selection_mutator_R.sh` for s = 0.5, 1 | `test_selection_mutation_rate/results/mb<s>/` | d |
| 2h | `qsub test_selection_mutation_rate_spatial/qsub_selection_mutator_spatial_R.sh` (120 tasks; calls `test_selection_mutation_rate/compute_selection_mutator{,_multiregion}_R.R`) | `test_selection_mutation_rate_spatial/results/{sc,mr}_mb<s>_x{1,2}/` | d, h |

A lineage-specific mutation rate (b, d, f, h) is applied after growth: the
passenger mutation rate is μ on every division before the founder cell (the
daughter cell born when the tumor reaches 2^10 cells, or the driver cell) and
m·μ on the founder's and its descendants' divisions.

### 3. Plot

```bash
Rscript figure/plot_fig2.R                    # figure/fig2.pdf (+ .png preview)
FIG2_ALLFIXED=1 Rscript figure/plot_fig2.R    # variant with linear R axes in b/d/h
```

## Files

```
figure/plot_fig2.R                                   Figure 2 (all panels)
test/merge_single_cell_neutral_manuscript.R          single-cell null model table
test_selection/
  qsub_single_cell_selection_20x50.sh                tumors + single-cell R (null, selection)
  single_cell_selection_once.R
  multi-region/
    qsub_tumopp_manuscript_20x50.sh                  tumors for multiregion sampling
    run_tumopp_manuscript_once.R
    qsub_multi_region_bulk_5x.sh                     multiregion R (null, selection)
    compute_multi_region_bulk_R.R
test_mutation_rate/
  qsub_mutator_lineage_R_manuscript.sh               single-cell R, mutator lineage
  compute_mutator_lineage_R.R
  compute_mutator_lineage_multiregion_R.R            multiregion R, mutator lineage
test_spatial/
  qsub_single_cell_spatial_surface_20x50.sh          tumors with surface_boost (no driver)
  single_cell_spatial_once.R
  compute_spatial_R.R                                single-cell R, spatial
  qsub_spatial_multiregion_R.sh                      multiregion R, spatial
  compute_spatial_multiregion_R.R
test_selection_spatial/
  qsub_single_cell_selection_spatial_20x50.sh        tumors with driver + surface_boost
  single_cell_selection_spatial_once.R
test_selection_mutation_rate/
  qsub_selection_mutator_R.sh                        single-cell R, selection + mutator
  compute_selection_mutator_R.R
  compute_selection_mutator_multiregion_R.R          multiregion R, selection + mutator
test_selection_mutation_rate_spatial/
  qsub_selection_mutator_spatial_R.sh                combined scenarios (d, h)
tumopp_surface_boost/surface_boost.patch             --surface_boost option for tumopp
tumopp_env_command.sh                                environment setup
```
