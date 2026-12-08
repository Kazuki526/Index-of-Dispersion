#!/usr/bin/env bash
#
# Multi-region bulk R for one surface_boost value (compute_spatial_multiregion_R.R,
# tumopp::sim_sample_biopsy on the existing single-cell trees, no tumopp re-run).
# Defaults match the existing x1/x2 results (200 trees x 10 resamples):
#   qsub -v TUMOPP_SURFACE_BOOST=4 test_spatial/qsub_spatial_multiregion_R.sh
# Then plot with
#   Rscript test_spatial/plot_spatial_multiregion_R_ggplot.R
#
# Resources follow test_selection/multi-region/qsub_multi_region_bulk_5x.sh
# (igraph + sim_sample_biopsy, ~4G per forked worker once BLAS/OpenMP threads
# are capped).
#
#$ -S /bin/bash
#$ -cwd
#$ -N spatial_multiregion_R
#$ -pe def_slot 12
#$ -l s_vmem=6G
#$ -j y
#$ -o test_spatial/qsub_logs/

set -euo pipefail

REPO_DIR="${HOME}/IoD"
SCRIPT_DIR="${REPO_DIR}/test_spatial"
cd "${REPO_DIR}"

# set directly rather than via `module load` (see qsub_multi_region_bulk_5x.sh)
export PATH=/usr/local/package/r/4.6.0/bin:"${PATH}"
export LD_LIBRARY_PATH="${HOME}/miniconda3/envs/tumopp-build/lib:${LD_LIBRARY_PATH:-}"

# see CLAUDE.md: cap BLAS/OpenMP thread pools or vmem blows up
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export GOTO_NUM_THREADS=1
export MKL_NUM_THREADS=1

export TUMOPP_SURFACE_BOOST="${TUMOPP_SURFACE_BOOST:-4}"
export TUMOPP_N_TREES="${TUMOPP_N_TREES:-200}"
export TUMOPP_NREP_PER_TREE="${TUMOPP_NREP_PER_TREE:-10}"
export TUMOPP_MC_CORES="${NSLOTS:-12}"

echo "Host: $(hostname)"
echo "Surface boost: ${TUMOPP_SURFACE_BOOST}"
echo "Trees: ${TUMOPP_N_TREES}, reps/tree: ${TUMOPP_NREP_PER_TREE}, mc.cores: ${TUMOPP_MC_CORES}"
echo "Started: $(date)"

Rscript "${SCRIPT_DIR}/compute_spatial_multiregion_R.R"

echo "Finished: $(date)"
