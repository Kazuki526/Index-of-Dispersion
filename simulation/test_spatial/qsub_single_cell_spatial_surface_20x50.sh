#!/usr/bin/env bash
#
# Submit with (surface_boost = birth-rate multiplier for surface cells,
# relative to fully-surrounded interior cells; see tumopp_surface_src/ and
# this repo's discussion for how it differs from the archived step/const/
# linear comparison under arc/test_spatial/):
#   qsub -v TUMOPP_SURFACE_BOOST=1 test_spatial/qsub_single_cell_spatial_surface_20x50.sh
#   qsub -v TUMOPP_SURFACE_BOOST=2 test_spatial/qsub_single_cell_spatial_surface_20x50.sh
#   qsub -v TUMOPP_SURFACE_BOOST=4 test_spatial/qsub_single_cell_spatial_surface_20x50.sh
#
# Always runs -Lconst -Pmindrag (set as single_cell_spatial_once.R's own
# defaults) so insertion never fails on its own -- surface_boost's rate
# difference is the only effect in play. Uses the tumopp_surface/bin/tumopp
# build (see tumopp_surface_src/), not the tumopp_local/bin/tumopp built
# from the unmodified upstream source.
#
# This launches 20 array tasks. Each task runs 50 spatial single-cell
# simulations with different seeds, for 20 * 50 = 1000 total replicates.
#
#$ -S /bin/bash
#$ -cwd
#$ -N tumopp_spatial_surface_sc
#$ -pe def_slot 3
#$ -l s_vmem=3G
#$ -t 1-20:1
#$ -j y
#$ -o test_spatial/qsub_logs/

set -eo pipefail

SCRIPT_DIR="${HOME}/IoD/test_spatial"
REPO_DIR="${HOME}/IoD"

cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"
set -u

TASK_ID="${SGE_TASK_ID}"
BASE_SEED="${TUMOPP_BASE_SEED:-20300701}"
REPS_PER_TASK="${TUMOPP_REPS_PER_TASK:-50}"
SEED=$((BASE_SEED + (TASK_ID - 1) * REPS_PER_TASK))
LAST_SEED=$((SEED + REPS_PER_TASK - 1))
SURFACE_BOOST="${TUMOPP_SURFACE_BOOST:-1}"

export TUMOPP_REPS="${REPS_PER_TASK}"
export TUMOPP_SEED="${SEED}"
export TUMOPP_LOCAL="const"
export TUMOPP_PATH="mindrag"
export TUMOPP_SURFACE_BOOST="${SURFACE_BOOST}"
export TUMOPP_OUT_ROOT="${TUMOPP_OUT_ROOT:-${REPO_DIR}/test_spatial/results/qsub_single_cell_spatial_surface_20x50_x${SURFACE_BOOST}}"

echo "Host: $(hostname)"
echo "Task ID: ${TASK_ID}"
echo "Replicates in this task: ${TUMOPP_REPS}"
echo "Seed range: ${SEED}-${LAST_SEED}"
echo "Surface boost: ${TUMOPP_SURFACE_BOOST}"
echo "Local model: ${TUMOPP_LOCAL}"
echo "Path model: ${TUMOPP_PATH}"
echo "Output root: ${TUMOPP_OUT_ROOT}"
echo "Started: $(date)"

Rscript "${SCRIPT_DIR}/single_cell_spatial_once.R"

echo "Finished: $(date)"
