#!/usr/bin/env bash
#
# Selection x spatial (surface_boost) combination: grow 1000 tumopp trees per
# (s, surface_boost) with the driver clone (--mb=s, -U1024) AND the
# surface-cell birth-rate multiplier (--surface_boost), using the
# surface_boost tumopp build and the manuscript growth parameters
# (-D3 -Chex -k1e6 -Lconst -Pmindrag; see single_cell_selection_spatial_once.R).
#
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5,TUMOPP_SURFACE_BOOST=2 test_selection_spatial/qsub_single_cell_selection_spatial_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5,TUMOPP_SURFACE_BOOST=4 test_selection_spatial/qsub_single_cell_selection_spatial_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1,TUMOPP_SURFACE_BOOST=2   test_selection_spatial/qsub_single_cell_selection_spatial_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1,TUMOPP_SURFACE_BOOST=4   test_selection_spatial/qsub_single_cell_selection_spatial_20x50.sh
#
# Seeds default to the same 20260701.. range as
# test_selection/qsub_single_cell_selection_20x50.sh, so surface_boost = 1
# would reproduce test_selection/results/
# qsub_single_cell_selection_20x50_manuscript_mb<s>_mu5 exactly -- that
# existing directory is the selection-only (x1) reference, no rerun needed.
# For a spatial-only reference under the same growth parameters, submit with
# TUMOPP_BIRTH_EFFECT=0 (no driver).
#
# 20 array tasks x 50 replicates = 1000 replicates per submission.
#
#$ -S /bin/bash
#$ -cwd
#$ -N tumopp_select_spatial_sc
#$ -pe def_slot 3
#$ -l s_vmem=3G
#$ -t 1-20:1
#$ -j y
#$ -o test_selection_spatial/qsub_logs/

set -eo pipefail

SCRIPT_DIR="${HOME}/IoD/test_selection_spatial"
REPO_DIR="${HOME}/IoD"

cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"
set -u

TASK_ID="${SGE_TASK_ID}"
BASE_SEED="${TUMOPP_BASE_SEED:-20260701}"
REPS_PER_TASK="${TUMOPP_REPS_PER_TASK:-50}"
BIRTH_EFFECT="${TUMOPP_BIRTH_EFFECT:-1}"
SURFACE_BOOST="${TUMOPP_SURFACE_BOOST:-2}"
PASSENGER_MU="${TUMOPP_PASSENGER_MU:-5}"
SEED_FIRST=$((BASE_SEED + (TASK_ID - 1) * REPS_PER_TASK))
SEED_LAST=$((SEED_FIRST + REPS_PER_TASK - 1))

export TUMOPP_BIRTH_EFFECT="${BIRTH_EFFECT}"
export TUMOPP_SURFACE_BOOST="${SURFACE_BOOST}"
export TUMOPP_PASSENGER_MU="${PASSENGER_MU}"
export TUMOPP_OUT_ROOT="${TUMOPP_OUT_ROOT:-${REPO_DIR}/test_selection_spatial/results/qsub_single_cell_selection_spatial_20x50_mb${BIRTH_EFFECT}_x${SURFACE_BOOST}}"

echo "Host: $(hostname)"
echo "Task ID: ${TASK_ID}"
echo "Replicates in this task: ${REPS_PER_TASK}"
echo "Seed range: ${SEED_FIRST}-${SEED_LAST}"
echo "Birth effect (--mb): ${TUMOPP_BIRTH_EFFECT}"
echo "Surface boost: ${TUMOPP_SURFACE_BOOST}"
echo "Passenger mutation rate (mu): ${TUMOPP_PASSENGER_MU}"
echo "Output root: ${TUMOPP_OUT_ROOT}"
echo "Started: $(date)"

failed=0
for rep_offset in $(seq 0 $((REPS_PER_TASK - 1))); do
  seed=$((SEED_FIRST + rep_offset))
  export TUMOPP_SEED="${seed}"
  echo "Running seed ${TUMOPP_SEED}"
  if ! Rscript "${SCRIPT_DIR}/single_cell_selection_spatial_once.R"; then
    echo "FAILED seed ${TUMOPP_SEED}"
    failed=$((failed + 1))
  fi
done

echo "Failed replicates: ${failed}"
echo "Finished: $(date)"
