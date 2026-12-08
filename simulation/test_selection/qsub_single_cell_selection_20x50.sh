#!/usr/bin/env bash
#
# Uses the manuscript's spatial-growth parameters (-D3 -Chex -k1e6 -Lconst
# -Pmindrag, hardcoded in single_cell_selection_once.R) and writes under
# qsub_single_cell_selection_20x50_manuscript_mb<X>_mu<mu>, distinct from the
# earlier tumopp-default-parameter runs under
# qsub_single_cell_selection_20x50_mb<X>[_mu5] (kept for comparison).
#
# Submit once per scenario (s = 0.5, 0.75, 1, 1.5 chosen so the driver clone
# stays on the ascending side of its fraction-vs-R curve -- s=2 overshoots
# past ~50% clone fraction and R collapses back down, see the discussion in
# this repo's history for the fraction/R numbers behind this choice):
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5  test_selection/qsub_single_cell_selection_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=0.75 test_selection/qsub_single_cell_selection_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1    test_selection/qsub_single_cell_selection_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1.5  test_selection/qsub_single_cell_selection_20x50.sh
#
# Change the passenger mutation rate (default mu=5, matching the manuscript's
# metal_tumopp_script/figures.R) with:
#   qsub -v TUMOPP_PASSENGER_MU=1 test_selection/qsub_single_cell_selection_20x50.sh
#
# This is written for SGE/UGE-style qsub, which is commonly paired with qlogin.
# It launches 20 array tasks. Each task runs 50 selection simulations with
# different seeds, for 20 * 50 = 1000 total replicates.
#
#$ -S /bin/bash
#$ -cwd
#$ -N tumopp_select_sc
#$ -pe def_slot 3
#$ -l s_vmem=3G
#$ -t 1-20:1
#$ -j y
#$ -o test_selection/qsub_logs/

#set -euo pipefail

SCRIPT_DIR="${HOME}/IoD/test_selection"
REPO_DIR="${HOME}/IoD"

cd "${REPO_DIR}"


. "${REPO_DIR}/tumopp_env_command.sh"

TASK_ID="${SGE_TASK_ID:-${PBS_ARRAYID:-${PBS_ARRAY_INDEX:-1}}}"
BASE_SEED="${TUMOPP_BASE_SEED:-20260701}"
REPS_PER_TASK="${TUMOPP_REPS_PER_TASK:-50}"
BIRTH_EFFECT="${TUMOPP_BIRTH_EFFECT:-1}"
PASSENGER_MU="${TUMOPP_PASSENGER_MU:-5}"
SEED_FIRST=$((BASE_SEED + (TASK_ID - 1) * REPS_PER_TASK))
SEED_LAST=$((SEED_FIRST + REPS_PER_TASK - 1))

export TUMOPP_BIRTH_EFFECT="${BIRTH_EFFECT}"
export TUMOPP_PASSENGER_MU="${PASSENGER_MU}"
export TUMOPP_OUT_ROOT="${TUMOPP_OUT_ROOT:-${REPO_DIR}/test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb${BIRTH_EFFECT}_mu${PASSENGER_MU}}"

echo "Host: $(hostname)"
echo "Task ID: ${TASK_ID}"
echo "Replicates in this task: ${REPS_PER_TASK}"
echo "Seed range: ${SEED_FIRST}-${SEED_LAST}"
echo "Birth effect (--mb): ${TUMOPP_BIRTH_EFFECT}"
echo "Passenger mutation rate (mu): ${TUMOPP_PASSENGER_MU}"
echo "Output root: ${TUMOPP_OUT_ROOT}"
echo "Started: $(date)"

for rep_offset in $(seq 0 $((REPS_PER_TASK - 1))); do
  seed=$((SEED_FIRST + rep_offset))
  export TUMOPP_SEED="${seed}"
  echo "Running seed ${TUMOPP_SEED}"
  Rscript "${SCRIPT_DIR}/single_cell_selection_once.R"
done

echo "Finished: $(date)"
