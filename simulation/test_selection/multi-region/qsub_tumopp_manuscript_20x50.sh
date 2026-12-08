#!/usr/bin/env bash
#
# Run tumopp replicates with the manuscript's spatial-growth parameters
# (metal_tumopp_script/figures.R: -D3 -Chex -k1e6 -Lconst -Pmindrag), for
# multi-region bulk sampling. This only produces population.tsv.gz /
# drivers.tsv.gz per replicate; run compute_multi_region_bulk_R.R afterward
# to get index-of-dispersion values from them.
#
# Submit once per scenario (birth_effect = 0 is neutral: no forced driver,
# matching figures.R's neutral tumopp() call, which passes no --mb/-U). s =
# 0.5, 0.75, 1, 1.5 are chosen so the driver clone stays on the ascending
# side of its fraction-vs-R curve -- s=2 overshoots past ~50% clone fraction
# and R collapses back down (see this repo's history for the fraction/R
# numbers behind this choice):
#   qsub -v TUMOPP_BIRTH_EFFECT=0    test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5  test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=0.75 test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1    test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1.5  test_selection/multi-region/qsub_tumopp_manuscript_20x50.sh
#
# This is written for SGE/UGE-style qsub. It launches 20 array tasks; each
# task runs 50 tumopp replicates with different seeds, for 20 * 50 = 1000
# total replicates per scenario (same shape as
# test_selection/qsub_single_cell_selection_20x50.sh).
#
#$ -S /bin/bash
#$ -cwd
#$ -N tumopp_manuscript_sc
#$ -pe def_slot 3
#$ -l s_vmem=3G
#$ -t 1-20:1
#$ -j y
#$ -o test_selection/multi-region/qsub_logs/

# No -u: tumopp_env_command.sh references $CMAKE_PREFIX_PATH /
# $LD_LIBRARY_PATH before they're ever set (line: export
# CMAKE_PREFIX_PATH=$CONDA_PREFIX:$CMAKE_PREFIX_PATH), which -u treats as a
# fatal unbound-variable error (matches qsub_single_cell_selection_20x50.sh,
# which leaves set -euo pipefail commented out for the same reason).
set -eo pipefail

SCRIPT_DIR="${HOME}/IoD/test_selection/multi-region"
REPO_DIR="${HOME}/IoD"

cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"

TASK_ID="${SGE_TASK_ID:-${PBS_ARRAYID:-${PBS_ARRAY_INDEX:-1}}}"
BASE_SEED="${TUMOPP_BASE_SEED:-20270701}"
REPS_PER_TASK="${TUMOPP_REPS_PER_TASK:-50}"
BIRTH_EFFECT="${TUMOPP_BIRTH_EFFECT:-0}"
SEED_FIRST=$((BASE_SEED + (TASK_ID - 1) * REPS_PER_TASK))
SEED_LAST=$((SEED_FIRST + REPS_PER_TASK - 1))

export TUMOPP_BIRTH_EFFECT="${BIRTH_EFFECT}"
export TUMOPP_OUT_ROOT="${TUMOPP_OUT_ROOT:-${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb${BIRTH_EFFECT}}"

echo "Host: $(hostname)"
echo "Task ID: ${TASK_ID}"
echo "Replicates in this task: ${REPS_PER_TASK}"
echo "Seed range: ${SEED_FIRST}-${SEED_LAST}"
echo "Birth effect (--mb): ${TUMOPP_BIRTH_EFFECT}"
echo "Output root: ${TUMOPP_OUT_ROOT}"
echo "Started: $(date)"

for rep_offset in $(seq 0 $((REPS_PER_TASK - 1))); do
  seed=$((SEED_FIRST + rep_offset))
  export TUMOPP_SEED="${seed}"
  echo "Running seed ${TUMOPP_SEED}"
  Rscript "${SCRIPT_DIR}/run_tumopp_manuscript_once.R"
done

echo "Finished: $(date)"
