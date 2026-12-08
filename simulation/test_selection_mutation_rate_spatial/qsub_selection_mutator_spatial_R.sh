#!/usr/bin/env bash
#
# Selection x mutation rate x spatial: index of dispersion (R) with all three
# effects at once -- driver clone with birth-rate advantage s (0.5, 1),
# surface_boost x2 spatial growth, and the driver clone's passenger mutation
# rate x2. No tumopp re-run: the selection + surface_boost x2 trees from
# test_selection_spatial/ are reused, and the mutator is the post-hoc overlay
# from test_selection_mutation_rate/ (multipliers 1,2 in one pass, so the x1
# row is selection + spatial only).
#
# Multi-region R is also computed on the selection-only test_selection trees
# (same seeds as the spatial trees, x1 and x2), so every multi-region
# scenario is paired by seed; the single-cell selection-only / + mu x2
# scenarios already exist in test_selection_mutation_rate/results/mb<s>.
#
# One array job, 6 groups x 20 chunks of 50 trees:
#   task   1- 20: single-cell,  s=0.5, surface_boost x2 trees
#   task  21- 40: single-cell,  s=1,   surface_boost x2 trees
#   task  41- 60: multi-region, s=0.5, surface_boost x2 trees
#   task  61- 80: multi-region, s=1,   surface_boost x2 trees
#   task  81-100: multi-region, s=0.5, selection-only trees (surface_boost x1)
#   task 101-120: multi-region, s=1,   selection-only trees (surface_boost x1)
#
#   qsub test_selection_mutation_rate_spatial/qsub_selection_mutator_spatial_R.sh
# Then plot with
#   Rscript test_selection_mutation_rate_spatial/plot_selection_mutator_spatial_R_ggplot.R
#   Rscript test_selection_mutation_rate_spatial/plot_selection_mutator_spatial_multiregion_R_ggplot.R
#
#$ -S /bin/bash
#$ -cwd
#$ -N sel_mut_spatial_R
#$ -pe def_slot 2
#$ -l s_vmem=4G
#$ -t 1-120:1
#$ -tc 30
#$ -j y
#$ -o test_selection_mutation_rate_spatial/qsub_logs/

set -eo pipefail

REPO_DIR="${HOME}/IoD"
SCRIPT_DIR="${REPO_DIR}/test_selection_mutation_rate_spatial"
cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"
set -u

# see CLAUDE.md: cap BLAS/OpenMP thread pools or vmem blows up
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export GOTO_NUM_THREADS=1
export MKL_NUM_THREADS=1

CHUNKS=20
KINDS=(sc sc mr mr mr mr)
BIRTH_EFFECTS=(0.5 1 0.5 1 0.5 1)
SURFACE_BOOSTS=(2 2 2 2 1 1)
GROUP=$(( (SGE_TASK_ID - 1) / CHUNKS ))
KIND="${KINDS[$GROUP]}"
BIRTH_EFFECT="${BIRTH_EFFECTS[$GROUP]}"
SURFACE_BOOST="${SURFACE_BOOSTS[$GROUP]}"
CHUNK=$(( (SGE_TASK_ID - 1) % CHUNKS + 1 ))

if [ "${SURFACE_BOOST}" = "1" ]; then
  SELECTION_DIR="${REPO_DIR}/test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb${BIRTH_EFFECT}_mu5"
else
  SELECTION_DIR="${REPO_DIR}/test_selection_spatial/results/qsub_single_cell_selection_spatial_20x50_mb${BIRTH_EFFECT}_x${SURFACE_BOOST}"
fi
if [ "${KIND}" = "sc" ]; then
  COMPUTE="${REPO_DIR}/test_selection_mutation_rate/compute_selection_mutator_R.R"
else
  COMPUTE="${REPO_DIR}/test_selection_mutation_rate/compute_selection_mutator_multiregion_R.R"
fi
OUT_DIR="${SCRIPT_DIR}/results/${KIND}_mb${BIRTH_EFFECT}_x${SURFACE_BOOST}"

export TUMOPP_BIRTH_EFFECT="${BIRTH_EFFECT}"
export TUMOPP_SELECTION_DIR="${SELECTION_DIR}"
export TUMOPP_MU_MULTIPLIERS=1,2
export TUMOPP_TASK_ID="${CHUNK}"
export TUMOPP_N_TASKS="${CHUNKS}"
export TUMOPP_MC_CORES="${NSLOTS:-2}"
export TUMOPP_OUT_FILE="${OUT_DIR}/selection_mutator_spatial_R_summary_${KIND}_mb${BIRTH_EFFECT}_x${SURFACE_BOOST}_task$(printf %02d "${CHUNK}").tsv"

echo "Host: $(hostname)"
echo "Task ${SGE_TASK_ID}: ${KIND}, s=${BIRTH_EFFECT}, surface_boost=${SURFACE_BOOST}, mu x${TUMOPP_MU_MULTIPLIERS}, chunk ${CHUNK}/${CHUNKS}"
echo "Trees: ${SELECTION_DIR}"
echo "Output: ${TUMOPP_OUT_FILE}"
echo "Started: $(date)"

Rscript "${COMPUTE}"

echo "Finished: $(date)"
