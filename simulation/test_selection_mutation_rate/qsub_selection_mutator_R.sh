#!/usr/bin/env bash
#
# Selection x mutator-lineage combination: re-analyse the existing
# test_selection manuscript trees (no tumopp re-run) with the driver clone's
# passenger mutation rate multiplied by x1/x2/x5.
#
#   qsub -v TUMOPP_BIRTH_EFFECT=0.5 test_selection_mutation_rate/qsub_selection_mutator_R.sh
#   qsub -v TUMOPP_BIRTH_EFFECT=1   test_selection_mutation_rate/qsub_selection_mutator_R.sh
#
# 20 array tasks x 50 trees = 1000 trees per s. Then plot with
#   Rscript test_selection_mutation_rate/plot_selection_mutator_R_ggplot.R
#
#$ -S /bin/bash
#$ -cwd
#$ -N sel_mutator_R
#$ -pe def_slot 2
#$ -l s_vmem=2G
#$ -t 1-20:1
#$ -j y
#$ -o test_selection_mutation_rate/qsub_logs/

set -eo pipefail

SCRIPT_DIR="${HOME}/IoD/test_selection_mutation_rate"
REPO_DIR="${HOME}/IoD"
cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"
set -u

# see CLAUDE.md: cap BLAS/OpenMP thread pools or vmem blows up
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export GOTO_NUM_THREADS=1
export MKL_NUM_THREADS=1

export TUMOPP_BIRTH_EFFECT="${TUMOPP_BIRTH_EFFECT:-1}"
export TUMOPP_MU_MULTIPLIERS="${TUMOPP_MU_MULTIPLIERS:-1,2,5}"
export TUMOPP_TASK_ID="${SGE_TASK_ID}"
export TUMOPP_N_TASKS="${SGE_TASK_LAST}"
export TUMOPP_MC_CORES="${NSLOTS:-2}"

echo "Host: $(hostname)"
echo "Task ID: ${TUMOPP_TASK_ID}/${TUMOPP_N_TASKS}"
echo "Selection s (mb): ${TUMOPP_BIRTH_EFFECT}"
echo "Mutation-rate multipliers in driver clone: ${TUMOPP_MU_MULTIPLIERS}"
echo "Started: $(date)"

Rscript "${SCRIPT_DIR}/compute_selection_mutator_R.R"

echo "Finished: $(date)"
