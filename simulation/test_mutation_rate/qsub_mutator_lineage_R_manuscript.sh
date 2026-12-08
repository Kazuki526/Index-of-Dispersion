#!/usr/bin/env bash
#
# Single-cell mutator-lineage R (compute_mutator_lineage_R.R) on the
# manuscript-parameter neutral trees (-Chex -k1e6 -Lconst -Pmindrag, no
# driver; test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb0_mu5),
# i.e. the same trees as the single-cell neutral reference
# test/single_cell_neutral_manuscript_R_summary_1000.tsv. The earlier
# results/mutator_lineage_R_summary_x<m>.tsv used test/results/
# qsub_single_cell_neutral_20x50 (tumopp defaults, -k100) and are kept.
#
#   qsub -v TUMOPP_MU_MULTIPLIER=2  test_mutation_rate/qsub_mutator_lineage_R_manuscript.sh
#   qsub -v TUMOPP_MU_MULTIPLIER=5  test_mutation_rate/qsub_mutator_lineage_R_manuscript.sh
#   qsub -v TUMOPP_MU_MULTIPLIER=10 test_mutation_rate/qsub_mutator_lineage_R_manuscript.sh
# -> results/mutator_lineage_R_summary_manuscript_x<m>.tsv (1000 trees)
#
#$ -S /bin/bash
#$ -cwd
#$ -N mutator_sc_ms
#$ -pe def_slot 8
#$ -l s_vmem=3G
#$ -j y
#$ -o test_mutation_rate/qsub_logs/

set -eo pipefail

REPO_DIR="${HOME}/IoD"
cd "${REPO_DIR}"
. "${REPO_DIR}/tumopp_env_command.sh"
set -u

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

export TUMOPP_MU_MULTIPLIER="${TUMOPP_MU_MULTIPLIER:-2}"
export TUMOPP_NEUTRAL_DIR="${REPO_DIR}/test_selection/results/qsub_single_cell_selection_20x50_manuscript_mb0_mu5"
export TUMOPP_N_TREES="${TUMOPP_N_TREES:-1000}"
export TUMOPP_MC_CORES="${NSLOTS:-8}"
export TUMOPP_OUT_FILE="${REPO_DIR}/test_mutation_rate/results/mutator_lineage_R_summary_manuscript_x${TUMOPP_MU_MULTIPLIER}.tsv"

echo "Host: $(hostname)"
echo "Mutation-rate multiplier: x${TUMOPP_MU_MULTIPLIER}, trees: ${TUMOPP_N_TREES}, cores: ${TUMOPP_MC_CORES}"
echo "Started: $(date)"
Rscript "${REPO_DIR}/test_mutation_rate/compute_mutator_lineage_R.R"
echo "Finished: $(date)"
