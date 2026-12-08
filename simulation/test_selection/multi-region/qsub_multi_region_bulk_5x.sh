#!/usr/bin/env bash
#
# Compute multi-region bulk sequencing R (index of dispersion) for the five
# scenarios (neutral, selection s=0.5/0.75/1/1.5), reusing the
# population.tsv.gz files produced by qsub_tumopp_manuscript_20x50.sh
# (manuscript spatial growth params: -Chex -k1e6 -Lconst -Pmindrag). This
# does NOT re-run tumopp itself; it only post-processes existing genealogies
# via tumopp::sim_sample_biopsy() (nsam regions x ncell cells, same method as
# metal_tumopp_script/figures.R).
#
# s = 0.5, 0.75, 1, 1.5 are chosen so the driver clone stays on the ascending
# side of its fraction-vs-R curve -- s=2 overshoots past ~50% clone fraction
# and R collapses back down (see this repo's history for the fraction/R
# numbers behind this choice).
#
# Run qsub_tumopp_manuscript_20x50.sh for all 5 scenarios FIRST (see that
# script's header), then submit this:
#   qsub test_selection/multi-region/qsub_multi_region_bulk_5x.sh
#
# Runs as a 5-task array job, one task per scenario:
#   task 1: neutral
#   task 2: selection s=0.5
#   task 3: selection s=0.75
#   task 4: selection s=1
#   task 5: selection s=1.5
#
# Override the sampling budget with (defaults shown):
#   qsub -v TUMOPP_N_TREES=100,TUMOPP_NREP_PER_TREE=10 \
#     test_selection/multi-region/qsub_multi_region_bulk_4x.sh
#
# After all 5 tasks finish, plot with:
#   Rscript test_selection/multi-region/plot_multi_region_bulk_manuscript_R.R
#
# Resource sizing note: igraphlite pulls in the system OpenBLAS/OpenMP, which
# (left uncapped, see the OPENBLAS_NUM_THREADS export below) inflate each R
# process's virtual memory far beyond its real need. s_vmem here is sized for
# def_slot x ~4G plus margin, now that those threads are capped.
#
#$ -S /bin/bash
#$ -cwd
#$ -N tumopp_multiregion_bulk
#$ -pe def_slot 12
#$ -l s_vmem=6G
#$ -t 1-5:1
#$ -j y
#$ -o test_selection/multi-region/qsub_logs/

set -euo pipefail

REPO_DIR="${HOME}/IoD"
SCRIPT_DIR="${REPO_DIR}/test_selection/multi-region"
RESULTS_OUT="${SCRIPT_DIR}/results"

cd "${REPO_DIR}"

# Use the tumopp R package (installed under R/4.6.0) plus the conda env's
# libglpk (needed by igraphlite). Set directly rather than sourcing
# tumopp_env_command.sh / `module load`, since module commands require an
# interactive-shell profile that is not reliably available under qsub.
export PATH=/usr/local/package/r/4.6.0/bin:"${PATH}"
export LD_LIBRARY_PATH="${HOME}/miniconda3/envs/tumopp-build/lib:${LD_LIBRARY_PATH:-}"

# igraphlite links against the system OpenBLAS (libopenblasp.so.0, pulled in
# by igraph's own linear-algebra use) and libgomp (OpenMP). Unless capped,
# OpenBLAS/OpenMP spawn a thread pool sized to parallel::detectCores() -- 192
# on this node, since cgroups do not restrict what it sees here -- and each
# thread's stack/workspace inflates the PROCESS's virtual memory (confirmed:
# a single, non-forked (mc.cores=1) R process hit maxvmem=51.5G just from
# make_igraph()/sim_sample_biopsy(), vs ~4.4G in an interactive shell where
# detectCores() reports far fewer cores). This is per R process, so it does
# NOT scale down with -pe def_slot / TUMOPP_MC_CORES -- every one of our
# forked tree workers pays this cost independently. Force single-threaded
# BLAS/OpenMP so this workload (which does no heavy linear algebra) doesn't
# pay for a giant unused thread pool.
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export GOTO_NUM_THREADS=1
export MKL_NUM_THREADS=1

TASK_ID="${SGE_TASK_ID:-1}"
N_TREES="${TUMOPP_N_TREES:-100}"
NREP_PER_TREE="${TUMOPP_NREP_PER_TREE:-10}"
MC_CORES="${TUMOPP_MC_CORES:-12}"

case "${TASK_ID}" in
  1)
    RESULTS_DIR="${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb0"
    LABEL="neutral"
    BIRTH_EFFECT=0
    OUT_NAME="multi_region_bulk_manuscript_neutral.tsv"
    ;;
  2)
    RESULTS_DIR="${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb0.5"
    LABEL="selection s=0.5"
    BIRTH_EFFECT=0.5
    OUT_NAME="multi_region_bulk_manuscript_mb0.5.tsv"
    ;;
  3)
    RESULTS_DIR="${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb0.75"
    LABEL="selection s=0.75"
    BIRTH_EFFECT=0.75
    OUT_NAME="multi_region_bulk_manuscript_mb0.75.tsv"
    ;;
  4)
    RESULTS_DIR="${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb1"
    LABEL="selection s=1"
    BIRTH_EFFECT=1
    OUT_NAME="multi_region_bulk_manuscript_mb1.tsv"
    ;;
  5)
    RESULTS_DIR="${REPO_DIR}/test_selection/multi-region/results/qsub_tumopp_manuscript_20x50_mb1.5"
    LABEL="selection s=1.5"
    BIRTH_EFFECT=1.5
    OUT_NAME="multi_region_bulk_manuscript_mb1.5.tsv"
    ;;
  *)
    echo "Unexpected SGE_TASK_ID: ${TASK_ID}" >&2
    exit 1
    ;;
esac

echo "Host: $(hostname)"
echo "Task ID: ${TASK_ID} (${LABEL})"
echo "Results dir: ${RESULTS_DIR}"
echo "Trees: ${N_TREES}, reps/tree: ${NREP_PER_TREE}, mc.cores: ${MC_CORES}"
echo "Started: $(date)"

TUMOPP_RESULTS_DIR="${RESULTS_DIR}" \
TUMOPP_SCENARIO_LABEL="${LABEL}" \
TUMOPP_BIRTH_EFFECT="${BIRTH_EFFECT}" \
TUMOPP_OUT_FILE="${RESULTS_OUT}/${OUT_NAME}" \
TUMOPP_N_TREES="${N_TREES}" \
TUMOPP_NREP_PER_TREE="${NREP_PER_TREE}" \
TUMOPP_MC_CORES="${MC_CORES}" \
Rscript "${SCRIPT_DIR}/compute_multi_region_bulk_R.R"

echo "Finished: $(date)"
