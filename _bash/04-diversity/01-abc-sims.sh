#!/bin/bash

#'
#' ABC test of crashes vs. crashes plus immigration (design:
#' `_R/abc-design.md`): one batch of simulations, or the observed
#' statistics. Both use `bin/abc-stats.R` (statistics) and, for
#' simulations, `bin/abc-sim.py` (msprime, in `sim-env`).
#'
#' Arguments (from `abc_info.txt`, written by `_R/make-job-lists.R`):
#'   1. variant: `main` (reference table), `holdout` (parameter-recovery
#'      checks), or a sensitivity run (`power`, `widen`, `older`, `mu`)
#'   2. model: M1-M5, or `observed`
#'   3. batch number
#'   4. first seed (simulation i uses first seed + i)
#'   5. number of simulations
#'
#' Run time per simulation (2,000 loci), measured in the first full run
#' (2026-11-19; 11,000 per model): mean 6-17 min by model, up to 11 h with
#' a large source population; msprime takes ~80-90% of it. Batches of 25
#' simulations: ~3-7 h each on average.
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate baypass-env

# Edit these for your system:
export INPUTS_TAR="/staging/l/lnell/dna/abc/abc-inputs.tar.gz"
export PARENT_DIR_OUT="/staging/l/lnell/dna/abc/sims"
export ABC_PYTHON=/opt/conda/envs/sim-env/bin/python


export VARIANT=$1
export MODEL=$2
export BATCH=$3
export SEED0=$4
export N_SIMS=$5

if [[ ! "${MODEL}" =~ ^(M[1-5]|observed)$ ]]; then
    echo "Unknown model: ${MODEL}" 1>&2
    safe_exit 1
fi
if [[ ! "${VARIANT}" =~ ^(main|holdout|power|widen|older|mu)$ ]]; then
    echo "Unknown variant: ${VARIANT}" 1>&2
    safe_exit 2
fi

#' Simulation rows go straight to `sims/partial/` on staging as each
#' simulation finishes, so an evicted or held run keeps them, and the next
#' run of the same job resumes after the last finished seed (`abc-stats.R`,
#' `resume_rows`; owner, 2026-12-04). When all are done, the file is
#' gzipped to `sims/` and the partial file removed. A job whose output is
#' already in `sims/` does nothing.
if [[ "${MODEL}" != "observed" ]]; then
    FINAL=${PARENT_DIR_OUT}/abc-${VARIANT}-${MODEL}-b${BATCH}.tsv.gz
    if [ -f ${FINAL} ]; then
        echo "Output exists, nothing to do: ${FINAL}"
        safe_exit 0
    fi
fi

require_files ${INPUTS_TAR}
tar -xzf ${INPUTS_TAR}
check_exit_status "extract inputs" $?
#' Priors come from the repo (transferred with the job), not the inputs
#' archive, so they can change without rebuilding it (design change 13
#' added the template prior, `tmpl`):
cp abc-priors.csv abc-priors-mu.csv abc-inputs/

#' Sensitivity runs (`_R/abc-design.md`):
EXTRA=""
case ${VARIANT} in
    power) EXTRA="--ne-form power" ;;
    widen) EXTRA="--widen 10" ;;
    older) EXTRA="--older" ;;
    mu)
        EXTRA="--mu 5.49e-9"
        cp abc-inputs/abc-priors-mu.csv abc-inputs/abc-priors.csv ;;
esac

mkdir -p ${PARENT_DIR_OUT}

if [[ "${MODEL}" == "observed" ]]; then
    OUT=abc-observed-stats.tsv
    Rscript bin/abc-stats.R observed abc-inputs ${OUT}
    check_exit_status "observed stats" $?
    mv ${OUT} ${PARENT_DIR_OUT%/sims}/
    check_exit_status "move output to staging" $?
else
    mkdir -p ${PARENT_DIR_OUT}/partial
    OUT=${PARENT_DIR_OUT}/partial/abc-${VARIANT}-${MODEL}-b${BATCH}.tsv
    Rscript bin/abc-stats.R sims abc-inputs ${MODEL} ${SEED0} ${N_SIMS} \
        ${OUT} ${EXTRA}
    check_exit_status "simulations" $?
    ROWS=$(wc -l < ${OUT})
    if (( ROWS != N_SIMS + 1 )); then
        echo "${OUT}: ${ROWS} lines (expected $((N_SIMS + 1)))" 1>&2
        safe_exit 3
    fi
    gzip -c ${OUT} > ${FINAL}.tmp && mv ${FINAL}.tmp ${FINAL} && rm ${OUT}
    check_exit_status "move output to staging" $?
fi

rm -r abc-inputs

safe_exit 0
