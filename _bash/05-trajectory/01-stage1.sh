#!/bin/bash

#'
#' Trajectory model simulation study (`_R/timeseries-design.md`, sections 5
#' and 7): one stage-1 data set, simulated under the true drift model and
#' fitted with the fitted one (`bin/tsim-job.R stage1`; Stan model
#' `bin/tsim-stage1.stan`, compiled in the job).
#'
#' Arguments (from `tsim_stage1_info.txt`, written by `_R/make-job-lists.R`):
#'   1. true drift model (A or B)
#'   2. fitted drift model (A or B)
#'   3. drift strength (1 or 10)
#'   4. replicate
#'   5. pi0 (1, or 0.99 for the mixed data set)
#'
#' Run time: a local pilot with 1,000 SNPs took 13.6 min on 4 cores
#' (`_data/tsim-recovery-test-k1000.txt`), so ~2 h for 9,000 if it scales.
#'

. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate stan-env

# Edit these for your system:
export INPUTS_TAR="/staging/l/lnell/dna/tsim/tsim-inputs.tar.gz"
export PARENT_DIR_OUT="/staging/l/lnell/dna/tsim/stage1"

export TRUE_M=$1
export FIT_M=$2
export STRENGTH=$3
export REP=$4
export PI0=$5
export TAG=$(tsim_tag ${TRUE_M} ${FIT_M} ${STRENGTH} ${REP} ${PI0})
export OUT=tsim-s1-${TAG}.rds

if [ -f ${PARENT_DIR_OUT}/${OUT} ]; then
    echo "Output exists, nothing to do: ${PARENT_DIR_OUT}/${OUT}"
    safe_exit 0
fi

#' R's temporary files (and CmdStan's compiled model) in the job's scratch:
export TMPDIR=$(pwd)/tmp
mkdir -p ${TMPDIR}

require_files ${INPUTS_TAR}
tar -xzf ${INPUTS_TAR}
check_exit_status "extract inputs" $?

Rscript bin/tsim-job.R stage1 ${TRUE_M} ${FIT_M} ${STRENGTH} ${REP} ${PI0} \
    tsim-inputs ${OUT}
check_exit_status "stage 1" $?

mkdir -p ${PARENT_DIR_OUT}
mv ${OUT} ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm -r tsim-inputs tmp

safe_exit 0
