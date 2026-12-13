#!/bin/bash

#'
#' Trajectory model simulation study (`_R/timeseries-design.md`, sections 5
#' and 7): per-SNP stage-2 fits for one chunk of one set
#' (`bin/tsim-job.R stage2`; Stan model `bin/tsim-stage2.stan`), with e_j and
#' the drift parameter fixed at the stage-1 medians. Needs the matching
#' stage-1 output on staging (`01-stage1`).
#'
#' Arguments (from `tsim_stage2_info.txt`, written by `_R/make-job-lists.R`):
#'   1-5. true model, fitted model, strength, replicate, pi0 (as in
#'        `01-stage1.sh`)
#'   6. set: fitset, cells, fnull, or score (`bin/tsim-job.R`)
#'   7. first row of the set
#'   8. number of rows
#'   9. chunk number
#'
#' Run time: ~1.0-1.2 s per SNP locally (4 chains in series), so ~1.5 h per
#' chunk of 5,000.
#'

. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate stan-env

# Edit these for your system:
export INPUTS_TAR="/staging/l/lnell/dna/tsim/tsim-inputs.tar.gz"
export STAGE1_DIR="/staging/l/lnell/dna/tsim/stage1"
export PARENT_DIR_OUT="/staging/l/lnell/dna/tsim/stage2"

export TRUE_M=$1
export FIT_M=$2
export STRENGTH=$3
export REP=$4
export PI0=$5
export SET=$6
export START=$7
export N=$8
export CHUNK=$9
export TAG=$(tsim_tag ${TRUE_M} ${FIT_M} ${STRENGTH} ${REP} ${PI0})
export S1=${STAGE1_DIR}/tsim-s1-${TAG}.rds
export OUT=tsim-s2-${TAG}-${SET}-c${CHUNK}.rds

if [ -f ${PARENT_DIR_OUT}/${OUT} ]; then
    echo "Output exists, nothing to do: ${PARENT_DIR_OUT}/${OUT}"
    safe_exit 0
fi

export TMPDIR=$(pwd)/tmp
mkdir -p ${TMPDIR}

require_files ${INPUTS_TAR} ${S1}
tar -xzf ${INPUTS_TAR}
check_exit_status "extract inputs" $?

Rscript bin/tsim-job.R stage2 ${TRUE_M} ${FIT_M} ${STRENGTH} ${REP} ${PI0} \
    ${SET} ${START} ${N} tsim-inputs ${S1} ${OUT}
check_exit_status "stage 2" $?

mkdir -p ${PARENT_DIR_OUT}
mv ${OUT} ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm -r tsim-inputs tmp

safe_exit 0
