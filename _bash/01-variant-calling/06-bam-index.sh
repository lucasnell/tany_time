#!/bin/bash

#'
#' Index each pool's `02-bwa` BAM (coordinate-sorted; `02-bwa` deletes its
#' index after use) so `02-allele-freqs/05-freebayes` can read one region at
#' a time (design `_R/indel-design.md`). Duplicate removal is done there, on
#' each region's reads, so no second set of BAMs is stored (owner,
#' 2026-12-02: staging had ~150 GB free).
#'
#' The BAM is read in place on staging; only the index (a few MB) is
#' written: `/staging/l/lnell/dna/bwa/<pool>_bwa.bam.bai`.
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate indel-env

export THREADS=$(count_threads)

# Edit these for your system:
export PARENT_DIR="/staging/l/lnell/dna/bwa"


export READ_BASE=$1
export IN_BAM=${READ_BASE}_bwa.bam

require_files ${PARENT_DIR}/${IN_BAM}

samtools index -@ $(($THREADS - 1)) -o ${IN_BAM}.bai ${PARENT_DIR}/${IN_BAM}
check_exit_status "samtools index" $?

#' Sanity check: the index works (reads on the first T. gracilentus contig).
n=$(samtools view -c -X ${PARENT_DIR}/${IN_BAM} ${IN_BAM}.bai CONTIG1)
check_exit_status "samtools view with index" $?
echo "Reads on CONTIG1: ${n}"

mv ${IN_BAM}.bai ${PARENT_DIR}/
check_exit_status "move index to staging" $?

safe_exit 0
