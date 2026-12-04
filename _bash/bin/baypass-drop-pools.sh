#!/bin/bash

#'
#' Keep a subset of pools in BayPass inputs, for a covariate that some
#' pools lack (`_R/env-design.md`, section 4).
#'
#' Usage: baypass-drop-pools.sh <mask> <gfile> <poolsizefile> <omegafile>
#'
#'   mask          one line, one 0/1 per pool in the inputs' pool order
#'                 (1 = keep); `covariates/<covariate>.pools`
#'   gfile         read counts, 2 columns per pool (BayPass `-gfile`)
#'   poolsizefile  one line, one haploid size per pool
#'   omegafile     pool covariance matrix Ω (BayPass `-omegafile`)
#'
#' Rewrites the three input files in place. The Ω of the kept pools is the
#' submatrix of the full Ω (marginal of a multivariate normal), so no new
#' Ω is estimated. Fails (exit 1) unless every file has as many pools as
#' the mask and at least two pools are kept. With all pools kept, files
#' are left untouched.
#'

if [ "$#" -ne 4 ]; then
    echo "Usage: $0 <mask> <gfile> <poolsizefile> <omegafile>" 1>&2
    exit 1
fi
MASK=$1; GF=$2; SF=$3; OF=$4
for f in ${MASK} ${GF} ${SF} ${OF}; do
    if [ ! -s "${f}" ]; then
        echo "$0: missing or empty file: ${f}" 1>&2
        exit 1
    fi
done

N=$(awk 'NR == 1 { print NF }' ${MASK})
N_KEEP=$(awk 'NR == 1 { s = 0; for (i = 1; i <= NF; i++) {
    if ($i != 0 && $i != 1) { print -1; exit }; s += $i }; print s }' ${MASK})
if [ "$(wc -l < ${MASK} | tr -d ' ')" -ne 1 ] || (( N_KEEP < 0 )); then
    echo "$0: mask must be one line of 0s and 1s" 1>&2
    exit 1
fi
if (( N_KEEP < 2 )); then
    echo "$0: fewer than 2 pools kept" 1>&2
    exit 1
fi

# Check pool counts before changing anything:
if ! awk -v n=${N} 'NF != 2 * n { bad = 1; exit } END { exit bad }' ${GF}; then
    echo "$0: ${GF} doesn't have 2 x ${N} columns on every line" 1>&2
    exit 1
fi
if [ "$(wc -l < ${SF} | tr -d ' ')" -ne 1 ] || \
    ! awk -v n=${N} 'NF != n { exit 1 }' ${SF}; then
    echo "$0: ${SF} isn't one line of ${N} pool sizes" 1>&2
    exit 1
fi
if [ "$(wc -l < ${OF} | tr -d ' ')" -ne ${N} ] || \
    ! awk -v n=${N} 'NF != n { bad = 1; exit } END { exit bad }' ${OF}; then
    echo "$0: ${OF} isn't a ${N} x ${N} matrix" 1>&2
    exit 1
fi

if (( N_KEEP == N )); then
    exit 0
fi

# keep[i] = 1 for kept pools (read from the mask, the first file):
SUBSET='
FNR == NR { for (i = 1; i <= NF; i++) keep[i] = $i; next }
'
awk "${SUBSET}"'{ s = ""
    for (i = 1; i <= NF / 2; i++) if (keep[i]) s = s (s == "" ? "" : " ") $(2*i-1) " " $(2*i)
    print s }' ${MASK} ${GF} > ${GF}.tmp \
&& awk "${SUBSET}"'{ s = ""
    for (i = 1; i <= NF; i++) if (keep[i]) s = s (s == "" ? "" : " ") $i
    print s }' ${MASK} ${SF} > ${SF}.tmp \
&& awk "${SUBSET}"'keep[FNR] { s = ""
    for (i = 1; i <= NF; i++) if (keep[i]) s = s (s == "" ? "" : " ") $i
    print s }' ${MASK} ${OF} > ${OF}.tmp \
&& mv ${GF}.tmp ${GF} && mv ${SF}.tmp ${SF} && mv ${OF}.tmp ${OF}
if [ $? -ne 0 ]; then
    echo "$0: subsetting failed" 1>&2
    exit 1
fi

exit 0
