#!/bin/bash

#'
#' Local check of `bin/baypass-drop-pools.sh` on toy inputs (3 pools, drop
#' the first) and its failure cases. Optional second part: with
#' `INPUTS_DIR` (an extracted `baypass-inputs_<tag>` folder) and
#' `OMEGA_FILE` set, runs it on real inputs with `covariates/d13C_1.pools`
#' and checks line and column counts and that the kept columns match.
#'
#' Usage (from `_bash/`): tests/baypass-drop-pools-test.sh
#' Ends with PASS (exit 0) or FAIL (exit 1).
#'

BIN=$(cd "$(dirname "$0")/../bin" && pwd)
COVS=$(cd "$(dirname "$0")/../03-select-time/covariates" && pwd)
TMP=$(mktemp -d)
FAILS=0
fail () { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

cd ${TMP}
printf '1 2 3 4 5 6\n7 8 9 10 11 12\n' > g
printf '80 80 40\n' > s
printf '1 2 3\n2 5 6\n3 6 9\n' > o
printf '0 1 1\n' > m
${BIN}/baypass-drop-pools.sh m g s o || fail "toy run exited non-zero"
[ "$(cat g)" == "$(printf '3 4 5 6\n9 10 11 12')" ] || fail "toy gfile: $(cat g)"
[ "$(cat s)" == "80 40" ] || fail "toy poolsize: $(cat s)"
[ "$(cat o)" == "$(printf '5 6\n6 9')" ] || fail "toy omega: $(cat o)"

# All kept: unchanged.
printf '1 2 3 4\n' > g; printf '80 80\n' > s; printf '1 0\n0 1\n' > o
printf '1 1\n' > m
${BIN}/baypass-drop-pools.sh m g s o || fail "all-kept run exited non-zero"
[ "$(cat g)" == "1 2 3 4" ] || fail "all-kept changed gfile"

# Failure cases must exit non-zero and leave files unchanged.
printf '1 0 1\n' > m
${BIN}/baypass-drop-pools.sh m g s o 2> /dev/null \
    && fail "pool-count mismatch not caught"
[ "$(cat g)" == "1 2 3 4" ] || fail "mismatch changed gfile"
printf '1 0\n' > m
${BIN}/baypass-drop-pools.sh m g s o 2> /dev/null \
    && fail "single kept pool not caught"
printf '1 2\n' > m
${BIN}/baypass-drop-pools.sh m g s o 2> /dev/null \
    && fail "non-0/1 mask not caught"

if [ -n "${INPUTS_DIR}" ] && [ -n "${OMEGA_FILE}" ]; then
    cp ${INPUTS_DIR}/tany.genobaypass.sub1 g
    cp ${INPUTS_DIR}/tany.poolsize s
    cp ${OMEGA_FILE} o
    ${BIN}/baypass-drop-pools.sh ${COVS}/d13C_1.pools g s o \
        || fail "real run exited non-zero"
    N_IN=$(wc -l < ${INPUTS_DIR}/tany.genobaypass.sub1 | tr -d ' ')
    N_OUT=$(wc -l < g | tr -d ' ')
    [ "${N_IN}" == "${N_OUT}" ] || fail "real gfile lines ${N_IN} -> ${N_OUT}"
    [ "$(awk '{print NF}' g | sort -u)" == "32" ] || fail "real gfile not 32 columns"
    [ "$(awk '{print NF}' s)" == "16" ] || fail "real poolsize not 16 pools"
    [ "$(wc -l < o | tr -d ' ')" == "16" ] || fail "real omega not 16 rows"
    # d13C_1 drops pool 1, so kept columns are 3..34 of the input:
    cut -d' ' -f3-34 ${INPUTS_DIR}/tany.genobaypass.sub1 | cmp -s - g \
        || fail "real gfile columns don't match input columns 3-34"
    awk 'NR > 1 { $1 = ""; sub(/^ +/, ""); print }' ${OMEGA_FILE} \
        | awk '{ $1 = $1; print }' | cmp -s - o \
        || fail "real omega isn't rows/columns 2-17 of the input"
    echo "Real inputs: ${N_OUT} SNPs, 16 pools kept"
fi

cd - > /dev/null
echo "(temporary folder left for inspection: ${TMP})"
if (( FAILS == 0 )); then echo PASS; exit 0; else echo "FAIL (${FAILS})"; exit 1; fi
