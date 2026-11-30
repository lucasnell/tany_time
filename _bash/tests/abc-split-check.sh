#!/bin/bash

#'
#' Local check of ABC batches rerun in parts: `04-diversity/abc-combine-split.sh`
#' (joins parts, checks rows and seeds, never overwrites, moves parts aside)
#' and `check-step.sh 04-diversity/01-abc-sims` (counts the parts' jobs in
#' place of the batch's). Builds a fake `_bash/` folder and staging in a
#' temporary folder; run from the repo root:
#'   bash _bash/tests/abc-split-check.sh
#' Prints PASS or FAIL lines; exits 1 on any failure.
#'

REPO=$(pwd)
T=$(mktemp -d)
B=${T}/_bash
export STAGING=${T}/staging
SIMS=${STAGING}/dna/abc/sims
mkdir -p ${B}/04-diversity/logs/01-abc-sims ${SIMS}
cp ${REPO}/_bash/check-step.sh ${B}/
cp ${REPO}/_bash/04-diversity/abc-combine-split.sh ${B}/04-diversity/

fails=0
check () {
    if eval "$2"; then echo "PASS: $1"; else echo "FAIL: $1"; fails=$((fails + 1)); fi
}

# Three batches of 4 simulations; batch 2 rerun as 2 parts of 2; batch 3
# also split, but one part has a wrong seed.
cat > ${B}/04-diversity/abc_info.txt << EOF
older,M1,1,101,4
older,M1,2,105,4
older,M1,3,109,4
EOF
cat > ${B}/04-diversity/abc_split.txt << EOF
older,M1,2s1,105,2
older,M1,2s2,107,2
older,M1,3s1,109,2
older,M1,3s2,111,2
EOF

# Output with header and one row per seed (columns as in abc-stats.R).
fake_out () {  # file, seeds...
    local f=$1; shift
    { printf "model\tseed\tt_sim\tt_all\tstat1\n"
      for s in "$@"; do printf "M1\t%s\t1\t2\t0.5\n" ${s}; done; } | gzip -c > ${f}
}
fake_log () {  # job id
    printf "001 (1.0.000) 2026-11-30 01:00:00 Job executing on host\n005 (1.0.000) 2026-11-30 02:00:00 Job terminated.\n\t(1) Normal termination (return value 0)\n" \
        > ${B}/04-diversity/logs/01-abc-sims/$1.log
}

fake_out ${SIMS}/abc-older-M1-b1.tsv.gz 101 102 103 104
fake_log older-M1-b1
fake_out ${SIMS}/abc-older-M1-b2s1.tsv.gz 105 106
fake_out ${SIMS}/abc-older-M1-b2s2.tsv.gz 107 108
fake_out ${SIMS}/abc-older-M1-b3s1.tsv.gz 109 110
fake_out ${SIMS}/abc-older-M1-b3s2.tsv.gz 111 999
for id in older-M1-b2s1 older-M1-b2s2 older-M1-b3s1 older-M1-b3s2; do fake_log ${id}; done

cd ${B}/04-diversity
out=$(bash abc-combine-split.sh)
echo "${out}" | sed 's/^/  /'
check "batch 2 joined" "[ -f ${SIMS}/abc-older-M1-b2.tsv.gz ]"
check "batch 2 has header + 4 rows" \
    "(( \$(gzip -dc ${SIMS}/abc-older-M1-b2.tsv.gz | wc -l) == 5 ))"
check "batch 2 seeds in order" \
    "[ \"\$(gzip -dc ${SIMS}/abc-older-M1-b2.tsv.gz | tail -n +2 | cut -f 2 | tr '\n' ' ')\" == '105 106 107 108 ' ]"
check "batch 2 parts moved aside" \
    "[ -f ${SIMS}/parts/abc-older-M1-b2s1.tsv.gz ] && [ ! -f ${SIMS}/abc-older-M1-b2s1.tsv.gz ]"
check "batch 3 (wrong seed) not joined" "[ ! -f ${SIMS}/abc-older-M1-b3.tsv.gz ]"
check "batch 3 reported as a problem" "echo \"\${out}\" | grep -q 'b3: seeds'"
check "batch 1 (not split) untouched" "! echo \"\${out}\" | grep -q 'b1'"

# Second run: batch 2 exists, so it's skipped, not overwritten.
out2=$(bash abc-combine-split.sh)
check "existing output skipped" "echo \"\${out2}\" | grep -q 'exists, skipped: abc-older-M1-b2.tsv.gz'"

cd ${B}
cs=$(bash check-step.sh 04-diversity/01-abc-sims)
echo "${cs}" | sed 's/^/  /'
check "check-step expects 5 jobs (1 + 2 parts + 2 parts)" "echo \"\${cs}\" | grep -q '5 expected jobs'"
check "check-step finds all 5 logs" "echo \"\${cs}\" | grep -q 'Finished OK: 5; failed: 0; running or held: 0; no log: 0'"
check "check-step: batch 3 output missing" "echo \"\${cs}\" | grep -q 'abc-older-M1-b3.tsv.gz'"

echo "Temporary folder (delete when done): ${T}"
(( fails == 0 )) && echo "ALL PASS" || { echo "${fails} FAILED"; exit 1; }
