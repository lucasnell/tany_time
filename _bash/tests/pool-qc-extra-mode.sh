#!/bin/bash
#' Local check of `02-allele-freqs/03-pool-qc.sh extra` on stand-in SNAPE
#' archives (no container, no staging): the job must write
#' `pool-qc-extra.tar` (not `pool-qc.tar`) with one row per extra pool in
#' `pool-qc-sync_time.tsv` and `pool-qc-files.tsv`, each extra pool's sync
#' row must equal a direct `pool-qc-sync.py` run on the 30 SN candidates
#' (those with SNAPE output) plus that pool, and an SN candidate without
#' SNAPE output must be skipped with a warning. Also checks that the
#' default mode (`all`) writes the same tables as the script before the
#' `extra` mode was added (commit 7ca09ab).
#'
#' Upstream files (fastp, bwa, MarkDuplicates, BAMs) are absent, so
#' `pool-qc-files.tsv` holds NAs; only its rows are checked.
#'
#' Usage, from the repo root (the scratch folder must not exist):
#'   bash _bash/tests/pool-qc-extra-mode.sh <scratch dir>
#' Prints PASS or FAIL lines.

set -u
REPO=$(pwd)
T=${1:?scratch dir}
[ -e "${T}" ] && { echo "${T} exists" 1>&2; exit 1; }
mkdir -p ${T}/dna/snape ${T}/work ${T}/direct
unset _CONDOR_SCRATCH_DIR

SN=($(cat ${REPO}/_bash/samples/time-pools-candidates.txt))
SPACE=($(cat ${REPO}/_bash/samples/space-pools-candidates.txt))
EXTRA=($(cat ${REPO}/_bash/samples/time-pools-extra.txt))
MISSING=${SN[0]}  # this SN candidate gets no SNAPE archive

#' Stand-in partially masked syncs: 200 positions; pool i is polymorphic
#' (P = 0.95) where (pos + 3 i) % 17 == 0 or (pos * (i + 1)) % 29 == 1,
#' masked where (pos + i) % 13 == 0, else monomorphic (P = 0.01). The
#' extra pools are also polymorphic at positions 191-200 (and SN pools
#' aren't), so those SNPs are private to each extra pool in its own run but
#' not in a joint run of all five.
i=0
for p in "${SN[@]}" "${EXTRA[@]}" "${SPACE[@]}"; do
    i=$((i + 1))
    [ "${p}" == "${MISSING}" ] && continue
    is_extra=0
    for e in "${EXTRA[@]}"; do [ "${p}" == "${e}" ] && is_extra=1; done
    mkdir -p ${T}/mk/${p}_snape
    awk -v i=${i} -v x=${is_extra} 'BEGIN {
        for (pos = 1; pos <= 200; pos++) {
            if (pos > 190) {
                pp = x ? 0.95 : 0.01
                printf "CONTIG1\t%d\tA\t20:0:0:5:0:0\t20:5:30:30:%s:0.0:0.2\n", pos, pp
            } else if ((pos + i) % 13 == 0) {
                printf "CONTIG1\t%d\tA\t.:.:.:.:.:.\t.\n", pos
            } else {
                pp = ((pos + 3 * i) % 17 == 0 || (pos * (i + 1)) % 29 == 1) ? 0.95 : 0.01
                printf "CONTIG1\t%d\tA\t20:0:0:5:0:0\t20:5:30:30:%s:0.0:0.2\n", pos, pp
            }
        }
    }' | gzip > ${T}/mk/${p}_snape/${p}_snape_part_masked.sync.gz
    tar -cf ${T}/dna/snape/${p}_snape.tar -C ${T}/mk ${p}_snape
done

#' The job script with the container setup removed and paths moved to the
#' scratch folder (`$1`: script, `$2`: work folder, `$3`: output folder,
#' then the job's arguments):
run_job () {
    local script=$1 w=$2 o=$3
    shift 3
    mkdir -p ${w}
    sed -e 's#^\. /app/\.bashrc#:#' \
        -e 's#^conda activate main-env#:#' \
        -e "s#^export DNA_DIR=.*#export DNA_DIR=\"${T}/dna\"#" \
        -e "s#^export PARENT_DIR_OUT=.*#export PARENT_DIR_OUT=\"${o}\"#" \
        ${script} > ${w}/job.sh
    cp -R ${REPO}/_bash/bin ${w}/
    cp ${REPO}/_bash/samples/time-pools-candidates.txt \
        ${REPO}/_bash/samples/space-pools-candidates.txt \
        ${REPO}/_bash/samples/time-pools-extra.txt \
        ${REPO}/_bash/references/mito-like-nuclear.bed ${w}/
    (cd ${w} && bash job.sh "$@" > job.out 2> job.err)
    echo "job exit status ($(basename ${w})): $?"
}
run_job ${REPO}/_bash/02-allele-freqs/03-pool-qc.sh ${T}/work ${T}/out extra

n_fail=0
check () { if eval "$2"; then echo "PASS: $1"; else echo "FAIL: $1"; n_fail=$((n_fail + 1)); fi; }

check "pool-qc-extra.tar written" "[ -f ${T}/out/pool-qc-extra.tar ]"
check "pool-qc.tar not written" "[ ! -f ${T}/out/pool-qc.tar ]"
mkdir ${T}/x && tar -xf ${T}/out/pool-qc-extra.tar -C ${T}/x 2> /dev/null
X=${T}/x/pool-qc-extra
check "one sync row per extra pool" \
    "[ \$(tail -n +2 ${X}/pool-qc-sync_time.tsv | wc -l) -eq ${#EXTRA[@]} ]"
check "one files row per extra pool" \
    "[ \$(tail -n +2 ${X}/pool-qc-files.tsv | wc -l) -eq ${#EXTRA[@]} ]"
check "one run table per extra pool" \
    "[ \$(ls ${X}/runs/*.tsv | wc -l) -eq ${#EXTRA[@]} ]"
check "missing SN candidate warned about" \
    "grep -q 'no SNAPE output for ${MISSING}' ${T}/work/job.err"

#' Direct runs: SN candidates with archives plus one extra pool.
SN_HAVE=()
for p in "${SN[@]}"; do [ "${p}" != "${MISSING}" ] && SN_HAVE+=(${p}); done
for p in "${SN_HAVE[@]}" "${EXTRA[@]}"; do
    cp ${T}/mk/${p}_snape/${p}_snape_part_masked.sync.gz ${T}/direct/${p}.sync.gz
done
for e in "${EXTRA[@]}"; do
    (cd ${T}/direct && python3 ${REPO}/_bash/bin/pool-qc-sync.py --min-pp 0.9 \
        -o run_${e}.tsv ${SN_HAVE[@]/%/.sync.gz} ${e}.sync.gz > /dev/null)
    want=$(awk -F'\t' -v p=${e} '$1 == p' ${T}/direct/run_${e}.tsv)
    got=$(awk -F'\t' -v p=${e} '$1 == p' ${X}/pool-qc-sync_time.tsv)
    check "${e} row matches a direct run (${want//$'\t'/ })" "[ \"${got}\" == \"${want}\" ]"
done
#' The extra pools' private counts must differ from a joint run of all
#' five (else the one-at-a-time runs wouldn't matter here):
(cd ${T}/direct && python3 ${REPO}/_bash/bin/pool-qc-sync.py --min-pp 0.9 \
    -o joint.tsv ${SN_HAVE[@]/%/.sync.gz} ${EXTRA[@]/%/.sync.gz} > /dev/null)
check "one-at-a-time private counts differ from a joint run" \
    "! diff <(awk -F'\t' 'NR > 1 {print \$1, \$6}' ${X}/pool-qc-sync_time.tsv | sort) \
            <(grep -F -f <(printf '%s\n' ${EXTRA[@]}) ${T}/direct/joint.tsv | awk -F'\t' '{print \$1, \$6}' | sort) > /dev/null"

#' Default mode, new vs. old script, on the same stand-in archives:
git -C ${REPO} show 7ca09ab:_bash/02-allele-freqs/03-pool-qc.sh > ${T}/old.sh
run_job ${T}/old.sh ${T}/work-old ${T}/out-old
run_job ${REPO}/_bash/02-allele-freqs/03-pool-qc.sh ${T}/work-all ${T}/out-all
mkdir ${T}/xo ${T}/xa
tar -xf ${T}/out-old/pool-qc.tar -C ${T}/xo 2> /dev/null
tar -xf ${T}/out-all/pool-qc.tar -C ${T}/xa 2> /dev/null
for f in pool-qc-sync_time.tsv pool-qc-sync_space.tsv pool-qc-files.tsv; do
    check "default mode: ${f} same as before" \
        "[ -s ${T}/xa/pool-qc/${f} ] && cmp -s ${T}/xo/pool-qc/${f} ${T}/xa/pool-qc/${f}"
done

echo "Failures: ${n_fail}"
