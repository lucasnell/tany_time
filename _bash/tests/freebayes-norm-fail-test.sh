#!/bin/bash

#'
#' Local check of the `bcftools norm/view` step of
#' `02-allele-freqs/05-freebayes.sh`: the malformed-record report, and that
#' a failure keeps raw.vcf and norm.err in `failed/` and exits non-zero,
#' while a clean VCF passes and keeps nothing. Runs that block of the
#' script (from the field-count `awk` to its `check_exit_status`) with a
#' stand-in `bcftools` (norm fails, exit 8, on a record with the wrong
#' number of fields, like the real one) and the real `bin/helpers.sh`.
#'
#' Usage (from `_bash/`): tests/freebayes-norm-fail-test.sh
#' Ends with PASS (exit 0) or FAIL (exit 1).
#'

BASH_DIR=$(cd "$(dirname "$0")/.." && pwd)
TMP=$(mktemp -d)
FAILS=0
fail () { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

mkdir -p ${TMP}/stub
cat > ${TMP}/stub/bcftools << 'EOF'
#!/bin/bash
case $1 in
    norm)
        f=${@: -1}
        awk -F'\t' '/^#CHROM/ { n = NF; next } /^#/ { print; next }
            NF != n { print "[E::vcf_parse] bad columns at " $1 ":" $2 > "/dev/stderr"; exit 8 }
            { print }' ${f} ;;
    view)
        out=${@: -1}
        cat > ${out} ;;
esac
EOF
chmod +x ${TMP}/stub/bcftools

# The block under test, from the script:
sed -n "/^#' Records whose number of tab-separated fields/,/^check_exit_status \"bcftools norm\/view\"/p" \
    ${BASH_DIR}/02-allele-freqs/05-freebayes.sh > ${TMP}/block.sh
[ "$(grep -c bcftools ${TMP}/block.sh)" -ge 2 ] || fail "block not found in 05-freebayes.sh"

run_block () {
    # $1 = folder holding raw.vcf; prints the job's stdout + stderr.
    # `safe_exit` (helpers.sh) detects a job by /proc, which macOS lacks,
    # so it is replaced by a plain exit.
    ( cd $1 && export PATH=${TMP}/stub:${PATH} && . ${BASH_DIR}/bin/helpers.sh \
        && safe_exit () { exit $1; } \
        && GENOME=g.fa CHUNK=TEST OUT_VCF=out.vcf.gz PARENT_DIR_OUT=$1/staging \
        && . ${TMP}/block.sh && echo "BLOCK DONE" ) 2>&1
}

hdr=$(printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB')
row=$(printf 'C1\t10\t.\tA\tAT\t50\t.\tX=1\tGT\t0\t1')

mkdir -p ${TMP}/good ${TMP}/bad
printf '%s\n%s\n' "${hdr}" "${row}" > ${TMP}/good/raw.vcf
printf '%s\n%s\nC1\t20\t.\tA\tAT\t50\t.\tX=1\n%s\n' "${hdr}" "${row}" "${row}" > ${TMP}/bad/raw.vcf

out=$(run_block ${TMP}/good)
echo "${out}" | grep -q "Records with the wrong number of fields: 0" || fail "good: count not 0"
echo "${out}" | grep -q "BLOCK DONE" || fail "good: block didn't finish"
[ -d ${TMP}/good/staging/failed ] && fail "good: failed/ created"

out=$(run_block ${TMP}/bad)
echo "${out}" | grep -q "C1:20 has 8 fields (header 11)" || fail "bad: record not reported"
echo "${out}" | grep -q "Records with the wrong number of fields: 1" || fail "bad: count not 1"
echo "${out}" | grep -q "BLOCK DONE" && fail "bad: block didn't stop"
[ -f ${TMP}/bad/staging/failed/raw_TEST.vcf.gz ] || fail "bad: raw.vcf not kept"
gzip -dc ${TMP}/bad/staging/failed/raw_TEST.vcf.gz | cmp -s - ${TMP}/bad/raw.vcf \
    || fail "bad: kept raw.vcf differs"
grep -q "bad columns at C1:20" ${TMP}/bad/staging/failed/norm_TEST.err 2> /dev/null \
    || fail "bad: norm.err not kept"

echo "(temporary folder left for inspection: ${TMP})"
if (( FAILS == 0 )); then echo PASS; exit 0; else echo "FAIL (${FAILS})"; exit 1; fi
