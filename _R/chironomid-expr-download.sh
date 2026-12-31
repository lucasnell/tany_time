#!/usr/bin/env bash
#
# Download read 1 of 12 whole-body RNA-seq libraries from ENA, for
# `_R/chironomid-expr.R` (owner, 2026-12-30): Polypedilum vanderplanki
# (DRP002405: egg, larva, pupa, male, female) and Chironomus dilutus
# (SRP153591: female, pupa, male, 3rd, 4th, 1st, 2nd instar). ~14 GB, into
# <outdir>; each file is checked against ENA's MD5. Rerunning resumes.
#
# usage: chironomid-expr-download.sh <outdir>
#
set -euo pipefail
OUT=$1
mkdir -p "${OUT}"
get() {
    local r=$1 out=$2 line url md5
    [ -f "${out}/${r}_1.fastq.gz" ] && return 0
    line=$(curl -sS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${r}&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" | tail -n 1)
    url=$(printf '%s\n' "${line}" | tr '\t;' '\n\n' | grep "_1.fastq.gz")
    md5=$(printf '%s\n' "${line}" | tr '\t;' '\n\n' | grep -E '^[0-9a-f]{32}$' | head -n 1)
    curl -sS --retry 10 --retry-all-errors --retry-delay 10 -C - -o "${out}/${r}_1.fastq.gz.part" "https://${url}"
    if [ "$(md5 -q "${out}/${r}_1.fastq.gz.part")" != "${md5}" ]; then
        echo "${r}: MD5 mismatch"; return 1
    fi
    mv "${out}/${r}_1.fastq.gz.part" "${out}/${r}_1.fastq.gz"
    echo "${r}: OK"
}
export -f get
printf '%s\n' DRR02475{2,3,4,5,6} SRR75226{70,71,72,73,74,75,76} \
    | xargs -P 4 -I {} bash -c 'get "$1" "$2"' _ {} "${OUT}"
