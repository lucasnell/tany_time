#!/usr/bin/env bash
#
# Extract CONTIG39:4,217,464-4,317,464 (the Dhc1 SNP +/- 50 kb) from each
# SN pool's UNMASKED SNAPE sync (`01-snape` archives in the local data
# folder), for `_R/dhc1-unmasked.R`: variants that SNAPE's mask or the
# BayPass input filters removed (owner's question, 2026-12-19).
#
# Unmasked sync columns: contig, pos, ref, counts A:T:C:G:N:del, and the
# SNAPE record (ref count:alt count:...:P(polymorphic):...:frequency).
#
# Writes <data dir>/dhc1-unmasked/<pool>.txt.gz. Run from the repo root:
#   bash _R/dhc1-unmasked-extract.sh
# Each pool streams the whole file (~2.5 min); 4 run at once.

set -euo pipefail

if [ -d /Volumes/lan_images4/tany_time ]; then
    D=/Volumes/lan_images4/tany_time
else
    D=/Volumes/LAN_4TB_SSD/tany_time
fi
OUT=${D}/dhc1-unmasked
mkdir -p "${OUT}"

extract() {
    pool=$1
    f=${D}/snape/${pool}_snape.tar
    if [ -s "${OUT}/${pool}.txt.gz" ]; then
        echo "${pool}: exists"
        return 0
    fi
    tar -xOf "${f}" "${pool}_snape/${pool}_snape.sync.gz" \
        | gzip -dc \
        | awk -F'\t' '$1 == "CONTIG39" && $2 >= 4217464 && $2 <= 4317464' \
        | gzip > "${OUT}/${pool}.txt.gz.tmp"
    mv "${OUT}/${pool}.txt.gz.tmp" "${OUT}/${pool}.txt.gz"
    echo "${pool}: $(gzip -dc "${OUT}/${pool}.txt.gz" | wc -l) lines"
}
export -f extract
export D OUT

xargs -P 4 -I{} bash -c 'extract {}' < _bash/samples/time-pools.txt
