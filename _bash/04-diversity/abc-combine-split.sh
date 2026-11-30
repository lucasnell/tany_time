#!/bin/bash

#'
#' Join the parts of ABC batches that were rerun in parts
#' (`abc_split.txt`, from `_R/make-job-lists.R`) into the batch's usual
#' output, `sims/abc-<variant>-<model>-b<batch>.tsv.gz`, then move the parts
#' to `sims/parts/` so nothing reads them twice.
#'
#' Run on the submit server from `_bash/04-diversity/` once a round's part
#' jobs pass `check-step.sh` (the files are small). A batch is joined only
#' if all its parts are on staging, each with one header and one row per
#' simulation, with identical headers and the seeds the batch expects; an
#' existing batch output is never overwritten.
#'

S=${STAGING:-/staging/l/lnell}
SIMS=${S}/dna/abc/sims
SPLIT=abc_split.txt

if [ ! -f ${SPLIT} ]; then
    echo "Run from _bash/04-diversity/ (no ${SPLIT})" 1>&2
    exit 2
fi
mkdir -p ${SIMS}/parts

n_done=0; n_wait=0; n_bad=0
for parent in $(cut -d, -f1-3 ${SPLIT} | sed 's/s[0-9]*$//' | sort -u); do
    IFS=, read -r v m b <<< "${parent}"
    out=${SIMS}/abc-${v}-${m}-b${b}.tsv.gz
    if [ -f ${out} ]; then
        echo "exists, skipped: $(basename ${out})"
        continue
    fi
    parts=()
    seeds=()
    n_exp=0
    ok=1
    while IFS=, read -r pv pm pb s0 n; do
        f=${SIMS}/abc-${pv}-${pm}-b${pb}.tsv.gz
        if [ ! -f ${f} ]; then
            ok=0
            break
        fi
        rows=$(gzip -dc ${f} | wc -l)
        if (( rows != n + 1 )); then
            echo "PROBLEM: $(basename ${f}): ${rows} rows (expected $((n + 1)))"
            ok=-1
            break
        fi
        parts+=(${f})
        for ((i = 0; i < n; i++)); do seeds+=($((s0 + i))); done
        n_exp=$((n_exp + n))
    done < <(grep "^${v},${m},${b}s[0-9]*," ${SPLIT})
    if (( ok == 0 )); then
        n_wait=$((n_wait + 1))
        continue
    elif (( ok < 0 )); then
        n_bad=$((n_bad + 1))
        continue
    fi
    # Identical headers:
    n_head=$(for f in "${parts[@]}"; do gzip -dc ${f} | head -n 1; done | sort -u | wc -l)
    if (( n_head != 1 )); then
        echo "PROBLEM: parts of ${v}-${m}-b${b} have different headers"
        n_bad=$((n_bad + 1))
        continue
    fi
    tmp=$(mktemp)
    gzip -dc ${parts[0]} | head -n 1 > ${tmp}
    for f in "${parts[@]}"; do gzip -dc ${f} | tail -n +2 >> ${tmp}; done
    # Seeds (column `seed`) are the batch's, in order:
    col=$(head -n 1 ${tmp} | tr '\t' '\n' | grep -nx seed | cut -d: -f1)
    got=$(tail -n +2 ${tmp} | cut -f ${col} | tr '\n' ' ')
    want="$(echo ${seeds[@]}) "
    if [ "${got}" != "${want}" ] || (( $(wc -l < ${tmp}) != n_exp + 1 )); then
        echo "PROBLEM: ${v}-${m}-b${b}: seeds or row count not as expected"
        rm ${tmp}
        n_bad=$((n_bad + 1))
        continue
    fi
    gzip -c ${tmp} > ${out} && rm ${tmp}
    mv "${parts[@]}" ${SIMS}/parts/
    echo "joined: $(basename ${out}) (${n_exp} simulations from ${#parts[@]} parts)"
    n_done=$((n_done + 1))
done

echo "Joined: ${n_done}; waiting for parts: ${n_wait}; problems: ${n_bad}"
(( n_bad == 0 ))
