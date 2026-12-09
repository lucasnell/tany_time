#!/bin/bash

#'
#' SNP-mask coverage per contig for one pool, to mask indel pools the same
#' way as SNPs (`_R/indel-design.md`, decision 6; owner, 2026-12-09). The
#' SNP mask's own coverage histogram (`.cov` of `01-snape`) wasn't kept, so
#' it is recovered from the pool's `01-snape` archive:
#'
#' - `<pool>_maxcov.tsv` (contig, unmasked sites, largest coverage at an
#'   unmasked site) from the partly masked sync (coverage and indel masks
#'   only): every unmasked site has coverage <= the mask's ceiling, so the
#'   largest is the ceiling in practice.
#' - `<pool>_covhist.tsv` (contig, coverage, sites) from the unmasked sync,
#'   sites with coverage > 0, to check the ceiling against the mask's
#'   95th-percentile rule (`_R/indel-snp-maxcov.R`).
#'
#' Coverage = A + T + C + G reads in the sync field, as `MaskSYNC_snape.py`
#' computes it. Reads the archive on staging without copying it.
#'
#' Argument: pool name (`../samples/time-pools.txt`).
#' Output: `/staging/l/lnell/dna/snape/maxcov/<pool>_{maxcov,covhist}.tsv`.
#'


. /app/.bashrc
. bin/helpers.sh || exit 1

# Edit these for your system:
export PARENT_DIR_IN="/staging/l/lnell/dna/snape"
export PARENT_DIR_OUT="/staging/l/lnell/dna/snape/maxcov"

export POOL=$1
export TAR=${PARENT_DIR_IN}/${POOL}_snape.tar
require_files ${TAR}

COV_AWK='function cv(s,  x) { split(s, x, ":"); return x[1]+x[2]+x[3]+x[4] }'

tar -xOf ${TAR} ${POOL}_snape/${POOL}_snape_part_masked.sync.gz \
    | gzip -dc \
    | awk -F'\t' "${COV_AWK}"'
        $4 != ".:.:.:.:.:." { c = cv($4); n[$1]++; if (c > m[$1]) m[$1] = c }
        END { for (k in n) print k "\t" n[k] "\t" m[k] }' \
    > ${POOL}_maxcov.tsv
check_exit_status "max coverage (part-masked sync)" $?

tar -xOf ${TAR} ${POOL}_snape/${POOL}_snape.sync.gz \
    | gzip -dc \
    | awk -F'\t' "${COV_AWK}"'
        { c = cv($4); if (c > 0) h[$1 "\t" c]++ }
        END { for (k in h) print k "\t" h[k] }' \
    > ${POOL}_covhist.tsv
check_exit_status "coverage histogram (unmasked sync)" $?

for f in ${POOL}_maxcov.tsv ${POOL}_covhist.tsv; do
    if [ ! -s ${f} ]; then
        echo "${f} is empty" 1>&2
        safe_exit 2
    fi
done
echo "Contigs with unmasked sites: $(wc -l < ${POOL}_maxcov.tsv)"

mkdir -p ${PARENT_DIR_OUT}
mv ${POOL}_maxcov.tsv ${POOL}_covhist.tsv ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

safe_exit 0
