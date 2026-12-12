#!/bin/bash

#' Per-pool QC metrics used to decide which pools to include
#' (`_R/pool-qc.R`), computed for all candidate pools in each sample set
#' before any allele-frequency analysis:
#'
#' - From partially masked gSYNC files (`pool-qc-sync.py`), per set:
#'   missing-data rate after masking, number of SNPs, and number of private
#'   SNPs (SNPs found only in that pool among the set's candidates).
#' - From upstream outputs (`pool-qc-files.py`): GC content and duplication
#'   rate from fastp, duplication rate from Picard MarkDuplicates, mapping
#'   rates from `bamtools stats`, and reads assigned to T. gracilentus vs.
#'   other species in the combined reference (`02-bwa`). Reads in
#'   `mito-like-nuclear.bed` (a mitochondrial-like stretch of CONTIG37 that
#'   control-region reads map to; `_bash/tests/contig37-spot.sh`) are
#'   counted from each pool's BAM and removed from T. gracilentus reads.
#'
#' Candidate pools come from `time-pools-candidates.txt` and
#' `space-pools-candidates.txt` (transferred from `_bash/samples/`; written
#' by `_R/make-job-lists.R`).
#'
#' Output: `pool-qc.tar` containing `pool-qc-sync_time.tsv`,
#' `pool-qc-sync_space.tsv`, `pool-qc-files.tsv`, and `species-counts/`
#' (each pool's reads per reference group from `02-bwa`, for the
#' mitochondrial contamination index in `_R/mito-contam.R`).
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate main-env


# Edit these for your system:
export DNA_DIR="/staging/l/lnell/dna"
export PARENT_DIR_OUT="/staging/l/lnell/dna/pool-qc"

# Minimum SNAPE P(polymorphic) for a SNP (same as `01-snape`):
export MIN_PP=0.9


#' Mode (first argument): `all` (default) computes every metric for the
#' candidates of both sets. `extra` computes them only for the pools in
#' `time-pools-extra.txt` (non-SN Mývatn pools; owner, 2026-12-11), each
#' pool's sync metrics from its own run with the 30 SN candidates, so its
#' private SNPs are counted among the same pools as theirs were. Output
#' `pool-qc-extra.tar`, so `pool-qc.tar` is left as it is.
export MODE=${1:-all}

if [ "${MODE}" == "all" ]; then
    require_files time-pools-candidates.txt space-pools-candidates.txt \
        mito-like-nuclear.bed
    export TIME_SAMPS=($(cat time-pools-candidates.txt))
    export SPACE_SAMPS=($(cat space-pools-candidates.txt))
    export FILE_SAMPS=("${TIME_SAMPS[@]}" "${SPACE_SAMPS[@]}")
    export OUT_DIR=pool-qc
    IN_LISTS="time-pools-candidates.txt space-pools-candidates.txt"
elif [ "${MODE}" == "extra" ]; then
    require_files time-pools-candidates.txt time-pools-extra.txt \
        mito-like-nuclear.bed
    export TIME_SAMPS=($(cat time-pools-candidates.txt))
    export EXTRA_SAMPS=($(cat time-pools-extra.txt))
    export FILE_SAMPS=("${EXTRA_SAMPS[@]}")
    export OUT_DIR=pool-qc-extra
    IN_LISTS="time-pools-candidates.txt time-pools-extra.txt"
else
    echo "ERROR: unknown mode ${MODE} (all or extra)" 1>&2
    safe_exit 1
fi

mkdir ${OUT_DIR}
mv ${IN_LISTS} mito-like-nuclear.bed ./${OUT_DIR}/
cd ${OUT_DIR}



#' ========================================================================
#' Metrics from upstream outputs (one row per pool)
#' ========================================================================

pool-qc-files.py --header > pool-qc-files.tsv
mkdir species-counts

for samp in "${FILE_SAMPS[@]}"; do
    mkdir tmp
    # Missing files are reported as NA by `pool-qc-files.py`, so failures
    # here only print warnings.
    tar -xzf ${DNA_DIR}/trimmed/trimmed_${samp}.tar.gz -C tmp \
        trimmed_${samp}/fastp.json \
        || echo "WARNING: no fastp.json for ${samp}" 1>&2
    tar -xzf ${DNA_DIR}/bwa/${samp}_bwa.tar.gz -C tmp \
        --wildcards "${samp}_bwa/*.stats" "${samp}_bwa/*_species-counts.tsv" \
        || echo "WARNING: no bamtools stats for ${samp}" 1>&2
    tar -xzf ${DNA_DIR}/mpileup/${samp}_mpileup.tar.gz -C tmp \
        ${samp}_mpileup/${samp}_bwa_nodups_report.txt \
        || echo "WARNING: no MarkDuplicates report for ${samp}" 1>&2
    # Records in the final BAM (all MAPQ >= 20, primary) overlapping the
    # mitochondrial-like stretch; reads the whole BAM (no index):
    ML_ARG=""
    if [ -f ${DNA_DIR}/bwa/${samp}_bwa.bam ]; then
        N_ML=$(samtools view -c -@ 2 -L mito-like-nuclear.bed \
            ${DNA_DIR}/bwa/${samp}_bwa.bam)
        check_exit_status "count mito-like reads (${samp})" $?
        ML_ARG="--mito-like ${N_ML}"
    else
        echo "WARNING: no BAM for ${samp}" 1>&2
    fi
    pool-qc-files.py --pool ${samp} \
        --fastp tmp/trimmed_${samp}/fastp.json \
        --bwa-dir tmp/${samp}_bwa \
        --markdup tmp/${samp}_mpileup/${samp}_bwa_nodups_report.txt \
        ${ML_ARG} >> pool-qc-files.tsv
    check_exit_status "pool-qc-files.py (${samp})" $?
    if [ -f tmp/${samp}_bwa/${samp}_species-counts.tsv ]; then
        cp tmp/${samp}_bwa/${samp}_species-counts.tsv species-counts/
    fi
    rm -r tmp
done



#' ========================================================================
#' Metrics from partially masked gSYNC files (per sample set)
#' ========================================================================

#' Extracts each listed pool's partially masked sync as `<pool>.sync.gz`
#' and sets HAVE_SAMPS to the pools extracted. Pools without SNAPE output
#' are skipped (reported in stderr), so they have no row in the output and
#' are excluded by `_R/pool-qc.R`.
extract_syncs () {
    HAVE_SAMPS=()
    local samp
    for samp in "$@"; do
        if [ ! -f ${DNA_DIR}/snape/${samp}_snape.tar ]; then
            echo "WARNING: no SNAPE output for ${samp}; skipping" 1>&2
            continue
        fi
        tar -xf ${DNA_DIR}/snape/${samp}_snape.tar \
            ${samp}_snape/${samp}_snape_part_masked.sync.gz \
            && mv ${samp}_snape/${samp}_snape_part_masked.sync.gz ./${samp}.sync.gz \
            && rm -r ${samp}_snape
        check_exit_status "extract ${samp}" $?
        HAVE_SAMPS+=(${samp})
    done
}

if [ "${MODE}" == "all" ]; then

    for type in TIME SPACE; do

        SAMPS="${type}_SAMPS[@]"
        SAMPS=("${!SAMPS}")
        type_lc=$(echo "${type}" | tr '[:upper:]' '[:lower:]')

        extract_syncs "${SAMPS[@]}"

        pool-qc-sync.py --min-pp ${MIN_PP} -o pool-qc-sync_${type_lc}.tsv \
            ${HAVE_SAMPS[@]/%/.sync.gz}
        check_exit_status "pool-qc-sync.py (${type_lc})" $?

        rm ${HAVE_SAMPS[@]/%/.sync.gz}

    done

else

    #' One run per extra pool, with the SN candidates; the extra pool's row
    #' goes to `pool-qc-sync_time.tsv` (same columns as in `all` mode), and
    #' each run's full table is kept in `runs/`.
    extract_syncs "${TIME_SAMPS[@]}"
    SN_HAVE=("${HAVE_SAMPS[@]}")
    mkdir runs
    for samp in "${EXTRA_SAMPS[@]}"; do
        extract_syncs ${samp}
        if (( ${#HAVE_SAMPS[@]} == 0 )); then continue; fi
        pool-qc-sync.py --min-pp ${MIN_PP} -o runs/pool-qc-sync_${samp}.tsv \
            ${SN_HAVE[@]/%/.sync.gz} ${samp}.sync.gz
        check_exit_status "pool-qc-sync.py (${samp})" $?
        if [ ! -f pool-qc-sync_time.tsv ]; then
            head -n 1 runs/pool-qc-sync_${samp}.tsv > pool-qc-sync_time.tsv
        fi
        awk -F'\t' -v p=${samp} '$1 == p' runs/pool-qc-sync_${samp}.tsv \
            >> pool-qc-sync_time.tsv
        rm ${samp}.sync.gz
    done
    rm ${SN_HAVE[@]/%/.sync.gz}

fi



#' ========================================================================
#' Handle output files
#' ========================================================================

cd ..
tar -cf ${OUT_DIR}.tar ${OUT_DIR}
mkdir -p ${PARENT_DIR_OUT}
mv ${OUT_DIR}.tar ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?
rm -r ${OUT_DIR}
if [ -f tany_time.sif ]; then rm tany_time.sif; fi

safe_exit 0
