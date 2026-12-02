#!/bin/bash

#'
#' Duplicate-free BAMs on T. gracilentus contigs, for indel calling
#' (`02-allele-freqs/05-freebayes`; design `_R/indel-design.md`). Same
#' duplicate removal as `03-mpileup` (Picard MarkDuplicates,
#' REMOVE_DUPLICATES=true), then only reads on T. gracilentus contigs are
#' kept (`target_contigs.bed` in the hologenome archive) to save space. No
#' indel realignment: freebayes realigns reads locally into haplotypes.
#'
#' Output: `/staging/l/lnell/dna/nodups/<pool>_nodups.bam` and `.bai`.
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate main-env

export THREADS=$(count_threads)

# Edit these for your system:
export PARENT_DIR_IN="/staging/l/lnell/dna/bwa"
export PARENT_DIR_OUT="/staging/l/lnell/dna/nodups"
export HOLO_TAR_FULL_PATH="/staging/l/lnell/hologenome.tar"


export READ_BASE=$1

export IN_BAM=${READ_BASE}_bwa.bam
export MARKDUP_OUT=${READ_BASE}_markdup.bam
export OUT_BAM=${READ_BASE}_nodups.bam

require_files ${PARENT_DIR_IN}/${IN_BAM} ${HOLO_TAR_FULL_PATH}

mkdir -p ${PARENT_DIR_OUT}

cp ${PARENT_DIR_IN}/${IN_BAM} ./
check_exit_status "copy BAM" $?

tar -xf ${HOLO_TAR_FULL_PATH} -C ./ hologenome/target_contigs.bed \
    && mv hologenome/target_contigs.bed ./ \
    && rm -r hologenome
check_exit_status "extract target_contigs.bed" $?


# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
conda activate gatk-env

gatk MarkDuplicates \
    REMOVE_DUPLICATES=true \
    I=${IN_BAM} \
    O=${MARKDUP_OUT} \
    M=${READ_BASE}_markdup_report.txt \
    VALIDATION_STRINGENCY=SILENT \
    VERBOSITY=WARNING
check_exit_status "Picard_MarkDuplicates" $?

conda deactivate
# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

rm ${IN_BAM}

samtools index -@ $(($THREADS - 1)) ${MARKDUP_OUT}
check_exit_status "samtools index (markdup)" $?

samtools view -@ $(($THREADS - 1)) -b -L target_contigs.bed \
    -o ${OUT_BAM} ${MARKDUP_OUT}
check_exit_status "samtools view (target contigs)" $?
rm ${MARKDUP_OUT} ${MARKDUP_OUT}.bai

samtools index -@ $(($THREADS - 1)) ${OUT_BAM}
check_exit_status "samtools index (nodups)" $?

call_bam_stats ${OUT_BAM} "(nodups, T. gracilentus contigs)"

mv ${OUT_BAM} ${OUT_BAM}.bai ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm target_contigs.bed ${READ_BASE}_markdup_report.txt ${OUT_BAM/.bam/.stats}

safe_exit 0
