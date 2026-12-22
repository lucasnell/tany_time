#!/bin/bash

#'
#' Indel calls from pooled reads with freebayes (structural-variant option
#' 2; design `_R/indel-design.md`, owner's choices 2026-12-02): one region
#' of the T. gracilentus assembly per job, all 35 pools (17 SN, 18 spatial)
#' called jointly in pooled-continuous mode, which reports read counts per
#' allele and pool (RO, AO) without assuming a ploidy.
#'
#' Steps: take each pool's reads in the region (plus 1 kb either side, so
#' reads overlapping the edges are realigned too) from the `02-bwa` BAMs,
#' via their indexes (`01-variant-calling/06-bam-index`); remove duplicates
#' in that slice (Picard MarkDuplicates, as `03-mpileup` does for whole
#' BAMs; done per slice so no second set of BAMs is stored, owner
#' 2026-12-02; a pair whose mate lies outside the slice is treated as
#' unpaired, which affects few reads since most were merged by BBMerge);
#' call with freebayes; split
#' multiallelic records and complex variants into separate SNPs and indels
#' (`bcftools norm -a -m -any`), left-aligned against the reference; keep
#' indels only. Homopolymer context and all filters are applied later,
#' locally.
#'
#' Arguments: chunk name, contig, start, end (1-based, inclusive; from
#' `freebayes_regions.txt`, written by `_R/make-job-lists.R`); optional:
#' the pool list (transferred with the job; default `indel-pools.txt`) and
#' the output folder under `/staging/l/lnell/dna/` (default `freebayes`;
#' the 21-pool set uses `trajectory-pools.txt` and `freebayes-n21`).
#'
#' Output: `/staging/l/lnell/dna/<folder>/indels_<chunk>.vcf.gz` (+ .csi).
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate indel-env

export THREADS=$(count_threads)

# Edit these for your system:
export PARENT_DIR_IN="/staging/l/lnell/dna/bwa"
export POOL_FILE=${5:-indel-pools.txt}
export PARENT_DIR_OUT="/staging/l/lnell/dna/${6:-freebayes}"
export GENOME_FULL_PATH="/staging/l/lnell/Tgraci_assembly.fasta.gz"


export CHUNK=$1
export CONTIG=$2
export START=$3
export END=$4
#' freebayes takes 0-based, end-exclusive regions (BED-like); samtools
#' takes 1-based, inclusive ones.
export REGION=${CONTIG}:$((START - 1))-${END}
export PAD_REGION=${CONTIG}:$(( START > 1000 ? START - 1000 : 1 ))-$((END + 1000))
export OUT_VCF=indels_${CHUNK}.vcf.gz

POOLS=($(cat ${POOL_FILE}))
echo "Pools: ${#POOLS[@]} (${POOL_FILE}); output: ${PARENT_DIR_OUT}"
BAMS=()
for p in ${POOLS[@]}; do
    BAMS+=(${PARENT_DIR_IN}/${p}_bwa.bam ${PARENT_DIR_IN}/${p}_bwa.bam.bai)
done
require_files ${GENOME_FULL_PATH} ${BAMS[@]}
mkdir -p ${PARENT_DIR_OUT}

export GENOME=$(basename ${GENOME_FULL_PATH%.gz})
stage_genome ${GENOME_FULL_PATH} upper
samtools faidx ${GENOME}
check_exit_status "faidx" $?

#' Region reads per pool (via the index, so only the region is read),
#' then duplicates removed in the slice.
mkdir slices bams
for p in ${POOLS[@]}; do
    samtools view -b -o slices/${p}.bam ${PARENT_DIR_IN}/${p}_bwa.bam ${PAD_REGION}
    check_exit_status "samtools view ${p}" $?
done
conda activate gatk-env
for p in ${POOLS[@]}; do
    gatk MarkDuplicates \
        REMOVE_DUPLICATES=true \
        I=slices/${p}.bam \
        O=bams/${p}.bam \
        M=slices/${p}_markdup.txt \
        VALIDATION_STRINGENCY=SILENT \
        VERBOSITY=ERROR \
        QUIET=true
    check_exit_status "MarkDuplicates ${p}" $?
    #' Share of the slice's reads removed as duplicates (for the log):
    awk -v p=${p} 'f && NF {print "Duplicates removed, " p ": " $9; exit} /^LIBRARY/ {f = 1}' \
        slices/${p}_markdup.txt
done
conda deactivate
for p in ${POOLS[@]}; do
    samtools index bams/${p}.bam
    check_exit_status "samtools index ${p}" $?
done
rm -r slices

#' freebayes settings: pooled-continuous (allele counts, no ploidy); an
#' allele is considered if >= 2 reads support it in some pool and it makes
#' up >= 1% of that pool's reads; mapping quality >= 20 and base quality
#' >= 25 as for the SNPs; at most 4 alleles per site; positions with more
#' than 30,000 reads over all pools (~5x the summed median depth) are
#' skipped as likely repeats.
freebayes -f ${GENOME} -r ${REGION} \
    --pooled-continuous \
    --min-alternate-count 2 \
    --min-alternate-fraction 0.01 \
    --min-mapping-quality 20 \
    --min-base-quality 25 \
    --use-best-n-alleles 4 \
    --skip-coverage 30000 \
    bams/*.bam \
    > raw.vcf
check_exit_status "freebayes" $?

#' Records whose number of tab-separated fields differs from the header's
#' (CONTIG39_003 failed in `bcftools norm` on a record with 8 fields
#' instead of 35, 2026-12-04): count and first 5, for the log.
awk -F'\t' '/^#CHROM/ { n = NF; next } /^#/ { next }
    NF != n { bad++; if (bad <= 5) print "  " $1 ":" $2 " has " NF " fields (header " n ")" }
    END { print "Records with the wrong number of fields: " bad + 0 }' raw.vcf

bcftools norm -f ${GENOME} -a -m -any raw.vcf 2> norm.err \
    | bcftools view -v indels -Oz -o ${OUT_VCF}
#' On failure, keep raw.vcf and norm.err on staging (`failed/`) so the
#' records bcftools rejects can be inspected (owner, 2026-12-04).
NORM_STATUS=("${PIPESTATUS[@]}")
if [ "${NORM_STATUS[0]}" != "0" ] || [ "${NORM_STATUS[1]}" != "0" ]; then
    echo "bcftools norm/view exit statuses: ${NORM_STATUS[*]}" 1>&2
    mkdir -p ${PARENT_DIR_OUT}/failed
    gzip -c raw.vcf > ${PARENT_DIR_OUT}/failed/raw_${CHUNK}.vcf.gz
    cp norm.err ${PARENT_DIR_OUT}/failed/norm_${CHUNK}.err
    echo "Kept ${PARENT_DIR_OUT}/failed/raw_${CHUNK}.vcf.gz and norm_${CHUNK}.err" 1>&2
fi
check_exit_status "bcftools norm/view" $(( NORM_STATUS[0] + NORM_STATUS[1] ))
bcftools index ${OUT_VCF}
check_exit_status "bcftools index" $?

echo "Records in raw VCF: $(grep -vc '^#' raw.vcf)"
echo "Indel records after splitting: $(bcftools view -H ${OUT_VCF} | wc -l)"

mv ${OUT_VCF} ${OUT_VCF}.csi ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm -r bams raw.vcf norm.err ${GENOME} ${GENOME}.fai

safe_exit 0
