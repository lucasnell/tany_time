#!/bin/bash

#'
#' Indel calls from pooled reads with freebayes (structural-variant option
#' 2; design `_R/indel-design.md`, owner's choices 2026-12-02): one region
#' of the T. gracilentus assembly per job, all 35 pools (17 SN, 18 spatial)
#' called jointly in pooled-continuous mode, which reports read counts per
#' allele and pool (RO, AO) without assuming a ploidy.
#'
#' Steps: take each pool's reads in the region (plus 1 kb either side, so
#' reads overlapping the edges are realigned too) from the duplicate-free
#' BAMs (`01-variant-calling/06-nodups`); call with freebayes; split
#' multiallelic records and complex variants into separate SNPs and indels
#' (`bcftools norm -a -m -any`), left-aligned against the reference; keep
#' indels only. Homopolymer context and all filters are applied later,
#' locally.
#'
#' Arguments: chunk name, contig, start, end (1-based, inclusive; from
#' `freebayes_regions.txt`, written by `_R/make-job-lists.R`).
#'
#' Output: `/staging/l/lnell/dna/freebayes/indels_<chunk>.vcf.gz` (+ .csi).
#'


. /app/.bashrc
. bin/helpers.sh || exit 1
conda activate indel-env

export THREADS=$(count_threads)

# Edit these for your system:
export PARENT_DIR_IN="/staging/l/lnell/dna/nodups"
export PARENT_DIR_OUT="/staging/l/lnell/dna/freebayes"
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

POOLS=($(cat indel-pools.txt))
BAMS=()
for p in ${POOLS[@]}; do BAMS+=(${PARENT_DIR_IN}/${p}_nodups.bam); done
require_files ${GENOME_FULL_PATH} ${BAMS[@]}
mkdir -p ${PARENT_DIR_OUT}

export GENOME=$(basename ${GENOME_FULL_PATH%.gz})
stage_genome ${GENOME_FULL_PATH} upper
samtools faidx ${GENOME}
check_exit_status "faidx" $?

#' Region reads per pool (via the index, so only the region is read).
mkdir bams
for p in ${POOLS[@]}; do
    samtools view -b -o bams/${p}.bam ${PARENT_DIR_IN}/${p}_nodups.bam ${PAD_REGION}
    check_exit_status "samtools view ${p}" $?
    samtools index bams/${p}.bam
    check_exit_status "samtools index ${p}" $?
done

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

bcftools norm -f ${GENOME} -a -m -any raw.vcf 2> norm.err \
    | bcftools view -v indels -Oz -o ${OUT_VCF}
check_exit_status "bcftools norm/view" $?
bcftools index ${OUT_VCF}
check_exit_status "bcftools index" $?

echo "Records in raw VCF: $(grep -vc '^#' raw.vcf)"
echo "Indel records after splitting: $(bcftools view -H ${OUT_VCF} | wc -l)"

mv ${OUT_VCF} ${OUT_VCF}.csi ${PARENT_DIR_OUT}/
check_exit_status "move output to staging" $?

rm -r bams raw.vcf norm.err ${GENOME} ${GENOME}.fai

safe_exit 0
