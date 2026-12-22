#!/usr/bin/env bash
#
# Collect RNA-seq read pairs from the gene-free stretch around the
# CONTIG45 ~3.163-3.164 Mb SNPs (top 21-pool `logN_snks` regions with no
# gene within 10 kb; owner's question, 2026-12-22: unannotated gene or
# regulatory element?), for `_R/c45-gap.R`.
#
# Window: CONTIG45:3,139,000-3,197,000, the 34.3-kb gap between genes
# g_9331 and g_9332 plus the flanking genes g_9329, g_9331, g_9332, and
# g_9333 as positive controls for expression. A pair is kept when either
# mate has a 31-mer (either strand) of the window at one of its positions
# 0, 10, 20, ... (as in `_R/dhc1-insertion-reads.sh`); 31-mers with a
# 6-bp homopolymer or an N are skipped.
#
# Samples: the RNA-seq of the 2019 assembly work, TanyAdult_S1 (adults)
# and TanyJuven_S2 (larvae), fastp-trimmed.
#
# Writes <data dir>/c45-gap-rna/<sample>.tsv.gz: name1, seq1, name2, seq2.
# Run from the repo root: bash _R/c45-gap-rna-reads.sh

set -euo pipefail

if [ -d /Volumes/lan_images4/tany_time ]; then
    D=/Volumes/lan_images4/tany_time
    RNA=/Volumes/lan_images4/ill/rna/trimmed
else
    D=/Volumes/LAN_4TB_SSD/tany_time
    RNA=/Volumes/LAN_4TB_SSD/sequencing/ill/rna/trimmed
fi
OUT=${D}/c45-gap-rna
mkdir -p "${OUT}"
PAT=${OUT}/kmers.txt

Rscript -e '
suppressMessages(library(Biostrings))
a <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(a) <- sub("[[:space:]].*", "", names(a))
r <- as.character(subseq(a[["CONTIG45"]], 3139000L, 3197000L))
k <- 31L
km <- substring(r, 1:(nchar(r) - k + 1), k:nchar(r))
km <- km[!grepl("N", km) & !grepl("(A{6}|C{6}|G{6}|T{6})", km)]
km <- unique(c(km, as.character(reverseComplement(DNAStringSet(km)))))
writeLines(km, commandArgs(TRUE)[1])
cat(length(km), "patterns\n")
' "${PAT}"

scan() {
    s=$1
    tar=${RNA}/trimmed_${s}.tar
    if [ -s "${OUT}/${s}.tsv.gz" ] && \
        [ "$(gzip -dc "${OUT}/${s}.tsv.gz" | head -1 | wc -l)" -eq 1 ]; then
        echo "${s}: exists"
        return 0
    fi
    r1=$(tar -tf "${tar}" | grep '_R1_.*fastq.gz$')
    r2=$(tar -tf "${tar}" | grep '_R2_.*fastq.gz$')
    paste <(tar -xOf "${tar}" "${r1}" | gzip -dc | paste - - - - | cut -f 1,2) \
          <(tar -xOf "${tar}" "${r2}" | gzip -dc | paste - - - - | cut -f 1,2) \
        | perl -ne 'BEGIN { open F, $ENV{PAT}; while (<F>) { chomp; $h{$_} = 1 } }
            @f = split /\t/; $ok = 0;
            for $s ($f[1], $f[3]) {
                for ($i = 0; $i + 31 <= length($s); $i += 10) {
                    if (exists $h{substr($s, $i, 31)}) { $ok = 1; last }
                }
                last if $ok;
            }
            print if $ok;' \
        | gzip > "${OUT}/${s}.tsv.gz.tmp"
    mv "${OUT}/${s}.tsv.gz.tmp" "${OUT}/${s}.tsv.gz"
    echo "${s}: $(gzip -dc "${OUT}/${s}.tsv.gz" | wc -l) pairs"
}
export -f scan
export OUT RNA PAT

printf "%s\n" TanyAdult_S1 TanyJuven_S2 | xargs -P 2 -I{} bash -c 'scan {}'
