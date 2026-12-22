#!/usr/bin/env bash
#
# Collect read pairs from the Dhc1 SNP region in each SN pool's trimmed
# reads, for `_R/dhc1-insertion.R` (owner's request, 2026-12-19: is the
# SNP linked to an insertion, sequence absent from the reference that
# mapping can't see?).
#
# A pair is kept when either mate contains any 31-mer (either strand) of
#   CONTIG39:4,265,900-4,269,100 (the SNP +/- ~1.6 kb) or
#   CONTIG39:4,272,500-4,273,700 (the +5.6 kb SNP cluster),
# skipping 31-mers with a 6-bp homopolymer or an N. Mates are read in
# step (fastp keeps R1 and R2 in the same order), so the partner of a
# matching read comes with it even when it carries no reference 31-mer.
#
# Writes <data dir>/dhc1-reads/<pool>.tsv.gz: name1, seq1, name2, seq2.
# Another locus (`_R/locus-settings.R`): set LOCUS (output folder
# <data dir>/<LOCUS>-reads) and WINS, its read windows as
# "start-end,start-end" on CONTIG (default CONTIG39), e.g.
#   LOCUS=c39_362 WINS=3620800-3623800 bash _R/dhc1-insertion-reads.sh
# POOLS sets the pool list (default `_bash/samples/time-pools.txt`; for
# the 21-pool set's other 4 pools, `_bash/samples/n21-extra-pools.txt`).
# Run from the repo root: bash _R/dhc1-insertion-reads.sh
# Matching: each mate's 31-mers at every 10th position are looked up in
# a Perl hash of the reference 31-mers (a regex of 8,354 alternatives
# was far too slow). A read overlapping the windows by >= 40 bp always
# has one such 31-mer, and the analysis needs >= 40 bp anyway. An output
# with no lines is redone.
# Each pool streams ~4-10 GB of gzipped reads twice; 5 pools at a time (~8 min each).

set -euo pipefail

if [ -d /Volumes/lan_images4/tany_time ]; then
    D=/Volumes/lan_images4/tany_time
    TRIM=/Volumes/lan_images4/ill/dna/trimmed
else
    D=/Volumes/LAN_4TB_SSD/tany_time
    TRIM=/Volumes/LAN_4TB_SSD/sequencing/ill/dna/trimmed
fi
LOCUS=${LOCUS:-dhc1}; CONTIG=${CONTIG:-CONTIG39}
WINS=${WINS:-4265900-4269100,4272500-4273700}
OUT=${D}/${LOCUS}-reads
mkdir -p "${OUT}"
PAT=${OUT}/kmers.txt

# 31-mers of the two windows, both strands.
Rscript -e '
suppressMessages(library(Biostrings))
a <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(a) <- sub("[[:space:]].*", "", names(a))
s <- a[[commandArgs(TRUE)[2]]]
w <- lapply(strsplit(strsplit(commandArgs(TRUE)[3], ",")[[1]], "-"), as.integer)
k <- 31L
km <- unlist(lapply(w, function(x) {
    r <- as.character(subseq(s, x[1], x[2]))
    sapply(seq_len(nchar(r) - k + 1), function(i) substr(r, i, i + k - 1))
}))
km <- km[!grepl("N", km) & !grepl("(A{6}|C{6}|G{6}|T{6})", km)]
km <- unique(c(km, as.character(reverseComplement(DNAStringSet(km)))))
writeLines(km, commandArgs(TRUE)[1])
cat(length(km), "patterns\n")
' "${PAT}" "${CONTIG}" "${WINS}"

scan() {
    pool=$1
    tar=${TRIM}/trimmed_${pool}.tar
    if [ -s "${OUT}/${pool}.tsv.gz" ] && \
        [ "$(gzip -dc "${OUT}/${pool}.tsv.gz" | head -1 | wc -l)" -eq 1 ]; then
        echo "${pool}: exists"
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
        | gzip > "${OUT}/${pool}.tsv.gz.tmp"
    mv "${OUT}/${pool}.tsv.gz.tmp" "${OUT}/${pool}.tsv.gz"
    echo "${pool}: $(gzip -dc "${OUT}/${pool}.tsv.gz" | wc -l) pairs"
}
export -f scan
export OUT TRIM PAT

xargs -P 5 -I{} bash -c 'scan {}' < ${POOLS:-_bash/samples/time-pools.txt}
