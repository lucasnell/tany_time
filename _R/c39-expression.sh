#!/usr/bin/env bash
#
# Reads per gene in the adult (TanyAdult_S1) and juvenile (TanyJuven_S2)
# RNA-seq, for the CRAL-TRIO genes related to CG3823 and random control
# genes (owner, 2026-12-30). `_R/c39-expression.R` runs this; it writes the
# k-mer table first.
#
# usage: c39-expression.sh <kmers.tsv> <sample> <out.tsv>
#   kmers.tsv: 31-mer (either strand), gene; each 31-mer belongs to one gene
# Counts R1 reads of the fastp-trimmed data: a read is looked up at its
# positions 0, 15, 30, ...; it counts for a gene if >= 2 of its 31-mers
# match that gene and none matches another. Last lines: #total, #ambiguous.
#
set -euo pipefail
KM=$1; S=$2; OUT=$3
for R in /Volumes/LAN_4TB_SSD/sequencing/ill/rna/trimmed /Volumes/lan_images4/ill/rna/trimmed; do
    [ -f "${R}/trimmed_${S}.tar" ] && break
done
tar -xOf "${R}/trimmed_${S}.tar" "trimmed_${S}_L002_R1_001.fastq.gz" | gzip -dc \
    | perl -e '
        open F, $ARGV[0]; while (<F>) { chomp; ($k, $g) = split /\t/; $h{$k} = $g } close F;
        while (<STDIN>) {
            $s = <STDIN>; <STDIN>; <STDIN>; $n++;
            $L = length($s) - 32; $g = undef; $c = 0; $amb = 0;
            for ($i = 0; $i <= $L; $i += 15) {
                $x = $h{substr($s, $i, 31)};
                if (defined $x) {
                    if (!defined $g) { $g = $x; $c = 1 }
                    elsif ($x eq $g) { $c++ } else { $amb = 1; last }
                }
            }
            if ($amb) { $a++ } elsif ($c >= 2) { $r{$g}++ }
        }
        print "$_\t$r{$_}\n" for sort keys %r;
        print "#total\t$n\n#ambiguous\t", $a + 0, "\n"' "${KM}" > "${OUT}.tmp"
mv "${OUT}.tmp" "${OUT}"
