#!/usr/bin/env bash
#
# Reads per gene from a k-mer table (`_R/chironomid-expr.R` writes it).
# A read is looked up at every 12th position; it counts for a gene if >= 2
# of its 25-mers match that gene and none matches another. Last lines:
# #total, #ambiguous.
#
# usage: chironomid-expr-count.sh <kmers.tsv> <reads.fastq.gz> <out.tsv>
#
set -euo pipefail
gzip -dc "$2" | perl -e '
    open F, $ARGV[0]; while (<F>) { chomp; ($k, $g) = split /\t/; $h{$k} = $g } close F;
    while (<STDIN>) {
        $s = <STDIN>; <STDIN>; <STDIN>; $n++; chomp $s;
        $L = length($s) - 25; $g = undef; $c = 0; $amb = 0;
        for ($i = 0; $i <= $L; $i += 12) {
            $x = $h{substr($s, $i, 25)};
            if (defined $x) {
                if (!defined $g) { $g = $x; $c = 1 }
                elsif ($x eq $g) { $c++ } else { $amb = 1; last }
            }
        }
        if ($amb) { $a++ } elsif ($c >= 2) { $r{$g}++ }
    }
    print "$_\t$r{$_}\n" for sort keys %r;
    print "#total\t$n\n#ambiguous\t", $a + 0, "\n"' "$1" > "$3.tmp"
mv "$3.tmp" "$3"
