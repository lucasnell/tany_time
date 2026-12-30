#!/usr/bin/env bash
#
# How close are the CONTIG39 ~3.62 Mb genes to fly CG3823 (UniProt Q9W408)
# and Anopheles gambiae AGAP002835 (Q7QCW6)? BLASTP, best HSP, e <= 1e-5
# (owner's question, 2026-12-30). Sequences: `_data/uniprot/` (downloaded
# 2026-12-30). Writes `_data/c39-cg3823-blast.txt`. Run from the repo root.
#
set -euo pipefail
B=/usr/local/ncbi/blast/bin/blastp
P=~/_data/_tany-time/blast/Tgraci_proteins.faa
O=_data/c39-cg3823-blast.txt
F="6 sseqid pident length evalue bitscore"
{
    echo "BLASTP of CG3823 and AGAP002835 (\`_R/c39-cg3823-blast.sh\`): subject, % identity, length, e-value, bits"
    for q in Q9W408:CG3823 Q7QCW6:AGAP002835; do
        printf '\n%s vs. T. gracilentus proteins\n' "${q#*:}"
        ${B} -query "_data/uniprot/${q%:*}.fasta" -subject "${P}" -evalue 1e-5 \
            -max_hsps 1 -outfmt "${F}" | sort -k5,5nr
    done
    printf '\nAGAP002835 vs. D. melanogaster proteins (top 3)\n'
    ${B} -query _data/uniprot/Q7QCW6.fasta -db ~/blastdb/Dmel_UniProt -evalue 1e-5 \
        -max_hsps 1 -outfmt "6 stitle pident length evalue bitscore" \
        | sort -t$'\t' -k5,5nr | head -3
} > "${O}"
