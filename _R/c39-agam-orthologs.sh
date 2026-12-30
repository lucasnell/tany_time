#!/usr/bin/env bash
#
# Which A. gambiae genes match the CONTIG39 ~3.62 Mb gene cluster best, and
# is AGAP002835 the ortholog of any (owner's question, 2026-12-30)?
#   1. BLASTP of the 13 cluster proteins vs. the A. gambiae proteome (UniProt
#      UP000007062, downloaded 2026-12-30, git-ignored), top 3 each
#   2. The reverse, for the two best-matching A. gambiae proteins
#   3. Their A. stephensi counterparts, the link to:
#   4. OrthoFinder groups (N0; 14 fly species with A. stephensi, not
#      A. gambiae) that hold a cluster gene
# Writes `_data/c39-agam-orthologs.txt`. Run from the repo root.
#
set -euo pipefail
B=/usr/local/ncbi/blast/bin/blastp
TG=~/_data/_tany-time/blast/Tgraci_proteins.faa
OF=~/_data/midgenomes/ortho-analyses/chir_orthofinder.tar.gz
N0=chir_orthofinder/orthofinder-output/Phylogenetic_Hierarchical_Orthogroups/N0.tsv
O=_data/c39-agam-orthologs.txt
W=$(mktemp -d)
gzip -dc _data/uniprot/Agambi_UP000007062.fasta.gz > "${W}/ag.fa"
gzip -dc ~/_data/midgenomes/proteins/Asteph_proteins.faa.gz > "${W}/as.fa"
awk '/^>/{p=($0 ~ /anno1\.g71(4[0-9]|5[0-2])\.t1/)} p' "${TG}" > "${W}/tg.fa"
awk '/^>/{p=($0 ~ /\|(Q7QCW6|Q7QCC6)\|/)} p' "${W}/ag.fa" > "${W}/two.fa"
bl() {  # query, subject, hits to keep
    ${B} -query "$1" -subject "$2" -evalue 1e-5 -max_hsps 1 \
        -outfmt "6 qseqid sseqid pident length evalue bitscore" \
        | sort -t$'\t' -k1,1 -k6,6nr | awk -F'\t' -v n="$3" '++c[$1] <= n'
}
bl "${W}/tg.fa" "${W}/ag.fa" 3 > "${W}/1" &
bl "${W}/two.fa" "${TG}" 3 > "${W}/2" &
bl "${W}/two.fa" "${W}/as.fa" 1 > "${W}/3" &
wait
{
    echo "CONTIG39 ~3.62 Mb cluster vs. A. gambiae (_R/c39-agam-orthologs.sh)"
    echo "Q7QCW6 = AGAP002835, Q7QCC6 = AGAP002559, Q7QG15 = AGAP003734, Q7QG16 = AGAP003733,"
    echo "Q7Q2S2 = AGAP004785, Q7Q2Q5 = AGAP004762, F5HL52 = AGAP013350, A0A453Z126 = AGAP029763."
    echo "Transcripts g7140-g7152 = genes g_7008-g_7020 (g7142-g7144 = g_7010-g_7012)."
    echo "Columns: query, subject, % identity, length, e-value, bits"
    printf '\n1. T. gracilentus vs. A. gambiae, top 3\n'; cat "${W}/1"
    printf '\n2. A. gambiae vs. T. gracilentus, top 3\n'; cat "${W}/2"
    printf '\n3. A. gambiae vs. A. stephensi, best\n'; cat "${W}/3"
    printf '\n4. OrthoFinder groups with a cluster gene: genes per species\n'
    tar -xOzf "${OF}" "${N0}" | tr -d '\r' | awk -F'\t' '
        NR == 1 { for (i = 4; i <= NF; i++) h[i] = $i; next }
        $NF ~ /CONTIG39-_anno1\.g71(4[0-9]|5[0-2])(,|$)/ || $5 ~ /034913/ {
            print $1 " (" $2 "): " $NF
            s = "   "
            for (i = 4; i < NF; i++) if ($i != "") { n = split($i, a, ", "); s = s " " h[i] ":" n }
            print s; if ($5 != "") print "    A. stephensi: " $5 }'
} > "${O}"
