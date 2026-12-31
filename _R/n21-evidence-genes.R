#'
#' For the regions of `_R/n21-evidence-regions.R` (owner, 2026-12-31):
#' repeat screen of every lead, consequence of every variant, and genes.
#'   - Repeats: rule of `_R/n21-repeat-screen.R` (201 bp around the lead;
#'     repeated = another place covering it, >= 100 bp at >= 90%).
#'   - Consequence: from the gene annotation; SNPs in coding sequence are
#'     translated. Indels in coding sequence: frameshift or in-frame.
#'   - Genes: those overlapping the region, else the nearest within 10 kb.
#'     Fly: best BLASTP hit (`_data/sexsel-orthologs.csv`). Anopheles
#'     gambiae: best BLASTP hit (e <= 1e-10) in UniProt proteome
#'     UP000007062; rbh = also the best hit in return.
#' Writes `_data/n21-evidence-{repeats,consequences,genes}.csv`.
#'
library(Biostrings)
library(tidyverse)
bin <- "/usr/local/ncbi/blast/bin"
v <- read_csv("_data/n21-evidence-variants.csv", show_col_types = FALSE)
L <- read_csv("_data/n21-evidence-leads.csv", show_col_types = FALSE)
tmp <- tempfile("ev"); dir.create(tmp)

# ---- Repeats ----
asm <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(asm) <- str_remove(names(asm), "\\s.*$")
len <- setNames(width(asm), names(asm))
loci <- L |> distinct(contig, pos) |>
    mutate(id = paste0("q", row_number()), a = pmax(1, pos - 100),
           b = pmin(len[contig], pos + 100), qpos = pos - a + 1)
q <- DNAStringSet(pmap_chr(select(loci, contig, a, b), \(contig, a, b)
    as.character(subseq(asm[[contig]], a, b))))
names(q) <- loci$id
writeXStringSet(q, file.path(tmp, "q.fa")); writeXStringSet(asm, file.path(tmp, "g.fa"))
invisible(system2(file.path(bin, "makeblastdb"), c("-in", file.path(tmp, "g.fa"),
    "-dbtype", "nucl", "-out", file.path(tmp, "g")), stdout = FALSE))
h <- read_tsv(I(system2(file.path(bin, "blastn"), c("-task", "blastn", "-word_size", "11",
    "-dust", "no", "-evalue", "1e-5", "-perc_identity", "90", "-max_target_seqs", "5000",
    "-num_threads", "3", "-query", file.path(tmp, "q.fa"), "-db", file.path(tmp, "g"),
    "-outfmt", shQuote("6 qseqid sseqid pident length qstart qend sstart send")),
    stdout = TRUE)), col_types = "ccdiiiii", col_names = c("id", "sseqid", "pident",
    "length", "qstart", "qend", "s1", "s2")) |>
    inner_join(loci, by = "id") |>
    mutate(own = sseqid == contig & pmin(s1, s2) <= pos & pmax(s1, s2) >= pos,
           copy = !own & length >= 100 & pident >= 90 & qstart <= qpos & qend >= qpos)
stopifnot(all(loci$id %in% h$id[h$own]))
rep <- h |> summarize(copies = sum(copy), .by = c(contig, pos))
old <- read_csv("_data/n21-repeat-screen.csv", show_col_types = FALSE) |>
    distinct(contig, pos, old = copies) |> inner_join(rep, by = c("contig", "pos"))
stopifnot(nrow(old) > 20, all((old$old > 0) == (old$copies > 0)))
write_csv(rep, "_data/n21-evidence-repeats.csv")

# ---- Consequences ----
gf <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz", comment = "#",
    col_names = c("contig", "src", "type", "a", "b", "sc", "strand", "ph", "att"),
    col_types = "ccciicccc")
tx <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#", col_names = names(gf),
    col_types = "ccciicccc") |> filter(type == "transcript") |>
    transmute(contig, a, b, strand, tx = str_match(att, "ID=([^;]+)")[, 2],
              gene = str_match(att, "geneID=([^;]+)")[, 2])
cd <- gf |> filter(type == "CDS") |>
    mutate(tx = str_match(att, "Parent=([^;]+)")[, 2]) |> arrange(tx, a)
stopifnot(mean(tx$tx %in% cd$tx) > 0.95)
cds <- readDNAStringSet("~/_data/midgenomes/cds/Tgraci_cds.fasta.gz")
cds <- setNames(toupper(as.character(cds)), str_remove(names(cds), "\\s.*$"))
det <- map(1:3, \(k) data.table::fread(cmd = sprintf(
    "tar -xOzf '%s' baypass-inputs_mp075n21/tany.snpdet.sub%d",
    {source("_R/data-dir.R"); tany_dir("baypass-inputs", "baypass-inputs_mp075n21_3.tar.gz")}, k),
    header = FALSE, col.names = c("contig", "pos", "ref", "alt"))) |> list_rbind() |>
    as_tibble()
cons1 <- function(ctg, p, type, len) {
    t <- filter(tx, contig == ctg, a <= p, b >= p)
    if (nrow(t) == 0) return(tibble(gene = NA, cons = "intergenic", aa = NA))
    map(seq_len(nrow(t)), \(i) {
        e <- filter(cd, tx == t$tx[i])
        k <- which(e$a <= p & e$b >= p)
        if (length(k) == 0) return(tibble(gene = t$gene[i], cons = "intron or UTR", aa = NA))
        if (type != "SNP") return(tibble(gene = t$gene[i], aa = NA,
            cons = if (len %% 3 == 0) "coding, in-frame indel" else "coding, frameshift"))
        w <- e$b - e$a + 1
        ix <- if (t$strand[i] == "+") sum(w[seq_len(k - 1)]) + p - e$a[k] + 1 else
            sum(w[-seq_len(k)]) + e$b[k] - p + 1
        s <- cds[[t$tx[i]]]
        al <- unlist(det[det$contig == ctg & det$pos == p, c("ref", "alt")])
        if (t$strand[i] == "-") al <- chartr("ACGT", "TGCA", al)
        #' CDS length and base must match, or the coordinates are off.
        if (nchar(s) != sum(w) || !substr(s, ix, ix) %in% al)
            return(tibble(gene = t$gene[i], cons = "coding, unresolved", aa = NA))
        st <- 3 * ((ix - 1) %/% 3) + 1
        aa <- map_chr(al, \(z) { cc <- substr(s, st, st + 2)
            substr(cc, ix - st + 1, ix - st + 1) <- z; GENETIC_CODE[[cc]] })
        tibble(gene = t$gene[i], cons = if (aa[1] == aa[2]) "synonymous" else "amino-acid change",
               aa = paste0(aa[1], "/", aa[2], " at ", (st + 2) / 3))
    }) |> list_rbind() |> distinct()
}
con <- v |> distinct(contig, pos, type, len) |>
    mutate(x = pmap(list(contig, pos, type, len), cons1)) |> unnest(x)
write_csv(con, "_data/n21-evidence-consequences.csv")
print(count(con, cons))

# ---- Genes ----
g <- L |> select(region, contig, from, to) |>
    mutate(x = pmap(list(contig, from, to), \(ctg, lo, hi) tx |>
        filter(contig == ctg) |> mutate(dist = pmax(0L, a - hi, lo - b)) |>
        filter(dist <= 10000) |> filter(dist == min(dist)) |>
        summarize(dist = min(dist), .by = gene))) |> unnest(x)
fly <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE)
fa <- readAAStringSet("~/_data/_tany-time/blast/Tgraci_proteins.faa")
ids <- str_remove(names(fa), "\\s.*$")
#' Longest protein per gene
lg <- tibble(tx = ids, w = width(fa)) |> left_join(select(tx, tx, gene), by = "tx") |>
    filter(gene %in% g$gene) |> slice_max(w, n = 1, by = gene, with_ties = FALSE)
stopifnot(all(g$gene %in% lg$gene))
writeXStringSet(setNames(fa[match(lg$tx, ids)], lg$gene), file.path(tmp, "p.fa"))
ag <- readAAStringSet("_data/uniprot/Agambi_UP000007062.fasta.gz")
names(ag) <- str_match(names(ag), "\\|([^|]+)\\|")[, 2]
writeXStringSet(ag, file.path(tmp, "ag.fa"))
db <- \(x) invisible(system2(file.path(bin, "makeblastdb"), c("-in", x, "-dbtype", "prot"),
                             stdout = FALSE))
writeXStringSet(setNames(fa, ids), file.path(tmp, "tg.fa"))
db(file.path(tmp, "ag.fa")); db(file.path(tmp, "tg.fa"))
bl <- \(q, s) read_tsv(I(system2(file.path(bin, "blastp"), c("-query", q, "-db", s,
    "-evalue", "1e-10", "-max_hsps", "1", "-max_target_seqs", "50", "-num_threads", "3",
    "-outfmt", shQuote("6 qseqid sseqid pident evalue bitscore")), stdout = TRUE)),
    col_names = c("q", "s", "ag_pident", "ag_e", "bits"), col_types = "ccddd") |>
    slice_max(bits, n = 1, by = q, with_ties = FALSE)
f1 <- bl(file.path(tmp, "p.fa"), file.path(tmp, "ag.fa"))
writeXStringSet(ag[unique(f1$s)], file.path(tmp, "back.fa"))
b1 <- bl(file.path(tmp, "back.fa"), file.path(tmp, "tg.fa")) |>
    transmute(s = q, back = tx$gene[match(s, tx$tx)])
bk <- bl(file.path(tmp, "back.fa"), file.path(tmp, "tg.fa"))
b1 <- tibble(s = bk$q, back = tx$gene[match(bk$s, tx$tx)])
f1 <- f1 |> left_join(b1, by = "s") |>
    transmute(gene = q, ag_uniprot = s, ag_pident, ag_e, ag_rbh = back == q)
f1$agap <- map_chr(f1$ag_uniprot, \(a) {
    Sys.sleep(0.1)
    t <- tryCatch(readLines(sprintf("https://rest.uniprot.org/uniprotkb/%s.txt", a)),
                  error = \(e) character())
    paste(unique(na.omit(str_extract(t[str_starts(t, "DR|GN")], "AGAP\\d{6}"))), collapse = ";")
})
genes <- g |> left_join(fly |> select(gene = tg_gene, dmel_gene, uniprot, pident, evalue, rbh),
                        by = "gene") |> left_join(f1, by = "gene")
write_csv(genes, "_data/n21-evidence-genes.csv")
unlink(tmp, recursive = TRUE)
