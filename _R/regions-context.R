#'
#' Genomic context of the 8 unflagged regions beyond the POD null (owner,
#' 2026-12-01; exploratory, chosen after the results; companion to
#' `_R/regions-raw-reads.R`). Checks used for CONTIG18
#' (`_R/contig18-haplotype.R`, `_R/contig18-indel.R`, `_R/contig18-ont.R`),
#' plus gene function:
#'
#'   1. Gene features within 10 kb (`~/_data/midgenomes/features/
#'      Tgraci_features.gff3.gz`): each SNP in an exon, an intron, or
#'      between genes, and its distance to the nearest exon edge; annotated
#'      repeats within 1 kb (RepeatMasker).
#'   2. Paralogs and other genomes: the assembly haplotype (A) and the
#'      haplotype with every region SNP's non-assembly allele (B), 150 bp
#'      either side, BLASTed (blastn) against the T. gracilentus assembly
#'      and every other assembly in `~/_data/midgenomes/assemblies/`. A
#'      second good T. gracilentus hit means a paralog; a better hit in
#'      another species suggests contamination.
#'   3. The nanopore individual (`tany_dir("ont")`): its genotype at the
#'      region's SNPs and its heterozygous-call density within 1 kb, against
#'      the genome-wide density (a divergent haplotype shows as dense
#'      heterozygous calls).
#'   4. Function of the genes overlapping each region, or the nearest within
#'      10 kb: T. gracilentus annotation (descriptions and GO terms,
#'      `~/_data/midgenomes/go-terms/Tgraci_go-terms.tsv`), and the best
#'      BLASTP hit of each protein (`~/_data/_tany-time/blast/
#'      Tgraci_proteins.faa`) in D. melanogaster UniProt (`~/blastdb/
#'      Dmel_UniProt`; e-value < 1e-4, as in `_R/baypass-analysis.R`) with
#'      its GO biological-process terms (`org.Dm.eg.db`, `GO.db`). Eight
#'      regions are far too few for an enrichment test; terms are listed,
#'      not tested.
#'
#' Writes `_data/regions-context.txt` and `_data/regions-go.csv`.
#'

library(tidyverse)
library(seqinr)
count <- dplyr::count

source("_R/data-dir.R")

out_file <- "_data/regions-context.txt"
sink(out_file, split = TRUE)

regions <- read_csv("_data/beyond-null-regions.csv", col_types = cols()) |>
    filter(n_flags == 0) |>
    select(region, contig, from, to, flag_cov)
stopifnot(nrow(regions) == 8)
snps <- read_rds("_data/baypass-snp-depth.rds") |>
    distinct(contig, pos) |>
    inner_join(regions |> select(region, contig, from, to), by = "contig",
               relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    select(region, contig, pos)
flank <- 150L
tmp <- tempfile()
dir.create(tmp)



# =============================================================================*
# ---- 1. features ----
# =============================================================================*


feat <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz",
                 comment = "#", col_types = "ccciicccc",
                 col_names = c("contig", "source", "type", "start", "end",
                               "score", "strand", "phase", "attributes")) |>
    mutate(transcript = ifelse(type == "transcript",
                               str_match(attributes, "ID=([^;]+)")[, 2],
                               str_match(attributes, "Parent=([^;]+)")[, 2]))
tx <- feat |> filter(type == "transcript")
ex <- feat |> filter(type == "exon")
cds <- feat |> filter(type == "CDS")

cat("== 1. SNP positions relative to genes\n")
snp_feat <- snps |>
    mutate(f = map2(contig, pos, \(c, p) {
        t_in <- tx |> filter(contig == c, start <= p, end >= p)
        if (nrow(t_in) == 0) {
            near <- tx |>
                filter(contig == c) |>
                mutate(d = pmax(start - p, p - end)) |>
                slice_min(d, n = 1, with_ties = FALSE)
            return(tibble(where = "intergenic", transcript = near$transcript,
                          dist_bp = near$d, edge_bp = NA_real_))
        }
        map(seq_len(nrow(t_in)), \(i) {
            e <- ex |> filter(transcript == t_in$transcript[i])
            in_ex <- any(e$start <= p & e$end >= p)
            in_cds <- any(cds$transcript == t_in$transcript[i] &
                              cds$start <= p & cds$end >= p)
            tibble(where = ifelse(in_cds, "CDS", ifelse(in_ex, "exon (UTR)", "intron")),
                   transcript = t_in$transcript[i], dist_bp = 0,
                   edge_bp = min(abs(c(e$start, e$end) - p)))
        }) |>
            list_rbind()
    })) |>
    unnest(f)
snp_feat |> arrange(match(region, regions$region), pos) |> as.data.frame() |> print()

reps <- read_tsv("~/_data/midgenomes/repeats/Tgraci_repeats/Tgraci_repeats_locs.gff3",
                 comment = "#", col_types = "cccii-c-c",
                 col_names = c("contig", "source", "type", "start", "end",
                               "strand", "target")) |>
    mutate(motif = str_match(target, "Motif:([^\"]+)")[, 2])
cat("\nAnnotated repeats within 1 kb of each region:\n")
regions |>
    mutate(r = pmap(list(contig, from, to), \(c, lo, hi) {
        reps |>
            filter(contig == c, end >= lo - 1000, start <= hi + 1000) |>
            transmute(start, end, motif,
                      overlaps = start <= hi & end >= lo)
    })) |>
    select(region, r) |>
    unnest(r, keep_empty = TRUE) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 2. BLAST of the two haplotypes ----
# =============================================================================*


asm_dir <- "~/_data/midgenomes/assemblies"
tg <- read.fasta(file.path(asm_dir, "Tgraci_assembly.fasta.gz"), seqtype = "DNA",
                 as.string = TRUE, forceDNAtolower = FALSE)
#' Alternate alleles from the BayPass inputs (mp050, else mp075).
alleles <- map(c("mp050", "mp075"), \(tag) {
    td <- tempfile()
    untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s_3.tar.gz", tag)),
          exdir = td)
    d <- file.path(td, paste0("baypass-inputs_", tag))
    x <- map(1:3, \(k) read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                                  col_names = c("contig", "pos", "ref", "alt"),
                                  col_types = "cdcc")) |>
        list_rbind() |>
        semi_join(snps, by = c("contig", "pos")) |>
        mutate(tag = tag)
    unlink(td, recursive = TRUE)
    x
}) |>
    list_rbind() |>
    group_by(contig, pos) |>
    slice_min(tag, n = 1, with_ties = FALSE) |>
    ungroup()
stopifnot(nrow(alleles) == nrow(snps))
qs <- regions |>
    mutate(lo = from - flank, hi = to + flank,
           a = pmap_chr(list(contig, lo, hi),
                        \(c, l, h) toupper(substr(tg[[c]][[1]], l, h))),
           b = pmap_chr(list(region, contig, lo, a), \(r, c, l, s) {
               v <- strsplit(s, "")[[1]]
               al <- alleles |> semi_join(snps |> filter(region == r),
                                          by = c("contig", "pos"))
               #' poolfstat's ref/alt are allele labels, not the assembly
               #' base: B takes whichever allele isn't the assembly's.
               asm_b <- v[al$pos - l + 1]
               stopifnot(all(asm_b == al$ref | asm_b == al$alt))
               v[al$pos - l + 1] <- ifelse(asm_b == al$ref, al$alt, al$ref)
               paste(v, collapse = "")
           }))
rm(tg)
q_file <- file.path(tmp, "query.fa")
write.fasta(as.list(c(qs$a, qs$b)),
            c(paste0(qs$region, "|A"), paste0(qs$region, "|B")), q_file,
            nbchar = 80)
asms <- list.files(asm_dir, "_assembly\\.fasta\\.gz$", full.names = TRUE)
hits <- map(asms, \(f) {
    code <- str_remove(basename(f), "_assembly\\.fasta\\.gz$")
    fa <- file.path(tmp, paste0(code, ".fa"))
    system2("sh", c("-c", shQuote(paste("gzip -dc", shQuote(path.expand(f)),
                                        ">", shQuote(fa)))))
    system2("makeblastdb", c("-in", fa, "-dbtype", "nucl", "-out",
                             file.path(tmp, code)), stdout = FALSE)
    out <- system2("blastn", c("-query", q_file, "-db", file.path(tmp, code),
                               "-outfmt", shQuote("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"),
                               "-evalue", "1e-10", "-max_target_seqs", "20",
                               "-dust", "no", "-soft_masking", "false"),
                   stdout = TRUE)
    file.remove(fa)
    if (length(out) == 0) return(NULL)
    read_tsv(I(out), col_names = c("query", "subject", "pident", "length",
                                   "mismatch", "gapopen", "qstart", "qend",
                                   "sstart", "send", "evalue", "bitscore"),
             col_types = "ccdiiiiiiidd") |>
        mutate(assembly = code, .before = 1)
}) |>
    list_rbind() |>
    separate(query, c("region", "hap"), sep = "\\|")

cat("\n\n== 2. BLAST (e <= 1e-10) of A (assembly) and B (all non-assembly alleles),",
    flank, "bp either side\n")
qlen <- nchar(qs$a)
names(qlen) <- qs$region
self <- hits |>
    left_join(regions |> select(region, contig, from), by = "region") |>
    mutate(is_self = assembly == "Tgraci" & subject == contig &
               abs(pmin(sstart, send) - (from - flank)) < 50)
cat("T. gracilentus hits other than the region itself (paralogs), best 3:\n")
self |>
    filter(assembly == "Tgraci", !is_self) |>
    group_by(region, hap) |>
    slice_max(bitscore, n = 3, with_ties = FALSE) |>
    ungroup() |>
    select(region, hap, subject, pident, length, sstart, evalue) |>
    as.data.frame() |>
    print()
cat("Best hit in each other assembly with >= 100 bp aligned:\n")
self |>
    filter(assembly != "Tgraci", length >= 100) |>
    group_by(region, hap, assembly) |>
    slice_max(bitscore, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(region, hap, assembly, pident, length, evalue) |>
    arrange(region, hap, desc(pident)) |>
    as.data.frame() |>
    print()
cat("Self hit: identity and aligned length (query length", unique(qlen), "bp):\n")
self |>
    filter(is_self) |>
    group_by(region, hap) |>
    slice_max(bitscore, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(region, hap, pident, length, mismatch, gapopen) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 3. nanopore individual ----
# =============================================================================*


vcf <- read_tsv(tany_dir("ont", "ont_variants_dorado-0.9.6_sup.vcf.gz"),
                comment = "#", col_types = "cicccdcccc",
                col_names = c("contig", "pos", "id", "ref", "alt", "qual",
                              "filter", "info", "format", "sample")) |>
    mutate(gt = str_extract(sample, "^[^:]+"),
           indel = str_detect(info, "INDEL"))
het <- vcf |> filter(gt == "0/1", qual >= 30, !indel)
genome_len <- 91518485
bg <- nrow(het) / genome_len * 1000
cat("\n\n== 3. Nanopore individual: genotype at region SNPs, and heterozygous",
    "SNP calls (QUAL >= 30) per kb within 1 kb (genome-wide",
    round(bg, 1), "per kb)\n")
regions |>
    mutate(x = pmap(list(region, contig, from, to), \(r, c, lo, hi) {
        sp <- snps$pos[snps$region == r]
        g <- vcf |> filter(contig == c, pos %in% sp)
        tibble(genotype = if (nrow(g) == 0) "ref (no call)" else
                   paste(sprintf("%d:%s q%.0f", g$pos, g$gt, g$qual), collapse = "; "),
               het_per_kb = sum(het$contig == c & het$pos >= lo - 1000 &
                                    het$pos <= hi + 1000) /
                   ((hi - lo + 2001) / 1000))
    })) |>
    unnest(x) |>
    mutate(het_per_kb = round(het_per_kb, 1)) |>
    select(region, genotype, het_per_kb) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 4. gene function ----
# =============================================================================*


genes <- regions |>
    mutate(g = pmap(list(contig, from, to), \(c, lo, hi) {
        tx |>
            filter(contig == c, end >= lo - 10000, start <= hi + 10000) |>
            mutate(dist = pmax(0, start - hi, lo - end)) |>
            filter(dist == min(dist)) |>
            select(transcript, start, end, strand, dist)
    })) |>
    select(region, g) |>
    unnest(g)

ann <- read_lines("~/_data/midgenomes/go-terms/Tgraci_go-terms.tsv")[-1] |>
    str_split("\t") |>
    map(\(x) tibble(transcript = x[[1]],
                    desc = paste(unique(str_remove(x[startsWith(x, "description:")],
                                                   "^description:")), collapse = "; "),
                    go = paste(unique(str_replace(x[startsWith(x, "go:")],
                                                  "^go:", "GO:")), collapse = ","))) |>
    list_rbind()

faa <- read.fasta("~/_data/_tany-time/blast/Tgraci_proteins.faa", seqtype = "AA",
                  as.string = TRUE)
prot <- faa[intersect(names(faa), genes$transcript)]
p_file <- file.path(tmp, "prot.fa")
write.fasta(prot, names(prot), p_file)
bp <- system2("blastp", c("-query", p_file, "-db", path.expand("~/blastdb/Dmel_UniProt"),
                          "-outfmt", shQuote("6 qaccver saccver pident length evalue bitscore"),
                          "-evalue", "1e-4", "-max_target_seqs", "5"),
              stdout = TRUE)
best <- if (length(bp) == 0) tibble(transcript = character()) else
    read_tsv(I(bp), col_names = c("transcript", "saccver", "pident", "length",
                                  "evalue", "bitscore"),
             col_types = "ccdidd") |>
    group_by(transcript) |>
    slice_max(bitscore, n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(uniprot = str_split_i(saccver, "\\|", 2))
dm <- if (nrow(best) == 0) tibble(uniprot = character()) else
    suppressMessages(AnnotationDbi::select(org.Dm.eg.db::org.Dm.eg.db,
                                           keys = unique(best$uniprot),
                                           keytype = "UNIPROT",
                                           columns = c("SYMBOL", "GENENAME", "GO",
                                                       "ONTOLOGY"))) |>
    as_tibble()
dm_bp <- dm |>
    filter(ONTOLOGY == "BP") |>
    distinct(UNIPROT, GO) |>
    mutate(term = suppressMessages(AnnotationDbi::Term(GO)))
tg_terms <- ann |>
    filter(transcript %in% genes$transcript, go != "") |>
    separate_longer_delim(go, ",") |>
    mutate(term = suppressMessages(AnnotationDbi::Term(go)),
           ontology = suppressMessages(AnnotationDbi::Ontology(go)))

cat("\n\n== 4. Genes overlapping each region, or nearest within 10 kb\n")
genes |>
    left_join(ann |> select(transcript, desc), by = "transcript") |>
    left_join(best |> select(transcript, uniprot, pident, evalue), by = "transcript") |>
    left_join(dm |> distinct(UNIPROT, SYMBOL, GENENAME),
              by = c("uniprot" = "UNIPROT")) |>
    mutate(desc = str_trunc(desc, 60), GENENAME = str_trunc(GENENAME, 40)) |>
    select(region, transcript, dist, desc, dmel = SYMBOL, dmel_name = GENENAME,
           pident, evalue) |>
    as.data.frame() |>
    print()

go_out <- bind_rows(
    tg_terms |>
        filter(ontology == "BP") |>
        transmute(transcript, source = "T. gracilentus annotation", go, term),
    best |>
        select(transcript, uniprot) |>
        inner_join(dm_bp, by = c("uniprot" = "UNIPROT"), relationship = "many-to-many") |>
        transmute(transcript, source = paste("D. melanogaster", uniprot), go = GO, term)) |>
    distinct() |>
    left_join(genes |> select(region, transcript), by = "transcript",
              relationship = "many-to-many") |>
    relocate(region)
write_csv(go_out, "_data/regions-go.csv")
cat("\nGO biological-process terms per region (all in `_data/regions-go.csv`):\n")
go_out |>
    group_by(region, source) |>
    summarize(n = n_distinct(go),
              terms = paste(str_trunc(unique(na.omit(term)), 45), collapse = "; "),
              .groups = "drop") |>
    mutate(terms = str_trunc(terms, 300)) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
