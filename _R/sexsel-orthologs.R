#'
#' Best *D. melanogaster* hit of each *T. gracilentus* gene, for the gene-set
#' test of density-dependent sexual selection (`_R/sexsel-design.md`). The
#' test uses one-way best hits (owner, 2026-12-04); reciprocal best hits
#' (RBH) are flagged.
#'
#' One protein per gene on each side (the longest):
#'   - *T. gracilentus*: transcripts in `~/_data/_tany-time/blast/
#'     Tgraci_proteins.faa`, grouped by the `geneID` attribute of
#'     `~/_data/Tgraci_genes.gff3`.
#'   - *D. melanogaster*: isoforms in the local BLAST database
#'     `~/blastdb/Dmel_UniProt` (UniProt proteome UP000000803, 2025-09-22;
#'     made as in `_R/baypass-analysis.R`), grouped by the `GN=` gene name
#'     in each header (accession if no `GN=`).
#' BLASTP both ways (e ≤ 1e-10). A gene's best hit is the fly gene with the
#' highest bit score (ties: lowest e, then gene name); a pair is an RBH when
#' each gene's best hit is the other. BLAST outputs are slow (hours), so they
#' are written to `~/_data/_tany-time/blast/sexsel/` only if absent; delete
#' them to rerun.
#'
#' Output: `_data/sexsel-orthologs.csv` (one row per *T. gracilentus* gene
#' with a hit; `rbh` flag) and `_data/sexsel-orthologs.txt` (counts, ties,
#' and the check that the region genes are recovered).
#'

library(tidyverse)

blast_dir <- path.expand("~/_data/_tany-time/blast/sexsel")
dir.create(blast_dir, showWarnings = FALSE, recursive = TRUE)
dmel_db <- path.expand("~/blastdb/Dmel_UniProt")
threads <- 8L
e_max <- 1e-10
out_cols <- c("qseqid", "sseqid", "pident", "length", "evalue", "bitscore",
              "qlen", "slen")


# ============================================================================*
# ---- T. gracilentus: longest protein per gene ----
# ============================================================================*

read_faa <- function(file) {
    l <- read_lines(file)
    h <- cumsum(str_starts(l, ">"))
    tibble(id = str_remove(l[str_starts(l, ">")], "^>") |>
               str_remove("\\s.*$"),
           seq = map_chr(split(l[!str_starts(l, ">")],
                               h[!str_starts(l, ">")]),
                         paste, collapse = ""))
}

tg_gff <- read_tsv(path.expand("~/_data/Tgraci_genes.gff3"), comment = "#",
                   col_names = c("contig", "src", "type", "start", "end",
                                 "score", "strand", "phase", "attr"),
                   col_types = "cccddcccc") |>
    filter(type == "transcript") |>
    mutate(transcript = str_match(attr, "ID=([^;]+)")[,2],
           tg_gene = str_match(attr, "geneID=([^;]+)")[,2])
stopifnot(!anyNA(tg_gff$transcript), !anyNA(tg_gff$tg_gene))

tg_prot <- read_faa("~/_data/_tany-time/blast/Tgraci_proteins.faa") |>
    rename(transcript = id) |>
    mutate(seq = str_remove(seq, "\\*$"), len = nchar(seq)) |>
    inner_join(select(tg_gff, transcript, tg_gene), by = "transcript")
stopifnot(nrow(tg_prot) == nrow(tg_gff))
tg_one <- tg_prot |>
    arrange(tg_gene, desc(len), transcript) |>
    distinct(tg_gene, .keep_all = TRUE)

tg_faa <- file.path(blast_dir, "Tgraci_longest.faa")
tg_db <- file.path(blast_dir, "Tgraci_longest")
if (!file.exists(paste0(tg_db, ".pin"))) {
    write_lines(c(rbind(paste0(">", tg_one$transcript), tg_one$seq)), tg_faa)
    system2("makeblastdb", c("-in", tg_faa, "-dbtype", "prot",
                             "-out", tg_db, "-title", "Tgraci_longest"))
}


# ============================================================================*
# ---- D. melanogaster: longest isoform per gene ----
# ============================================================================*

# The database was made without -parse_seqids, so IDs are the first word
# of each title (e.g. `tr|A0A021WW32|A0A021WW32_DROME`), as BLAST reports.
dm_info <- system2("blastdbcmd", c("-db", dmel_db, "-entry", "all",
                                   "-outfmt", shQuote("%l\t%t\t%s")),
                   stdout = TRUE) |>
    I() |>
    read_tsv(col_names = c("len", "title", "seq"), col_types = "dcc",
             quote = "") |>
    mutate(acc = str_remove(title, "\\s.*$"),
           uniprot = str_match(acc, "^(?:sp|tr)\\|([^|]+)\\|")[,2],
           uniprot = coalesce(uniprot, acc),
           # Some names carry a "Dmel\" prefix (e.g. `Dmel\CG1105`).
           dmel_gene = str_match(title, " GN=(\\S+)")[,2] |>
               str_remove("^Dmel\\\\+"),
           dmel_gene = coalesce(dmel_gene, uniprot))
stopifnot(!anyDuplicated(dm_info$acc), all(nchar(dm_info$seq) == dm_info$len))
dm_one <- dm_info |>
    arrange(dmel_gene, desc(len), acc) |>
    distinct(dmel_gene, .keep_all = TRUE)

dm_faa <- file.path(blast_dir, "Dmel_longest.faa")
if (!file.exists(dm_faa) || file.size(dm_faa) == 0) {
    write_lines(c(rbind(paste0(">", dm_one$acc), dm_one$seq)), dm_faa)
}


# ============================================================================*
# ---- BLASTP both ways ----
# ============================================================================*

run_blastp <- function(query, db, out) {
    if (file.exists(out)) return(invisible(NULL))
    tmp <- paste0(out, ".part")
    st <- system2("blastp", c("-query", query, "-db", db, "-out", tmp,
                              "-evalue", e_max, "-max_target_seqs", 20,
                              "-num_threads", threads,
                              "-outfmt", shQuote(paste(6, paste(out_cols,
                                                                collapse = " ")))))
    stopifnot(st == 0)
    file.rename(tmp, out)
}
fwd_file <- file.path(blast_dir, "Tgraci_vs_Dmel.tsv")
rev_file <- file.path(blast_dir, "Dmel_vs_Tgraci.tsv")
run_blastp(tg_faa, dmel_db, fwd_file)
run_blastp(dm_faa, tg_db, rev_file)

read_bl <- function(f) read_tsv(f, col_names = out_cols, col_types = "ccdddddd")

# Forward: hits to any Dmel isoform, collapsed to gene.
fwd <- read_bl(fwd_file) |>
    mutate(uniprot = str_match(sseqid, "^(?:sp|tr)\\|([^|]+)\\|")[,2]) |>
    left_join(distinct(select(dm_info, uniprot, dmel_gene)), by = "uniprot") |>
    rename(transcript = qseqid) |>
    left_join(select(tg_one, transcript, tg_gene), by = "transcript")
stopifnot(!anyNA(fwd$dmel_gene), !anyNA(fwd$tg_gene))
fwd_best <- fwd |>
    arrange(tg_gene, desc(bitscore), evalue, dmel_gene) |>
    distinct(tg_gene, .keep_all = TRUE)
# Genes whose top bit score is shared by more than one fly gene.
fwd_ties <- fwd |>
    group_by(tg_gene) |>
    filter(bitscore == max(bitscore)) |>
    summarize(n_top = n_distinct(dmel_gene)) |>
    filter(n_top > 1)

rev <- read_bl(rev_file) |>
    mutate(uniprot = str_match(qseqid, "^(?:sp|tr)\\|([^|]+)\\|")[,2]) |>
    # Map through all isoforms: the cached query set predates the "Dmel\"
    # prefix fix, so a few names have two query proteins.
    left_join(distinct(select(dm_info, uniprot, dmel_gene)), by = "uniprot") |>
    rename(transcript = sseqid) |>
    left_join(select(tg_one, transcript, tg_gene), by = "transcript")
stopifnot(!anyNA(rev$dmel_gene), !anyNA(rev$tg_gene))
rev_best <- rev |>
    arrange(dmel_gene, desc(bitscore), evalue) |>
    distinct(dmel_gene, .keep_all = TRUE)

rbh <- fwd_best |>
    semi_join(select(rev_best, dmel_gene, tg_gene),
              by = c("dmel_gene", "tg_gene"))
stopifnot(!anyDuplicated(rbh$tg_gene), !anyDuplicated(rbh$dmel_gene))

orthologs <- fwd_best |>
    mutate(rbh = tg_gene %in% rbh$tg_gene) |>
    select(tg_gene, transcript, dmel_gene, uniprot, pident, evalue, bitscore,
           rbh) |>
    arrange(tg_gene)
stopifnot(!anyDuplicated(orthologs$tg_gene))

write_csv(orthologs, "_data/sexsel-orthologs.csv")


# ============================================================================*
# ---- Summary and checks ----
# ============================================================================*

# Genes of the 8 regions (`_data/regions-context.txt`), by transcript.
region_tx <- c(CG1105 = "CONTIG27+_anno1.g14330.t1",
               CG3823 = "CONTIG39-_anno1.g7144.t1",
               Dhc1 = "CONTIG39-_anno1.g7240.t1",
               Dhc1 = "CONTIG39-_anno2.g7581.t1",
               pippin = "CONTIG43+_anno1.g5261.t1",
               mRpL46 = "CONTIG43-_anno1.g6048.t1",
               FASN3 = "CONTIG44+_anno2.g12832.t1")
region_chk <- tibble(expected = names(region_tx), transcript = region_tx) |>
    filter(!is.na(transcript)) |>
    left_join(select(tg_prot, transcript, tg_gene), by = "transcript") |>
    left_join(select(orthologs, tg_gene, best_hit = dmel_gene, pident, rbh),
              by = "tg_gene")

sink("_data/sexsel-orthologs.txt")
cat("Best D. melanogaster hits of T. gracilentus genes",
    "(_R/sexsel-orthologs.R; BLASTP 2.17.0+, e <= 1e-10)\n\n")
cat(sprintf("T. gracilentus genes: %d (proteins: %d)\n", nrow(tg_one),
            nrow(tg_prot)))
cat(sprintf("D. melanogaster genes: %d (isoforms: %d)\n", nrow(dm_one),
            nrow(dm_info)))
cat(sprintf("T. gracilentus genes with any hit: %d\n", nrow(fwd_best)))
cat(sprintf("  of which reciprocal best hits: %d\n", nrow(rbh)))
cat(sprintf("Fly genes that are the best hit of >= 1 gene: %d\n",
            n_distinct(orthologs$dmel_gene)))
cat(sprintf("Genes whose top bit score is shared by > 1 fly gene: %d\n\n",
            nrow(fwd_ties)))
cat("Region genes:\n")
print(as.data.frame(region_chk), row.names = FALSE)
sink()
