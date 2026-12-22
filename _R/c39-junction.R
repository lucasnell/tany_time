#'
#' What is the non-reference sequence on the CONTIG39 ~3.62 Mb haplotype?
#' (owner, 2026-12-22.) The insertion check (`_data/c39_362-insertion.txt`)
#' found reads that leave the reference at 3,621,960 (right-clipped, |r|
#' 0.82 with the haplotype) and, 59 bp on, reads that join it at
#' 3,622,019 (left-clipped, 115 reads in 21 pools). Either the rarer
#' haplotype carries an old, highly divergent version of this stretch (as
#' at CONTIG18) or inserted sequence.
#'
#' Reads: `tany_dir("c39_362-reads")`, 21 pools (`_R/dhc1-insertion-reads.sh`).
#' Each read is oriented and placed by 31-mers of CONTIG39:3,620,200-
#' 3,624,400 (the read window +/- 600 bp), as in `_R/dhc1-insertion.R`.
#' Rules, set before running:
#'   - Right tails: reads whose last reference-matching base is within
#'     3 bp of 3,621,960, with >= 20 bp after it; the tail is those bases.
#'     Left tails: reads whose first matching base is within 3 bp of
#'     3,622,019, with >= 20 bp before it.
#'   - Consensus: per position (right tails from their start, left tails
#'     from their end), the majority base where >= 5 tails cover it.
#'   - Comparisons: each consensus against the reference it replaces
#'     (BLASTN, `-subject`, CONTIG39:3,621,900-3,622,100), against each
#'     other (do they overlap into one sequence?), and against the whole
#'     T. gracilentus assembly (BLASTN, e <= 1e-3): a near-identical copy
#'     elsewhere would point to inserted or converted sequence.
#'
#' Writes `_data/c39-junction.txt`.
#'

library(Biostrings)
library(tidyverse)
source("_R/data-dir.R")

out <- "_data/c39-junction.txt"
ctg <- "CONTIG39"
win <- c(3620200L, 3624400L)
bp_right <- 3621960L
bp_left <- 3622019L
k <- 31L
bin <- "/usr/local/ncbi/blast/bin"
pools <- read_lines("_bash/samples/trajectory-pools.txt")

asm <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(asm) <- str_remove(names(asm), "\\s.*$")
cseq <- asm[[ctg]]
ref <- as.character(subseq(cseq, win[1], win[2]))
km <- tibble(km = substring(ref, 1:(nchar(ref) - k + 1), k:nchar(ref)),
             pos = win[1] + 0:(nchar(ref) - k)) |>
    add_count(km) |>
    filter(n == 1, !str_detect(km, "N"))
rc <- \(x) as.character(reverseComplement(DNAStringSet(x)))
km_rc <- rc(km$km)

#' Orient a read, place it by its main diagonal, and return its tails.
tails <- function(s) {
    n <- nchar(s) - k + 1
    if (n < 1) return(NULL)
    kms <- substring(s, 1:n, k:(n + k - 1))
    fw <- match(kms, km$km)
    if (sum(!is.na(match(kms, km_rc))) > sum(!is.na(fw))) {
        s <- rc(s)
        kms <- substring(s, 1:n, k:(n + k - 1))
        fw <- match(kms, km$km)
    }
    hit <- which(!is.na(fw))
    if (length(hit) < 10) return(NULL)
    diag <- km$pos[fw[hit]] - hit
    d1 <- as.integer(names(which.max(table(diag))))
    h1 <- hit[diag == d1]
    if (length(h1) < 10) return(NULL)
    first <- min(h1); last <- max(h1)
    tibble(ref_first = first + d1, ref_last = last + k - 1L + d1,
           right_tail = substr(s, last + k, nchar(s)),
           left_tail = substr(s, 1, first - 1))
}

reads <- map(pools, \(p) {
    x <- read_tsv(tany_dir("c39_362-reads", paste0(p, ".tsv.gz")),
                  col_names = c("n1", "s1", "n2", "s2"), col_types = "cccc")
    tibble(s = c(x$s1, x$s2)) |>
        filter(str_detect(s, "^[ACGTN]+$")) |>
        mutate(t = map(s, tails)) |>
        select(-s) |>
        unnest(t) |>
        mutate(pool = p)
}) |>
    list_rbind()

rt <- reads |> filter(abs(ref_last - bp_right) <= 3, nchar(right_tail) >= 20)
lt <- reads |> filter(abs(ref_first - bp_left) <= 3, nchar(left_tail) >= 20)

consensus <- function(x, from_end = FALSE) {
    if (from_end) x <- stringi::stri_reverse(x)
    L <- max(nchar(x))
    cons <- map_chr(seq_len(L), \(i) {
        b <- substr(x, i, i)
        b <- b[b != ""]
        if (length(b) < 5) return("")
        names(which.max(table(b)))
    })
    cons <- paste(cons[seq_len(match("", c(cons, ""))) - 1], collapse = "")
    if (from_end) stringi::stri_reverse(cons) else cons
}
cons_r <- consensus(rt$right_tail)
cons_l <- consensus(lt$left_tail, from_end = TRUE)

tmp <- tempfile("c39j")
dir.create(tmp)
fa <- function(seqs, f) writeXStringSet(DNAStringSet(seqs), f)
qf <- file.path(tmp, "q.fa")
fa(c(right_tail_consensus = cons_r, left_tail_consensus = cons_l), qf)
rf <- file.path(tmp, "ref.fa")
fa(c(ref_3621900_3622100 = as.character(subseq(cseq, 3621900L, 3622100L))), rf)
fmt6 <- "6 qseqid sseqid pident length qstart qend sstart send evalue"
bl <- function(args) {
    x <- system2(file.path(bin, "blastn"), c(args, "-outfmt", shQuote(fmt6)),
                 stdout = TRUE)
    if (length(x) == 0) return(tibble())
    read_tsv(I(x), col_names = c("qseqid", "sseqid", "pident", "length",
                                 "qstart", "qend", "sstart", "send",
                                 "evalue"), col_types = "ccdiiiiid")
}
vs_ref <- bl(c("-task", "blastn-short", "-query", qf, "-subject", rf,
               "-evalue", "1"))
rq <- file.path(tmp, "r.fa"); lq <- file.path(tmp, "l.fa")
fa(c(right = cons_r), rq); fa(c(left = cons_l), lq)
vs_other <- bl(c("-task", "blastn-short", "-query", rq, "-subject", lq,
                 "-evalue", "1"))
gf <- file.path(tmp, "g.fa")
writeXStringSet(asm, gf)
rm(asm)
system2(file.path(bin, "makeblastdb"), c("-in", gf, "-dbtype", "nucl",
                                          "-out", file.path(tmp, "g")),
        stdout = FALSE)
vs_genome <- bl(c("-task", "blastn", "-query", qf, "-db", file.path(tmp, "g"),
                  "-evalue", "1e-3", "-max_target_seqs", "20"))
unlink(tmp, recursive = TRUE)

show <- function(x) {
    if (nrow(x) == 0) cat("  (none)\n") else
        print(as.data.frame(x), row.names = FALSE)
}
sink(out)
cat("Non-reference sequence at CONTIG39 ~3.62 Mb (`_R/c39-junction.R`,",
    "2026-12-22). Post hoc.\n21 pools; rules in the script header.\n\n")
cat("Right tails (reads leaving the reference within 3 bp of ", bp_right,
    "): ", nrow(rt), " reads in ", n_distinct(rt$pool), " pools; length ",
    paste(range(nchar(rt$right_tail)), collapse = "-"), " bp.\n", sep = "")
cat("Left tails (reads joining the reference within 3 bp of ", bp_left,
    "): ", nrow(lt), " reads in ", n_distinct(lt$pool), " pools; length ",
    paste(range(nchar(lt$left_tail)), collapse = "-"), " bp.\n", sep = "")
cat("\nRight-tail consensus (", nchar(cons_r), " bp, read 5'->3' from ",
    "the break):\n", cons_r, "\n", sep = "")
cat("Left-tail consensus (", nchar(cons_l), " bp, ending at the join):\n",
    cons_l, "\n", sep = "")
cat("Reference after the break (", bp_right + 1, "-", bp_left - 1, ", ",
    bp_left - bp_right - 1, " bp):\n",
    as.character(subseq(cseq, bp_right + 1L, bp_left - 1L)), "\n", sep = "")
cat("\n== Consensus vs. the reference (CONTIG39:3,621,900-3,622,100;",
    "subject positions 1-201)\n")
show(vs_ref)
cat("\n== Right-tail vs. left-tail consensus\n")
show(vs_other)
cat("\n== Consensus vs. the whole assembly (e <= 1e-3)\n")
show(vs_genome)
sink()
cat(readLines(out), sep = "\n")
