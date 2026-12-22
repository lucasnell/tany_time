#'
#' Is the gene-free stretch around the CONTIG45 ~3.163-3.164 Mb SNPs
#' transcribed? (owner's request, 2026-12-22; with `_R/c45-gap-blast.R`.)
#' Transcription with splicing would point to an unannotated gene or long
#' non-coding RNA; no transcription makes an unannotated gene less likely
#' in these two samples, without ruling one out (other tissues, stages,
#' or conditions).
#'
#' Reads: RNA-seq pairs (adults, TanyAdult_S1; larvae, TanyJuven_S2) with
#' a 31-mer of CONTIG45:3,139,000-3,197,000 (`_R/c45-gap-rna-reads.sh` →
#' `tany_dir("c45-gap-rna")`). The window holds the 34.3-kb gap
#' (3,151,900-3,186,178) and genes g_9329, g_9331, g_9332, and g_9333.
#'
#' Rules, set before running:
#'   - Only 31-mers occurring once in the genome (either strand) place
#'     reads, so transcripts of the stretch's repeated parts (8.9 kb is
#'     >= 90% identical to sequence elsewhere, `_data/c45-gap-blast.txt`)
#'     or of other copies elsewhere can't land here.
#'   - A read is placed by its main diagonal (reference - read position)
#'     and is kept with >= 10 unique 31-mers on it.
#'   - Spliced read: a second diagonal with >= 5 hits, shifted by
#'     >= 30 bp to the right (bases missing from the read: an intron).
#'     Junction: last reference base before the shift to first after it.
#'     Reported with >= 3 reads over both samples.
#'   - Coverage: reads covering each 200-bp bin (read span from its first
#'     to last placed base), per sample.
#'   - Controls: the annotated genes' exons and introns in the window
#'     (`Tgraci_features.gff3.gz`): their coverage and whether their
#'     introns are recovered as junctions show the method works.
#'
#' Writes `_data/c45-gap-rna.txt` and `_data/c45-gap-rna-bins.csv`.
#'

library(Biostrings)
library(tidyverse)
source("_R/data-dir.R")

out <- "_data/c45-gap-rna.txt"
ctg <- "CONTIG45"
win <- c(3139000L, 3197000L)
gap <- c(3151900L, 3186178L)
snps <- c(3163085L, 3164371L)
k <- 31L
samples <- c(adult = "TanyAdult_S1", larva = "TanyJuven_S2")

asm_f <- "~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz"
asm <- readDNAStringSet(asm_f)
names(asm) <- str_remove(names(asm), "\\s.*$")
cseq <- asm[[ctg]]
rc <- \(x) as.character(reverseComplement(DNAStringSet(x)))

ref <- as.character(subseq(cseq, win[1], win[2]))
km <- tibble(km = substring(ref, 1:(nchar(ref) - k + 1), k:nchar(ref)),
             pos = win[1] + 0:(nchar(ref) - k)) |>
    filter(!str_detect(km, "N"))

#' Genome-wide copy number of each window 31-mer (either strand): a Perl
#' pass over the assembly with the window's 31-mers in a hash.
tmp <- tempfile("c45rna")
dir.create(tmp)
kf <- file.path(tmp, "km.txt")
writeLines(unique(km$km), kf)
gf <- file.path(tmp, "genome.txt")
writeLines(as.character(asm), gf)
rm(asm)
cnt_lines <- system2("perl", c("-e", shQuote(paste(
    'open F, $ARGV[0]; while (<F>) { chomp; $h{$_} = 0 }',
    'sub rc { my $s = reverse $_[0]; $s =~ tr/ACGT/TGCA/; $s }',
    'open G, $ARGV[1]; while ($s = <G>) { chomp $s; $s = uc $s;',
    'for ($i = 0; $i + 31 <= length($s); $i++) { $x = substr($s, $i, 31);',
    '$h{$x}++ if exists $h{$x}; $y = rc($x); $h{$y}++ if exists $h{$y} && $y ne $x } }',
    'while (($a, $b) = each %h) { print "$a\\t$b\\n" }')), kf, gf),
    stdout = TRUE)
unlink(tmp, recursive = TRUE)
kcount <- read_tsv(I(cnt_lines), col_names = c("km", "n"), col_types = "ci")
n_win_km <- nrow(km)
km <- km |>
    left_join(kcount, by = "km") |>
    filter(n == 1)
km_rc <- rc(km$km)

place <- function(s) {
    n <- nchar(s) - k + 1
    if (n < 1) return(NULL)
    kms <- substring(s, 1:n, k:(n + k - 1))
    fw <- match(kms, km$km)
    rv <- match(kms, km_rc)
    if (sum(!is.na(rv)) > sum(!is.na(fw))) {
        s <- rc(s)
        kms <- substring(s, 1:n, k:(n + k - 1))
        fw <- match(kms, km$km)
    }
    hit <- which(!is.na(fw))
    if (length(hit) < 10) return(NULL)
    diag <- km$pos[fw[hit]] - hit
    tb <- sort(table(diag), decreasing = TRUE)
    d1 <- as.integer(names(tb)[1])
    if (tb[1] < 10) return(NULL)
    h1 <- hit[diag == d1]
    use <- diag == d1
    j_from <- NA_integer_; j_to <- NA_integer_
    if (length(tb) > 1 && tb[2] >= 5) {
        d2 <- as.integer(names(tb)[2])
        h2 <- hit[diag == d2]
        #' Order the two parts along the read; an intron shifts the
        #' diagonal right by its length.
        if (max(h1) < min(h2)) { dl <- d1; dr <- d2; hl <- h1; hr <- h2 }
        else if (max(h2) < min(h1)) { dl <- d2; dr <- d1; hl <- h2; hr <- h1 }
        else dl <- NA
        if (!is.na(dl) && dr - dl >= 30) {
            j_from <- max(hl) + k - 1L + dl
            j_to <- min(hr) + dr
            use <- diag %in% c(d1, d2)
        }
    }
    rp <- km$pos[fw[hit[use]]]
    tibble(start = min(rp), end = max(rp) + k - 1L, j_from = j_from,
           j_to = j_to)
}

reads <- imap(samples, \(s, lab) {
    f <- tany_dir("c45-gap-rna", paste0(s, ".tsv.gz"))
    stopifnot(file.exists(f))
    x <- read_tsv(f, col_names = c("n1", "s1", "n2", "s2"), col_types = "cccc")
    bind_rows(tibble(pair = seq_len(nrow(x)), s = x$s1),
              tibble(pair = seq_len(nrow(x)), s = x$s2)) |>
        filter(str_detect(s, "^[ACGTN]+$")) |>
        mutate(pl = map(s, place)) |>
        select(-s) |>
        unnest(pl) |>
        mutate(sample = lab, n_pairs = nrow(x))
}) |>
    list_rbind()

# ---- Annotation in the window ----
feat <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz",
                 comment = "#", col_names = FALSE, col_types = "ccciicccc") |>
    set_names(c("contig", "src", "type", "start", "end", "score", "strand",
                "phase", "attr")) |>
    filter(contig == ctg, end >= win[1], start <= win[2], type == "exon") |>
    mutate(tx = str_extract(attr, "(?<=Parent=)[^;]+"))
introns <- feat |>
    arrange(tx, start) |>
    group_by(tx) |>
    transmute(j_from = end, j_to = lead(start)) |>
    filter(!is.na(j_to)) |>
    ungroup() |>
    distinct(j_from, j_to, .keep_all = TRUE)

# ---- Coverage per 200-bp bin ----
bins <- tibble(from = seq(win[1], win[2], 200)) |>
    mutate(to = from + 199L,
           region = case_when(to < gap[1] | from > gap[2] ~ "flank",
                              TRUE ~ "gap"),
           exon = map2_lgl(from, to, \(a, b)
                           any(feat$start <= b & feat$end >= a)),
           near_snp = map2_lgl(from, to, \(a, b)
                               any(snps >= a - 500 & snps <= b + 500)))
cov <- map(names(samples), \(lab) {
    r <- reads |> filter(sample == lab)
    tibble(sample = lab, from = bins$from,
           reads = map_int(bins$from, \(a) sum(r$start <= a + 199 &
                                                 r$end >= a)))
}) |>
    list_rbind() |>
    pivot_wider(names_from = sample, values_from = reads,
                names_prefix = "reads_")
bins <- bins |> left_join(cov, by = "from")
#' Unique 31-mers per bin: bins with few can't be measured.
bins <- bins |>
    mutate(unique_kmers = map_int(from, \(a) sum(km$pos >= a &
                                                   km$pos <= a + 199)))

junc <- reads |>
    filter(!is.na(j_from)) |>
    count(j_from, j_to, sample) |>
    pivot_wider(names_from = sample, values_from = n, values_fill = 0,
                names_prefix = "reads_") |>
    mutate(total = rowSums(across(starts_with("reads_")))) |>
    filter(total >= 3) |>
    left_join(introns |> transmute(j_from, j_to, annotated = TRUE),
              by = c("j_from", "j_to")) |>
    mutate(annotated = replace_na(annotated, FALSE),
           in_gap = j_from >= gap[1] & j_to <= gap[2]) |>
    arrange(j_from)

# ---- Write ----
write_csv(bins, "_data/c45-gap-rna-bins.csv")
summ <- bins |>
    filter(unique_kmers >= 50) |>
    mutate(class = case_when(exon ~ "annotated exon (flanking genes)",
                             region == "gap" & near_snp ~
                                 "gap, within 500 bp of a SNP",
                             region == "gap" ~ "gap, elsewhere",
                             TRUE ~ "flank, not exon")) |>
    group_by(class) |>
    summarize(bins = n(),
              across(starts_with("reads_"),
                     list(median = median, max = max)), .groups = "drop")

sink(out)
cat("Transcription of the CONTIG45 gene-free stretch ", gap[1], "-", gap[2],
    " (SNPs ", paste(snps, collapse = ", "), ";\n`_R/c45-gap.R`, ",
    "2026-12-22). Post hoc, descriptive. Rules in the script header.\n",
    sep = "")
cat("Window ", win[1], "-", win[2], "; window 31-mers unique in the genome: ",
    nrow(km), " of ", n_win_km, ".\n", sep = "")
reads |>
    group_by(sample) |>
    summarize(pairs_collected = first(n_pairs), reads_placed = n(),
              spliced = sum(!is.na(j_from)), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\n== Reads covering 200-bp bins (bins with >= 50 unique 31-mers)\n\n")
summ |> mutate(across(where(is.double), \(v) round(v, 1))) |>
    as.data.frame() |> print(row.names = FALSE)

cat("\nGap bins with the most reads (either sample), top 15:\n")
bins |>
    filter(region == "gap") |>
    mutate(m = pmax(reads_adult, reads_larva)) |>
    arrange(desc(m)) |>
    slice_head(n = 15) |>
    select(from, to, unique_kmers, reads_adult, reads_larva, near_snp) |>
    arrange(from) |>
    as.data.frame() |> print(row.names = FALSE)

cat("\nBins within 500 bp of a SNP:\n")
bins |> filter(near_snp) |>
    select(from, to, unique_kmers, reads_adult, reads_larva) |>
    as.data.frame() |> print(row.names = FALSE)

cat("\n== Splice junctions (>= 3 reads); annotated: matches an annotated",
    "intron\n\n")
if (nrow(junc) == 0) cat("  (none)\n") else
    junc |> as.data.frame() |> print(row.names = FALSE)
cat("\nAnnotated introns in the window: ", nrow(introns),
    "; recovered as junctions: ", sum(junc$annotated), ".\n", sep = "")
sink()
cat(readLines(out), sep = "\n")
