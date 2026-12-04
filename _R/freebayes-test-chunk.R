#'
#' Review of the freebayes test chunk (CONTIG45:2,000,001-4,000,000;
#' `02-allele-freqs/05-freebayes`, cluster job 12738424, 2026-12-03) before
#' the other 76 chunks are submitted (`_R/indel-design.md`).
#'
#' Input: `tany_dir("freebayes")/indels_CONTIG45_002.vcf.gz` (copied from
#' staging 2026-12-04, MD5 matches). Reference: `~/_data/midgenomes/
#' assemblies/Tgraci_assembly.fasta.gz` (soft-masked: lowercase = repeat).
#'
#' Reports, for the 17 SN pools: record counts and types, duplicated
#' records from splitting, indel lengths, depth per pool, and how many
#' indels would pass the design's filters (step 2: allele in >= 2 pools
#' with >= 2 reads, minor allele frequency >= 0.05, not in repeats;
#' homopolymer indels counted separately). The depth-percentile, relative-
#' depth, 5-bp merging, and missing-data filters need all chunks and are
#' not applied here.
#'
#' Output: `_data/freebayes-test-chunk.txt`.
#'

library(tidyverse)

source("_R/data-dir.R")

vcf_file <- file.path(tany_dir("freebayes"), "indels_CONTIG45_002.vcf.gz")
chunk <- c(start = 2000001, end = 4000000)
sn_pools <- read_lines("_bash/samples/time-pools.txt")
hp_min <- 8


# ============================================================================*
# ---- Read VCF ----
# ============================================================================*

l <- read_lines(vcf_file)
hdr <- str_split(l[str_starts(l, "#CHROM")], "\t")[[1]]
body <- l[!str_starts(l, "#")]
vcf <- read_tsv(I(body), col_names = hdr, col_types = cols(.default = "c"),
                quote = "")
# Sample names carry the barcode after the pool name.
smp <- hdr[-(1:9)]
pool <- str_remove(smp, "_[ACGT]+$")
stopifnot(all(sn_pools %in% pool), length(pool) == 35)

info_get <- \(x, key) str_match(x, paste0("(?:^|;)", key, "=([^;]+)"))[,2]
v <- vcf |>
    transmute(pos = as.integer(POS), ref = REF, alt = ALT,
              type = info_get(INFO, "TYPE"),
              len = nchar(alt) - nchar(ref))

fmt_keys <- str_split(vcf$FORMAT[1], ":")[[1]]
stopifnot(all(vcf$FORMAT == vcf$FORMAT[1]))
fmt_val <- function(key) {
    k <- match(key, fmt_keys)
    m <- sapply(smp, \(s) {
        x <- str_split_i(vcf[[s]], ":", k)
        suppressWarnings(as.integer(x))
    })
    colnames(m) <- pool
    m
}
dp <- fmt_val("DP")
ao <- fmt_val("AO")
sn_dp <- dp[, sn_pools]
sn_ao <- ao[, sn_pools]


# ============================================================================*
# ---- Reference context: repeats and homopolymers ----
# ============================================================================*

# Read as text: Biostrings upper-cases sequences, losing the soft mask.
fa <- read_lines(path.expand(
    "~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz"))
h <- which(str_starts(fa, ">"))
i <- which(str_remove(fa[h], "\\s.*$") == ">CONTIG45")
stopifnot(length(i) == 1)
last <- if (i < length(h)) h[i + 1] - 1 else length(fa)
ctg <- str_sub(paste(fa[(h[i] + 1):last], collapse = ""),
               chunk[["start"]] - 100, chunk[["end"]] + 100)
rm(fa)
off <- chunk[["start"]] - 101
ref_at <- \(p) str_sub(ctg, p - off, p - off)

# Longest run of one base touching the indel: the run starting just after
# the anchor base (where left-aligned indels sit) in the reference.
run_len <- function(p) {
    i <- p - off + 1
    b <- toupper(str_sub(ctg, i, i))
    s <- toupper(str_sub(ctg, i, min(nchar(ctg), i + 60)))
    nchar(str_extract(s, paste0("^", b, "+")))
}
v <- v |>
    mutate(repeat_masked = str_detect(map_chr(pos, ref_at), "[acgt]"),
           hp_run = map_int(pos, run_len),
           homopolymer = hp_run >= hp_min)


# ============================================================================*
# ---- Per-indel SN summaries ----
# ============================================================================*

v <- v |>
    mutate(sn_depth = rowSums(sn_dp, na.rm = TRUE),
           sn_alt = rowSums(sn_ao, na.rm = TRUE),
           sn_freq = sn_alt / sn_depth,
           maf = pmin(sn_freq, 1 - sn_freq),
           pools_2reads = rowSums(sn_ao >= 2, na.rm = TRUE),
           pass_basic = pools_2reads >= 2 & maf >= 0.05 & !repeat_masked)

dups <- v |> count(pos, ref, alt) |> filter(n > 1)


# ============================================================================*
# ---- Summary ----
# ============================================================================*

len_bin <- \(x) cut(abs(x), c(0, 5, 20, Inf), labels = c("1-5", "6-20", ">20"))
pass <- filter(v, pass_basic)

sink("_data/freebayes-test-chunk.txt")
cat("freebayes test chunk CONTIG45:2,000,001-4,000,000",
    "(_R/freebayes-test-chunk.R)\n\n")
cat(sprintf("Indel records: %d at %d positions; duplicated (pos, ref, alt)",
            nrow(v), n_distinct(v$pos)),
    sprintf("after splitting: %d\n", nrow(dups)))
cat("TYPE field of the source allele (split records keep it):\n")
print(table(v$type))
cat(sprintf("\nDeletions %d, insertions %d; length (bp):\n",
            sum(v$len < 0), sum(v$len > 0)))
print(table(len_bin(v$len), sign(v$len), dnn = c("length", "del(-1)/ins(1)")))
cat("\nIn soft-masked repeats:", sum(v$repeat_masked),
    sprintf("(%.1f%%)\n", 100 * mean(v$repeat_masked)))
cat(sprintf("Next to a homopolymer run >= %d bp: %d (%.1f%%)\n", hp_min,
            sum(v$homopolymer), 100 * mean(v$homopolymer)))
cat("\nSN pool depth per indel record (DP), median over records:\n")
print(round(apply(sn_dp, 2, median, na.rm = TRUE)))
cat(sprintf("\nSummed SN depth: median %.0f, 5%% %.0f, 95%% %.0f\n",
            median(v$sn_depth), quantile(v$sn_depth, 0.05),
            quantile(v$sn_depth, 0.95)))
cat(sprintf("\nRecords with alt reads in >= 2 SN pools (>= 2 reads each): %d\n",
            sum(v$pools_2reads >= 2)))
cat(sprintf("  and SN minor allele frequency >= 0.05: %d\n",
            sum(v$pools_2reads >= 2 & v$maf >= 0.05)))
cat(sprintf("  and not in repeats: %d (%.1f per kb)\n", nrow(pass),
            nrow(pass) / 2000))
cat(sprintf("    of which homopolymer: %d; non-homopolymer: %d\n",
            sum(pass$homopolymer), sum(!pass$homopolymer)))
cat("  by length (non-homopolymer):\n")
print(table(len_bin(pass$len[!pass$homopolymer])))
cat("\nSN frequency of passing non-homopolymer indels (deciles):\n")
print(round(quantile(pass$sn_freq[!pass$homopolymer], seq(0, 1, 0.1)), 3))
regions <- read_csv("_bash/02-allele-freqs/freebayes_regions.txt",
                    col_names = c("chunk", "contig", "start", "end"),
                    show_col_types = FALSE)
scale <- sum(regions$end - regions$start + 1) / 2e6
cat(sprintf("\nScaled to the genome (%d chunks, %.0f Mb), if this chunk is",
            nrow(regions), scale * 2),
    sprintf("typical: ~%.0f passing indels, ~%.0f non-homopolymer\n",
            nrow(pass) * scale, sum(!pass$homopolymer) * scale))
sink()
# Printed tables pad with trailing spaces.
out <- read_lines("_data/freebayes-test-chunk.txt")
write_lines(str_remove(out, "\\s+$"), "_data/freebayes-test-chunk.txt")
