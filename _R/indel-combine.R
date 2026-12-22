#'
#' Combine the freebayes indel calls (`02-allele-freqs/05-freebayes`, 77
#' chunks) into BayPass inputs for the 17 SN pools (`_R/indel-design.md`,
#' step 2, with the owner's decisions of 2026-12-09: SNP coverage ceiling,
#' mp075 only, SNP frequency filter).
#'
#' Steps, in order (counts after each go to `_data/indel-combine.txt`):
#'   1. Records: every split indel record (`bcftools norm -m -any`, indels
#'      only; a spanning-deletion allele `*` left beside an indel is
#'      ignored). Records with the same contig, position, REF, and ALT
#'      (from splitting, or across a chunk boundary after left-alignment)
#'      are kept once, the first in file order.
#'   2. Pool masks, as the SNP mask (`01-snape`): a pool is missing at an
#'      indel when its read depth (DP) is below 10 or above the pool's SNP
#'      coverage ceiling for that contig (`_data/indel-snp-maxcov.csv`;
#'      SNP coverage counts bases with base quality >= 25, DP counts reads,
#'      so the scales are close, not identical).
#'   3. One allele per position: the indel allele with the most reads summed
#'      over unmasked SN pools (ties: shorter, then first). Each pool's
#'      counts are that allele's reads (AO) vs. all other reads (DP - AO),
#'      so indels are biallelic like the SNPs.
#'   4. Not in a soft-masked repeat (any lowercase base in the reference
#'      span of REF; `~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz`).
#'   5. The indel has >= 2 reads in >= 2 unmasked pools.
#'   6. Missing data, mp075: data in >= 75% of pools (13 of 17).
#'   7. Frequency, as the SNP BayPass inputs (`00-baypass-inputs`): mean
#'      over pools with data of the non-indel read share in (0.1, 0.9).
#'   8. Median relative depth >= 0.5 (DP / the pool's median DP over all
#'      indel records it isn't masked at; the SNP depth filter of
#'      2026-12-01).
#'   9. One record per indel: among indels passing 1-8 that lie within 5 bp
#'      of each other (chained), keep the one with the most reads, then any
#'      other more than 5 bp from those kept.
#' Homopolymer indels (the reference run starting after the anchor base is
#' >= 8 identical bases, as in `_R/freebayes-test-chunk.R`) are split into
#' their own set.
#'
#' Inputs: `tany_dir("freebayes")/indels_<chunk>.vcf.gz`, the chunk list
#' `_bash/02-allele-freqs/freebayes_regions.txt`, pool sizes from the SNP
#' BayPass inputs (`tany_dir("baypass-inputs")/baypass-inputs_mp075.tar.gz`,
#' `tany.poolsize`, pool order of `_bash/samples/time-pools.txt`).
#'
#' Outputs in `tany_dir("indels")`, for set = nonhp, hp:
#'   indels-mp075-<set>.genobaypass  per pool: non-indel reads, indel reads
#'   indels-mp075-<set>.details      contig, pos, ref, alt, len, hp_run, ...
#'   indels-mp075.poolsize           copied from the SNP inputs
#'   indel-inputs_mp075.tar.gz       the five files, for the cluster
#' and `_data/indel-combine.txt` (summary).
#'
#' 21-pool set (`_bash/RERUN-CHECKLIST.md`, N8): set `pool_set <- "n21"`
#' before sourcing. Pools: `_bash/samples/trajectory-pools.txt`; tag
#' `mp075n21` in every output name above (`indel-inputs_mp075n21.tar.gz`);
#' pool sizes from `baypass-inputs_mp075n21.tar.gz`; SNP ceilings from
#' `_data/indel-snp-maxcov-n21.csv` (`_R/indel-snp-maxcov.R` with the same
#' setting); summary `_data/indel-combine-n21.txt`. Rules unchanged
#' (step 6: data in >= 16 of 21 pools).
#'

library(tidyverse)

source("_R/data-dir.R")

if (!exists("pool_set")) pool_set <- "sn17"
stopifnot(pool_set %in% c("sn17", "n21"))
if (pool_set == "sn17") {
    pools <- read_lines("_bash/samples/time-pools.txt")
    tag <- "mp075"
    maxcov_file <- "_data/indel-snp-maxcov.csv"
    def_sum_file <- "_data/indel-combine.txt"
} else {
    pools <- read_lines("_bash/samples/trajectory-pools.txt")
    tag <- "mp075n21"
    maxcov_file <- "_data/indel-snp-maxcov-n21.csv"
    def_sum_file <- "_data/indel-combine-n21.txt"
}
#' freebayes calls: the 35-pool run for the 17 SN pools; the 21-pool run
#' (2026-12, `05-freebayes.sub` with `OutTag=n21`) for the 21.
fb_dir <- tany_dir(if (pool_set == "sn17") "freebayes" else "freebayes-n21")
P <- length(pools)
min_cov <- 10
min_prop_pools <- 0.75
freq_lims <- c(0.1, 0.9)
min_rel_depth <- 0.5
merge_bp <- 5
hp_min <- 8
if (!exists("out_dir")) out_dir <- tany_dir("indels")
dir.create(out_dir, showWarnings = FALSE)

chunks <- read_csv("_bash/02-allele-freqs/freebayes_regions.txt",
                   col_names = c("chunk", "contig", "start", "end"),
                   show_col_types = FALSE)
#' For a quick check, set `test_chunks <- <n>` (and `out_dir`, `sum_file`)
#' before sourcing to read only the first n chunks.
if (exists("test_chunks")) chunks <- head(chunks, test_chunks)
if (!exists("sum_file")) sum_file <- def_sum_file
maxcov <- read_csv(maxcov_file, show_col_types = FALSE)
stopifnot(setequal(maxcov$pool, pools))


# ============================================================================*
# ---- Reference (soft-masked) ----
# ============================================================================*

# Read as text: Biostrings upper-cases sequences, losing the soft mask.
fa <- read_lines(path.expand(
    "~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz"))
h <- which(str_starts(fa, ">"))
ref_seq <- map_chr(seq_along(h), \(i) {
    last <- if (i < length(h)) h[i + 1] - 1 else length(fa)
    paste(fa[(h[i] + 1):last], collapse = "")
}) |>
    set_names(str_remove(str_remove(fa[h], "^>"), "\\s.*$"))
rm(fa)


# ============================================================================*
# ---- Read chunks ----
# ============================================================================*

read_chunk <- function(ch) {
    f <- file.path(fb_dir, paste0("indels_", ch, ".vcf.gz"))
    l <- read_lines(f)
    hdr <- str_split(l[str_starts(l, "#CHROM")], "\t")[[1]]
    body <- l[!str_starts(l, "#")]
    if (length(body) == 0) return(NULL)
    smp <- hdr[-(1:9)]
    pool <- str_remove(smp, "_[ACGT]+$")
    stopifnot(all(pools %in% pool))
    vcf <- read_tsv(I(body), col_names = hdr,
                    col_types = cols(.default = "c"), quote = "")
    keys <- str_split(vcf$FORMAT[1], ":")[[1]]
    stopifnot(all(vcf$FORMAT == vcf$FORMAT[1]))
    get <- \(key) {
        k <- match(key, keys)
        #' Records with a spanning-deletion allele (`ALT = X,*`) carry two
        #' values (`a,.`); the first is the indel's.
        m <- sapply(smp[match(pools, pool)], \(s) {
            x <- str_split_i(str_split_i(vcf[[s]], ":", k), ",", 1)
            suppressWarnings(as.integer(x))
        })
        if (is.null(dim(m))) m <- matrix(m, nrow = 1)
        colnames(m) <- pools
        m
    }
    #' `bcftools norm -m -any` leaves a spanning-deletion allele `*` beside
    #' an indel (`ALT = A,*`; 16% of records in the test chunk); only the
    #' indel is used.
    alts <- str_split(vcf$ALT, ",")
    stopifnot(all(lengths(alts) <= 2),
              all(map_lgl(alts, \(a) length(a) == 1 || a[2] == "*")))
    list(v = tibble(contig = vcf$`#CHROM`, pos = as.integer(vcf$POS),
                    ref = vcf$REF, alt = map_chr(alts, 1)),
         dp = get("DP"), ao = get("AO"))
}

parts <- map(chunks$chunk, \(ch) { cat(ch, "\n"); read_chunk(ch) }) |>
    compact()
v <- map(parts, "v") |> list_rbind()
dp <- do.call(rbind, map(parts, "dp"))
ao <- do.call(rbind, map(parts, "ao"))
rm(parts)
dp[is.na(dp)] <- 0L
ao[is.na(ao)] <- 0L
v <- v |> mutate(len = nchar(alt) - nchar(ref), row = row_number())
stopifnot(all(v$len != 0))

n_step <- c(records = nrow(v))
keep <- !duplicated(select(v, contig, pos, ref, alt))
n_dup <- sum(!keep)
v <- v[keep, ]; dp <- dp[keep, , drop = FALSE]; ao <- ao[keep, , drop = FALSE]
n_step["1 unique records"] <- nrow(v)


# ============================================================================*
# ---- 2. Pool masks ----
# ============================================================================*

ceil <- maxcov |>
    select(pool, contig, max_cov) |>
    pivot_wider(names_from = pool, values_from = max_cov)
cm <- as.matrix(ceil[match(v$contig, ceil$contig), pools])
#' A pool with no unmasked SNP site on a contig is masked on all of it.
n_no_ceiling <- sum(is.na(cm))
cm[is.na(cm)] <- 0
masked <- dp < min_cov | dp > cm
n_masked_share <- mean(masked)
ao[masked] <- 0L
dp[masked] <- 0L


# ============================================================================*
# ---- 3. One allele per position ----
# ============================================================================*

v <- v |>
    mutate(i = row_number(), support = rowSums(ao)) |>
    group_by(contig, pos) |>
    arrange(desc(support), abs(len), i, .by_group = TRUE) |>
    slice_head(n = 1) |>
    ungroup() |>
    arrange(i)
dp <- dp[v$i, , drop = FALSE]; ao <- ao[v$i, , drop = FALSE]
n_step["3 one allele per position"] <- nrow(v)


# ============================================================================*
# ---- 4-8. Filters ----
# ============================================================================*

#' Reference context: soft-masked bases in the REF span; homopolymer run
#' starting after the anchor base.
v <- v |>
    mutate(span = str_sub(ref_seq[contig], pos, pos + nchar(ref) - 1),
           repeat_masked = str_detect(span, "[acgt]"),
           after = toupper(str_sub(ref_seq[contig], pos + 1, pos + 60)),
           hp_run = nchar(str_extract(after, paste0("^(", str_sub(after, 1, 1),
                                                    ")+"))),
           homopolymer = hp_run >= hp_min) |>
    select(-span, -after)
stopifnot(!anyNA(v$repeat_masked), !anyNA(v$hp_run))

has <- dp > 0
pool_med <- sapply(pools, \(p) median(dp[has[, p], p]))
rel <- sweep(dp, 2, pool_med, "/")
rel[!has] <- NA
other_share <- (dp - ao) / dp
other_share[!has] <- NA

v <- v |>
    mutate(n_pools = rowSums(has),
           pools_2reads = rowSums(ao >= 2),
           mean_other = rowMeans(other_share, na.rm = TRUE),
           rel_depth = apply(rel, 1, median, na.rm = TRUE),
           f4 = !repeat_masked,
           f5 = f4 & pools_2reads >= 2,
           f6 = f5 & n_pools >= ceiling(min_prop_pools * P),
           f7 = f6 & mean_other > freq_lims[1] & mean_other < freq_lims[2],
           f8 = f7 & rel_depth >= min_rel_depth)
n_step["4 not in repeats"] <- sum(v$f4)
n_step["5 >= 2 reads in >= 2 pools"] <- sum(v$f5)
n_step[sprintf("6 data in >= %i of %i pools (mp075)",
               ceiling(min_prop_pools * P), P)] <- sum(v$f6)
n_step["7 mean non-indel share in (0.1, 0.9)"] <- sum(v$f7)
n_step["8 median relative depth >= 0.5"] <- sum(v$f8)


# ============================================================================*
# ---- 9. One record per indel (5-bp rule) ----
# ============================================================================*

cand <- v |>
    filter(f8) |>
    arrange(contig, pos) |>
    group_by(contig) |>
    mutate(cluster = cumsum(c(TRUE, diff(pos) > merge_bp))) |>
    ungroup()
greedy <- function(pos, support) {
    o <- order(-support, pos)
    kept <- integer(0)
    for (j in o) {
        if (all(abs(pos[j] - pos[kept]) > merge_bp)) kept <- c(kept, j)
    }
    seq_along(pos) %in% kept
}
cand <- cand |>
    group_by(contig, cluster) |>
    mutate(keep9 = if (n() == 1) TRUE else greedy(pos, support)) |>
    ungroup() |>
    filter(keep9) |>
    arrange(match(contig, names(ref_seq)), pos)
n_step["9 one record per indel (5 bp)"] <- nrow(cand)


# ============================================================================*
# ---- Outputs ----
# ============================================================================*

ix <- match(cand$i, v$i)
cnt_dp <- dp[ix, , drop = FALSE]
cnt_ao <- ao[ix, , drop = FALSE]
cand <- cand |>
    mutate(mean_freq = 1 - mean_other,
           len_bin = cut(abs(len), c(0, 5, 20, Inf),
                         labels = c("1-5", "6-20", ">20")))

ptmp <- tempfile()
untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s.tar.gz", tag)),
      files = sprintf("baypass-inputs_%s/tany.poolsize", tag), exdir = ptmp)
psize <- read_lines(file.path(ptmp, sprintf("baypass-inputs_%s/tany.poolsize",
                                            tag)))
stopifnot(length(str_split(str_trim(psize), "\\s+")[[1]]) == P)
write_lines(str_trim(psize), file.path(out_dir,
                                       sprintf("indels-%s.poolsize", tag)))

for (set in c("nonhp", "hp")) {
    w <- which(cand$homopolymer == (set == "hp"))
    g <- cbind(cnt_dp[w, , drop = FALSE] - cnt_ao[w, , drop = FALSE],
               cnt_ao[w, , drop = FALSE])
    g <- g[, as.vector(rbind(seq_len(P), P + seq_len(P))), drop = FALSE]
    write_lines(apply(g, 1, paste, collapse = " "),
                file.path(out_dir, sprintf("indels-%s-%s.genobaypass", tag,
                                           set)))
    cand[w, ] |>
        transmute(contig, pos, ref, alt, len, hp_run, n_pools,
                  mean_freq = round(mean_freq, 4),
                  rel_depth = round(rel_depth, 3), support) |>
        write_tsv(file.path(out_dir, sprintf("indels-%s-%s.details", tag,
                                             set)))
}

fmt_tab <- \(x) print(as.data.frame(x), row.names = FALSE)
sink(sum_file)
cat(sprintf("Indel BayPass inputs, %i pools (%s), %s (_R/indel-combine.R)\n\n",
            P, pool_set, tag))
cat("Chunks read:", nrow(chunks), "; duplicated records (same contig,",
    "position, REF, ALT) dropped:", n_dup, "\n")
cat("Pool x record cells with no SNP ceiling (contig fully masked in",
    "that pool):", n_no_ceiling, "\n")
cat(sprintf("Pool x record cells masked by depth (< %d or > SNP ceiling): %.1f%%\n\n",
            min_cov, 100 * n_masked_share))
cat("Records after each step:\n")
fmt_tab(tibble(step = names(n_step), records = unname(n_step)))
cat("\nFinal sets (homopolymer: reference run >= 8 bp after the anchor):\n")
fmt_tab(cand |> count(set = ifelse(homopolymer, "hp", "nonhp"), len_bin) |>
            pivot_wider(names_from = len_bin, values_from = n,
                        values_fill = 0) |>
            mutate(total = rowSums(across(-set))))
cat("\nDeletions vs. insertions:\n")
fmt_tab(cand |> count(set = ifelse(homopolymer, "hp", "nonhp"),
                      type = ifelse(len < 0, "deletion", "insertion")))
cat("\nMean indel frequency over pools (deciles), non-homopolymer:\n")
print(round(quantile(cand$mean_freq[!cand$homopolymer], seq(0, 1, 0.1)), 3))
cat("\nPool median DP (all records, unmasked):\n")
print(round(pool_med))
sink()
out <- read_lines(sum_file)
write_lines(str_remove(out, "\\s+$"), sum_file)

#' Archive for the cluster (`03-baypass-beta-indel.sub`; upload to
#' `/staging/l/lnell/dna/baypass/`): folder `indel-inputs_mp075/` with the
#' five files above.
make_indel_tar <- function(out_dir) {
    tmp <- tempfile()
    td <- paste0("indel-inputs_", tag)
    dir.create(file.path(tmp, td), recursive = TRUE)
    f <- c(sprintf("indels-%s-%s.%s", tag, rep(c("nonhp", "hp"), each = 2),
                   c("genobaypass", "details")),
           sprintf("indels-%s.poolsize", tag))
    stopifnot(file.copy(file.path(out_dir, f),
                        file.path(tmp, td)))
    tarf <- file.path(out_dir, paste0(td, ".tar.gz"))
    # No macOS metadata files (`._*`) in the archive:
    Sys.setenv(COPYFILE_DISABLE = "1")
    old <- setwd(tmp)
    on.exit(setwd(old))
    stopifnot(system2("tar", c("--no-mac-metadata", "--no-xattrs", "-czf",
                               shQuote(tarf), td)) == 0)
    tarf
}
make_indel_tar(out_dir)
