#'
#' Was a variant linked to the Dhc1 SNP (CONTIG39:4,267,464) removed
#' before BayPass? Owner's question, 2026-12-19: is the signal from a
#' linked variant that the filters dropped?
#'
#' Variants can be lost at two steps: SNAPE's per-pool mask (P(polymorphic)
#' < 0.9, depth out of range, repeats, within 5 bp of an indel; a masked
#' pool counts as missing) and the BayPass input filters (data in >= 75%
#' of pools for mp075; mean reference proportion in (0.1, 0.9)). A
#' near-fixed variant, one in a repeat, or one next to an indel can fail
#' the mask in many pools and so drop out.
#'
#' Data: unmasked SNAPE syncs for the 17 SN pools, CONTIG39 +/- 50 kb
#' around the SNP (`_R/dhc1-unmasked-extract.sh` →
#' `tany_dir("dhc1-unmasked")`). Alleles: A, T, C, G and deletion (the
#' sync's sixth count). Rules (set before running):
#'   - Variant site: summed over pools, the second most common allele has
#'     >= 20 reads and >= 2 reads in >= 3 pools (to exclude most
#'     sequencing errors).
#'   - Testable: >= 10 reads in >= 14 pools. r = Pearson correlation of
#'     the second allele's raw frequency with the focal SNP's raw T
#'     frequency across pools; linked if |r| >= 0.73 (the genome-wide 99th
#'     percentile for SNPs 1-20 kb apart, `_data/dhc1-haplotype.txt`).
#'   - In BayPass: position in the mp075 inputs (union of the three
#'     thinned subsamples, which together hold every kept SNP).
#'   - Depth: per pool, reads in 500-bp windows divided by the pool's
#'     median window depth over the 100 kb; r of that relative depth with
#'     the focal frequency per window (a deletion or divergent haplotype
#'     at the focal SNP's frequency would make depth track it).
#'
#' Writes `_data/dhc1-unmasked.txt`.
#'

#' Locus: `_R/locus-settings.R` (default the Dhc1 SNP; set `locus_name`
#' before sourcing for another; outputs then `_data/<name>-...`).
library(tidyverse)
source("_R/data-dir.R")
source("_R/locus-settings.R")

out <- L$out("unmasked")
ctg <- L$ctg
snp_pos <- L$pos
r_cut <- 0.73
pools <- read_lines("_bash/samples/time-pools.txt")
alleles <- c("A", "T", "C", "G", "del")

raw <- map(pools, \(p) {
    f <- tany_dir(paste0(L$name, "-unmasked"), paste0(p, ".txt.gz"))
    stopifnot(file.exists(f))
    read_tsv(f, col_names = c("contig", "pos", "ref", "counts", "snape"),
             col_types = "ciccc") |>
        mutate(pool = p)
}) |>
    list_rbind()
cnt <- str_split_fixed(raw$counts, ":", 6)
cnt <- matrix(as.integer(cnt), ncol = 6)[, c(1:4, 6)]
colnames(cnt) <- alleles
sn <- str_split_fixed(raw$snape, ":", 7)
raw <- raw |>
    select(pos, ref, pool) |>
    mutate(p_poly = suppressWarnings(as.numeric(sn[, 5])),
           depth = rowSums(cnt))
pos_levels <- sort(unique(raw$pos))
n_pos <- length(pos_levels)
#' Arrays: position x pool x allele.
pi <- match(raw$pos, pos_levels)
pj <- match(raw$pool, pools)
arr <- array(0L, c(n_pos, length(pools), length(alleles)))
for (a in seq_along(alleles)) arr[cbind(pi, pj, a)] <- cnt[, a]
dep <- apply(arr, c(1, 2), sum)

#' Focal SNP raw frequency: its second most common allele over pools
#' (T at the Dhc1 SNP, as in BayPass). Only |r| is used.
i0 <- which(pos_levels == snp_pos)
f0_allele <- order(-colSums(arr[i0, , , drop = TRUE]))[2]
f0 <- arr[i0, , f0_allele] / dep[i0, ]
stopifnot(all(is.finite(f0)))

tot <- apply(arr, c(1, 3), sum)
ord <- t(apply(tot, 1, order, decreasing = TRUE))
a1 <- ord[, 1]; a2 <- ord[, 2]
minor_tot <- tot[cbind(seq_len(n_pos), a2)]
minor_pools <- vapply(seq_len(n_pos), \(i) sum(arr[i, , a2[i]] >= 2),
                      integer(1))
var_i <- which(minor_tot >= 20 & minor_pools >= 3)

bp_pos <- local({
    tmp <- tempfile()
    untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
          exdir = tmp)
    d <- file.path(tmp, "baypass-inputs_mp075")
    x <- map(1:3, \(k) read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                                  col_names = c("contig", "pos", "ref", "alt"),
                                  col_types = "cdcc") |>
                 filter(contig == ctg) |> pull(pos)) |>
        unlist()
    unlink(tmp, recursive = TRUE)
    as.integer(x)
})

p_poly <- matrix(NA_real_, n_pos, length(pools))
p_poly[cbind(pi, pj)] <- raw$p_poly

vars <- map(var_i, \(i) {
    m <- arr[i, , a2[i]]
    dd <- dep[i, ]
    f <- ifelse(dd >= 10, m / dd, NA_real_)
    ok <- is.finite(f)
    r <- if (sum(ok) >= 14 && sd(f[ok]) > 0) cor(f[ok], f0[ok]) else NA_real_
    tibble(pos = pos_levels[i], dist = pos_levels[i] - snp_pos,
           major = alleles[a1[i]], minor = alleles[a2[i]],
           mean_minor_f = mean(f, na.rm = TRUE),
           max_minor_f = max(f, na.rm = TRUE),
           pools_10x = sum(ok),
           pools_ppoly90 = sum(p_poly[i, ] >= 0.9, na.rm = TRUE),
           in_baypass = pos_levels[i] %in% bp_pos, r = r)
}) |>
    list_rbind() |>
    mutate(linked = !is.na(r) & abs(r) >= r_cut)

#' Depth in 500-bp windows relative to each pool's median window.
win <- tibble(pos = pos_levels, w = floor((pos_levels - snp_pos) / 500)) |>
    bind_cols(as_tibble(dep, .name_repair = \(x) pools)) |>
    pivot_longer(all_of(pools), names_to = "pool", values_to = "d") |>
    group_by(w, pool) |>
    summarize(d = mean(d), .groups = "drop") |>
    group_by(pool) |>
    mutate(rel = d / median(d)) |>
    ungroup()
win_r <- win |>
    group_by(w) |>
    summarize(mean_rel = mean(rel),
              r = if (sd(rel) > 0) cor(rel[match(pools, pool)], f0) else NA,
              .groups = "drop") |>
    mutate(from_kb = w * 0.5)

# ============================================================================*
# ---- Write ----
# ============================================================================*

fmt <- \(x) mutate(x, across(where(\(v) is.double(v) && any(v != round(v),
                                                           na.rm = TRUE)),
                             \(v) signif(v, 3)))
sink(out)
cat("Variants around ", L$label, " (focal SNP ", ctg, ":", snp_pos,
    ") before SNAPE's mask and the BayPass ",
    "filters (`_R/dhc1-unmasked.R`, locus ", L$name,
    ").\nUnmasked SNAPE syncs, ",
    "17 SN pools, CONTIG39 ", min(pos_levels), "-", max(pos_levels),
    " (", n_pos, " positions). Rules in the script header.\n", sep = "")
cat("Focal SNP raw ", alleles[f0_allele], " frequency range: ", sprintf("%.2f-%.2f", min(f0),
                                                 max(f0)), ".\n", sep = "")

cat("\n== Variant sites\n\n")
vars |>
    mutate(testable = !is.na(r)) |>
    count(in_baypass, testable, linked) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nAll sites with |r| >= ", r_cut, " (focal excluded):\n", sep = "")
vars |>
    filter(linked, pos != snp_pos) |>
    arrange(desc(abs(r))) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nVariant sites NOT in the BayPass inputs, by |r| (top 15):\n")
vars |>
    filter(!in_baypass, !is.na(r)) |>
    arrange(desc(abs(r))) |>
    slice_head(n = 15) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nVariant sites not in BayPass and not testable (< 14 pools with ",
    ">= 10 reads): ", sum(!vars$in_baypass & is.na(vars$r)), "\n", sep = "")
near_untest <- vars |> filter(!in_baypass, is.na(r), abs(dist) <= 1000)
cat("Of those, within 1 kb of the focal SNP: ", nrow(near_untest), "\n",
    sep = "")
if (nrow(near_untest) > 0) {
    near_untest |> fmt() |> as.data.frame() |> print(row.names = FALSE)
}

cat("\n== Relative depth in 500-bp windows vs. focal frequency\n\n")
cat("Windows with |r| >= ", r_cut, ": ", sum(abs(win_r$r) >= r_cut,
                                               na.rm = TRUE),
    " of ", nrow(win_r), ". |r| quantiles (50/95/max): ",
    paste(sprintf("%.2f", quantile(abs(win_r$r), c(0.5, 0.95, 1),
                                   na.rm = TRUE)), collapse = " / "),
    "\n", sep = "")
cat("Windows within 5 kb of the focal SNP:\n")
win_r |>
    filter(abs(from_kb) <= 5) |>
    select(from_kb, mean_rel, r) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nWindows with mean relative depth < 0.5 or > 1.5 anywhere:\n")
win_r |>
    filter(mean_rel < 0.5 | mean_rel > 1.5) |>
    select(from_kb, mean_rel, r) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
sink()
cat(readLines(out), sep = "\n")
