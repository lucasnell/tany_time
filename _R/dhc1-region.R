#'
#' Does the evidence at the Dhc1 SNP (CONTIG39:4,267,464; synonymous,
#' `_data/dhc1-checks.txt`) extend to the SNPs and indels around it?
#' Owner's request 2026-12-19; post hoc. Elevated evidence at neighbours,
#' or neighbours whose frequencies move with the focal SNP's, would fit a
#' causal variant linked to it; their absence fits a single-site effect or
#' chance, but also a causal variant within a few hundred bp (linkage in a
#' population this large decays over short distances) or one not called.
#'
#' Primary: mp075, covariate logN (= logN_larval1); mp050 and mp100 too.
#' SNPs with median relative read depth < 0.5 are dropped, as in the
#' candidate calls. The focal SNP is excluded from every statistic.
#'
#'   1. BF by distance from the focal SNP (bins 0-1, 1-5, 5-20, 20-100 kb):
#'      SNPs, mean median BF (dB), and SNPs beyond the POD null
#'      (`beyond_null` in `_data/baypass-qvalues.rds`). Null: the same
#'      statistics around 2,000 SNPs drawn at random genome-wide (same
#'      setting and covariate); reported as the percentile of the focal
#'      window's mean BF among them.
#'   2. SNPs in the Dhc1 transcript (4,260,738-4,277,422): each SNP's BF
#'      with logN.
#'   3. Pool frequencies (mp075 inputs, all three subsamples): Pearson r of
#'      each SNP within 20 kb with the focal SNP across the 17 pools, by
#'      distance; the 10 with the largest |r|.
#'   4. Indels within 20 kb (
#'      `_data/baypass-bf-indel.rds`; mp075, Ω from SNP subsample 1):
#'      median BF with logN.
#'
#' Writes `_data/dhc1-region.txt`.
#'

library(tidyverse)
source("_R/data-dir.R")
set.seed(20261219)

out <- "_data/dhc1-region.txt"
ctg <- "CONTIG39"
snp_pos <- 4267464L
gene <- c(4260738L, 4277422L)
min_rel_depth <- 0.5
n_null <- 2000
breaks <- c(0, 1e3, 5e3, 20e3, 100e3)
pools <- read_lines("_bash/samples/time-pools.txt")

q_df <- read_rds("_data/baypass-qvalues.rds") |>
    filter(covariate == "logN", rel_depth >= min_rel_depth) |>
    mutate(contig = as.character(contig), pos = as.integer(pos)) |>
    select(tag, sub, contig, pos, bf_db, beyond_null)

# ============================================================================*
# ---- 1. BF by distance ----
# ============================================================================*

#' Statistics in distance bins around a centre SNP (excluded).
bin_stats <- function(d, c_contig, c_pos) {
    d |>
        filter(contig == c_contig, pos != c_pos) |>
        mutate(dist = abs(pos - c_pos)) |>
        filter(dist <= max(breaks)) |>
        mutate(bin = cut(dist, breaks, include.lowest = TRUE,
                         labels = c("0-1 kb", "1-5 kb", "5-20 kb",
                                    "20-100 kb"))) |>
        group_by(bin, .drop = FALSE) |>
        summarize(snps = n(), mean_bf = mean(bf_db),
                  beyond = sum(beyond_null), .groups = "drop")
}

by_dist <- q_df |>
    group_by(tag) |>
    group_modify(\(d, k) {
        d <- d |> arrange(contig, pos)
        focal <- bin_stats(d, ctg, snp_pos)
        centres <- d |> slice_sample(n = n_null)
        dd <- split(d, d$contig)
        nul <- map2(centres$contig, centres$pos,
                    \(cc, pp) bin_stats(dd[[cc]], cc, pp)) |>
            list_rbind(names_to = "rep")
        nul_sum <- nul |>
            group_by(bin) |>
            summarize(null_mean_bf_median = median(mean_bf, na.rm = TRUE),
                      null_beyond_mean = mean(beyond), .groups = "drop")
        focal |>
            left_join(nul_sum, by = "bin") |>
            mutate(pctile = map2_dbl(bin, mean_bf, \(b, m) {
                v <- nul$mean_bf[nul$bin == b]
                if (is.na(m)) NA_real_ else 100 * mean(v <= m, na.rm = TRUE)
            }))
    }) |>
    ungroup()

# ============================================================================*
# ---- 2. SNPs in Dhc1 ----
# ============================================================================*

in_gene <- q_df |>
    filter(contig == ctg, pos >= gene[1], pos <= gene[2]) |>
    mutate(focal = pos == snp_pos) |>
    select(tag, pos, focal, bf_db, beyond_null) |>
    pivot_wider(names_from = tag, values_from = c(bf_db, beyond_null)) |>
    arrange(pos)

# ============================================================================*
# ---- 3. Frequency correlation with the focal SNP ----
# ============================================================================*

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
near <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    i <- which(det$contig == ctg & abs(det$pos - snp_pos) <= 20e3)
    if (length(i) == 0) return(NULL)
    g <- as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE))[i, ,
                                                                         drop = FALSE]
    a <- g[, seq(2, ncol(g), 2), drop = FALSE]
    r <- g[, seq(1, ncol(g), 2), drop = FALSE]
    tibble(sub = k, pos = as.integer(det$pos[i]),
           f = asplit(a / (a + r), 1))
}) |>
    list_rbind()
unlink(tmp, recursive = TRUE)
f_focal <- near$f[[which(near$pos == snp_pos)]]
fr <- near |>
    filter(pos != snp_pos) |>
    mutate(dist = pos - snp_pos,
           r = map_dbl(f, \(x) {
               ok <- is.finite(x) & is.finite(f_focal)
               if (sum(ok) < 10) NA_real_ else cor(x[ok], f_focal[ok])
           }),
           pools = map_int(f, \(x) sum(is.finite(x) & is.finite(f_focal)))) |>
    select(-f) |>
    left_join(q_df |> filter(tag == "mp075", contig == ctg) |>
                  select(sub, pos, bf_db),
              by = c("sub", "pos"))
fr_bins <- fr |>
    mutate(bin = cut(abs(dist), c(0, 1e3, 5e3, 20e3), include.lowest = TRUE,
                     labels = c("0-1 kb", "1-5 kb", "5-20 kb"))) |>
    group_by(bin) |>
    summarize(snps = sum(!is.na(r)), median_abs_r = median(abs(r), na.rm = TRUE),
              max_abs_r = max(abs(r), na.rm = TRUE),
              n_abs_r_ge_0.6 = sum(abs(r) >= 0.6, na.rm = TRUE),
              .groups = "drop")
#' Reference: |r| between random pairs of SNPs 1-20 kb apart elsewhere in
#' the window, to scale what |r| means with 17 noisy pools.
pairs_r <- {
    m <- near |> filter(pos != snp_pos)
    idx <- t(combn(nrow(m), 2))
    idx <- idx[abs(m$pos[idx[, 1]] - m$pos[idx[, 2]]) >= 1e3, , drop = FALSE]
    idx <- idx[sample.int(nrow(idx), min(5000, nrow(idx))), , drop = FALSE]
    map2_dbl(idx[, 1], idx[, 2], \(i, j) {
        x <- m$f[[i]]; y <- m$f[[j]]
        ok <- is.finite(x) & is.finite(y)
        if (sum(ok) < 10) NA_real_ else abs(cor(x[ok], y[ok]))
    })
}

# ============================================================================*
# ---- 4. Indels ----
# ============================================================================*

indel <- read_rds("_data/baypass-bf-indel.rds") |>
    filter(covariate == "logN", contig == ctg,
           abs(pos - snp_pos) <= 20e3) |>
    transmute(set, pos, dist = pos - snp_pos, ref, alt, n_pools,
              rel_depth = round(rel_depth, 2), bf_db = round(bf_db, 1)) |>
    arrange(desc(bf_db))
indel_all <- read_rds("_data/baypass-bf-indel.rds") |>
    filter(covariate == "logN")

# ============================================================================*
# ---- Write ----
# ============================================================================*

fmt <- \(x) mutate(x, across(where(\(v) is.double(v) && any(v != round(v),
                                                           na.rm = TRUE)),
                             \(v) signif(v, 3)))
sink(out)
cat("Evidence around the Dhc1 SNP, CONTIG39:4,267,464 (`_R/dhc1-region.R`, ",
    "2026-12-19).\nPost hoc. Covariate logN (larval abundance, pool's own ",
    "generation); SNPs with median relative depth < ", min_rel_depth,
    " dropped;\nfocal SNP excluded throughout.\n", sep = "")

cat("\n== 1. Median BF (dB) by distance from the focal SNP\n\n")
cat("mean_bf: mean of the SNPs' median BFs; beyond: SNPs beyond the POD ",
    "null.\nnull_*: around ", n_null, " random SNPs genome-wide (median of ",
    "window means; mean count beyond).\npctile: percentile of the focal ",
    "window's mean_bf among the random windows.\n\n", sep = "")
by_dist |> fmt() |> as.data.frame() |> print(row.names = FALSE)

cat("\n== 2. SNPs in the Dhc1 transcript (", gene[1], "-", gene[2],
    "), median BF (dB) with logN\n\n", sep = "")
cat("Other SNPs per setting: count, BF quantiles, number >= 10 and >= 20 dB,",
    "number beyond the null.\nGenome-wide 99th and 99.9th percentiles of",
    "BF for comparison.\n")
q_df |>
    filter(!(contig == ctg & pos == snp_pos)) |>
    mutate(in_dhc1 = contig == ctg & pos >= gene[1] & pos <= gene[2]) |>
    group_by(tag) |>
    summarize(genome_q99 = quantile(bf_db, 0.99),
              genome_q999 = quantile(bf_db, 0.999),
              snps = sum(in_dhc1),
              median = median(bf_db[in_dhc1]),
              q90 = quantile(bf_db[in_dhc1], 0.9),
              max = max(bf_db[in_dhc1]),
              n_ge_10 = sum(bf_db[in_dhc1] >= 10),
              n_ge_20 = sum(bf_db[in_dhc1] >= 20),
              beyond = sum(beyond_null[in_dhc1]), .groups = "drop") |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nSNPs in Dhc1 with BF >= 10 dB in any setting (focal marked):\n")
in_gene |>
    filter(if_any(starts_with("bf_db"), \(v) !is.na(v) & v >= 10)) |>
    select(pos, focal, starts_with("bf_db")) |>
    mutate(dist = pos - snp_pos, .after = pos,
           across(starts_with("bf_db"), \(v) round(v, 1))) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\n== 3. Pool-frequency correlation with the focal SNP",
    "(mp075, 17 pools)\n\n")
fr_bins |> fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\nReference: |r| between ", length(pairs_r), " random pairs of SNPs ",
    ">= 1 kb apart within the same 40-kb window:\nmedian ",
    sprintf("%.2f", median(pairs_r, na.rm = TRUE)), ", 95th percentile ",
    sprintf("%.2f", quantile(pairs_r, 0.95, na.rm = TRUE)), ", 99th ",
    sprintf("%.2f", quantile(pairs_r, 0.99, na.rm = TRUE)), ".\n", sep = "")
cat("\nThe 10 SNPs within 20 kb with the largest |r| (bf_db: mp075, logN;",
    "NA = dropped for depth):\n")
fr |>
    arrange(desc(abs(r))) |>
    slice_head(n = 10) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\n== 4. Indels within 20 kb, median BF (dB) with logN\n\n")
cat("Genome-wide (both indel sets): 99th percentile ",
    sprintf("%.1f", quantile(indel_all$bf_db, 0.99)), " dB, 99.9th ",
    sprintf("%.1f", quantile(indel_all$bf_db, 0.999)), " dB.\n\n", sep = "")
cat(nrow(indel), " indels within 20 kb; ",
    sum(indel$bf_db >= quantile(indel_all$bf_db, 0.99)),
    " at or above the genome-wide 99th percentile. The 10 largest:\n",
    sep = "")
indel |>
    slice_head(n = 10) |>
    mutate(across(c(ref, alt), \(v) str_trunc(v, 12))) |>
    as.data.frame() |>
    print(row.names = FALSE)
sink()
cat(readLines(out), sep = "\n")
