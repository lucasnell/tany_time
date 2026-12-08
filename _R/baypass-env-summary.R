#'
#' Median Bayes factors for the BayPass covariates timed by mechanism
#' (`_R/env-design.md`, section 6; mp075, 2026-12). No PODs were run for
#' these covariates, so nothing here is called beyond the null, and BFs
#' are not compared across covariates as evidence for one mechanism over
#' another. For context, the 2026-11 covariates (`hm_logN_6`, `logN` =
#' larval abundance at w = 1, `logN_lag1` = adult abundance at w = 1) are
#' shown beside them, with their POD null percentiles.
#'
#' Inputs: `_data/baypass-bf-env.rds` and `_data/baypass-bf.rds` (median
#' over 10 runs per SNP; `_R/baypass-read-bf.R`), `_data/baypass-snp-
#' depth.rds` (relative depth), the POD null statistics and depths in
#' `tany_dir("baypass-pod")`, and `_data/beyond-null-regions.csv`.
#' SNPs with median relative depth < 0.5 are dropped from real and POD
#' data alike (owner, 2026-12-01).
#'
#' Outputs:
#'   _data/baypass-env-summary.txt      distributions, top regions, and
#'                                      the beyond-null regions' BFs
#'   _data/baypass-env-top-regions.csv  top 10 regions per covariate
#'   _data/baypass-env-beyond-null.csv  max BF per beyond-null region and
#'                                      covariate
#'

library(tidyverse)

source("_R/data-dir.R")

tag <- "mp075"
min_rel_depth <- 0.5
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)
old_covs <- c("hm_logN_6", "logN", "logN_lag1")
new_covs <- c("logN_adult6", "logN_larval6", "wtemp_1", "wtemp_6",
              "d13C_1", "d13C_6", "cohort")
cov_levels <- c(old_covs, new_covs)
#' Labels: mechanism and window (`_R/env-design.md`, section 3).
cov_labels <- c(hm_logN_6 = "abundance, harmonic mean t-6..t-1 (2026-11)",
                logN = "abundance, larval, w = 1",
                logN_lag1 = "abundance, adult, w = 1",
                logN_adult6 = "abundance, adult, w = 6",
                logN_larval6 = "abundance, larval, w = 6",
                wtemp_1 = "water temperature, w = 1",
                wtemp_6 = "water temperature, w = 6",
                d13C_1 = "d13C, w = 1 (16 pools)",
                d13C_6 = "d13C, w = 6",
                cohort = "cohort (b vs. a)")

snp_depth <- read_rds("_data/baypass-snp-depth.rds") |>
    filter(tag == !!tag) |>
    select(sub, contig, pos, rel_depth)

bf_df <- bind_rows(read_rds("_data/baypass-bf.rds") |>
                       filter(tag == !!tag),
                   read_rds("_data/baypass-bf-env.rds")) |>
    mutate(contig = as.character(contig)) |>
    left_join(snp_depth, by = c("sub", "contig", "pos"))
stopifnot(!anyNA(bf_df$rel_depth),
          setequal(unique(bf_df$covariate), cov_levels),
          all(count(bf_df, covariate)$n == 964052))
n_all <- n_distinct(bf_df$sub, bf_df$mrk)
bf_df <- bf_df |>
    filter(rel_depth >= min_rel_depth) |>
    mutate(covariate = factor(covariate, levels = cov_levels),
           contig = factor(contig, levels = paste0("CONTIG", 1:45)))

#' POD null (2026-11 covariates only), same depth filter:
pod_depth <- read_rds(tany_dir("baypass-pod", "pod-rel-depth.rds"))
pod_null <- read_rds(tany_dir("baypass-pod", "pod-null-stats.rds")) |>
    filter(tag == !!tag) |>
    group_by(covariate) |>
    mutate(rel_depth = pod_depth$rel_depth[pod_depth$tag == !!tag]) |>
    ungroup() |>
    filter(rel_depth >= min_rel_depth)

qs <- c(0.5, 0.99, 0.999, 0.9999)
dist_of <- function(x) {
    tibble(snps = length(x),
           q50 = quantile(x, qs[1]), q99 = quantile(x, qs[2]),
           q999 = quantile(x, qs[3]), q9999 = quantile(x, qs[4]),
           max = max(x), n_ge20 = sum(x >= 20), n_ge30 = sum(x >= 30))
}
dist_tab <- bf_df |>
    group_by(covariate) |>
    reframe(dist_of(bf_db),
            n_ceiling = sum(n_runs_ceiling == n_runs))
pod_tab <- pod_null |>
    mutate(covariate = factor(covariate, levels = cov_levels)) |>
    group_by(covariate) |>
    reframe(dist_of(bf))

#' Top regions per covariate: the 50 SNPs with the highest median BF (ties
#' by z), merged into regions when within 1,000 bp on a contig; the 10
#' regions with the highest BF are listed.
top_regions <- bf_df |>
    group_by(covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    arrange(contig, pos, .by_group = TRUE) |>
    mutate(region = cumsum(contig != lag(contig, default = first(contig)) |
                               pos - lag(pos, default = first(pos)) > 1000 |
                               row_number() == 1)) |>
    group_by(covariate, region) |>
    summarize(contig = first(contig), from = min(pos), to = max(pos),
              snps = n(), max_bf = max(bf_db), max_z = max(z),
              min_rel_depth = min(rel_depth), .groups = "drop_last") |>
    arrange(desc(max_bf), desc(max_z), .by_group = TRUE) |>
    slice_head(n = 10) |>
    mutate(rank = row_number()) |>
    ungroup() |>
    select(covariate, rank, contig, from, to, snps, max_bf, max_z,
           min_rel_depth)

#' The 16 regions beyond the null in the 2026-11 runs: max median BF over
#' their mp075 SNPs (passing the depth filter) for every covariate.
bn <- read_csv("_data/beyond-null-regions.csv", show_col_types = FALSE) |>
    select(region, contig, from, to, beyond_in)
bn_tab <- bn |>
    mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    inner_join(select(bf_df, covariate, contig, pos, bf_db), by = "contig",
               relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    group_by(region, covariate) |>
    summarize(snps = n(), max_bf = max(bf_db), .groups = "drop") |>
    complete(region = bn$region, covariate,
             fill = list(snps = 0L)) |>
    filter(!is.na(covariate))
bn_wide <- bn_tab |>
    select(region, covariate, max_bf) |>
    pivot_wider(names_from = covariate, values_from = max_bf) |>
    left_join(bn_tab |> group_by(region) |>
                  summarize(snps_mp075 = max(snps)), by = "region") |>
    left_join(select(bn, region, beyond_in), by = "region") |>
    arrange(match(region, bn$region)) |>
    select(region, beyond_in, snps_mp075, all_of(cov_levels))

write_csv(top_regions, "_data/baypass-env-top-regions.csv")
write_csv(bn_wide, "_data/baypass-env-beyond-null.csv")

fmt <- \(d) mutate(d, across(where(is.double), \(x) round(x, 2)))
pr <- \(d) print(as.data.frame(fmt(d)), row.names = FALSE)

sink("_data/baypass-env-summary.txt")
cat("BayPass median BFs (dB), covariates timed by mechanism, mp075",
    "(_R/baypass-env-summary.R)\n\n")
cat("Uncalibrated: no PODs for the 2026-12 covariates, so no SNP is",
    "called beyond the\nnull and BFs are not compared across covariates",
    "as evidence for a mechanism\n(_R/env-design.md, section 6).",
    paste0("Depth filter: median relative depth >= ", min_rel_depth, "\n"))
cat("SNPs:", n_all, "before the filter,",
    n_distinct(bf_df$sub, bf_df$mrk), "after.\n\n")
cat("Covariates:\n")
cat(paste0("  ", format(cov_levels), "  ", cov_labels[cov_levels]),
    sep = "\n")
cat("\n== 1. Distribution of median BF per SNP (n_ceiling: all 10 runs at",
    "the ceiling,", round(bf_ceiling, 2), "dB)\n")
pr(dist_tab)
cat("\nPOD null of the 2026-11 covariates (400,000 simulated SNPs before",
    "the depth filter),\nfor context only; the null differs by",
    "covariate:\n")
pr(pod_tab)
#' For the 2026-11 covariates only, the POD's tail counts scaled to the
#' real number of SNPs: what the null alone would give.
cat("\n2026-11 covariates, SNPs >= 20 and >= 30 dB: real vs. expected under",
    "their POD null\n(POD count x real SNPs / POD SNPs):\n")
dist_tab |>
    filter(covariate %in% old_covs) |>
    select(covariate, snps, n_ge20, n_ge30) |>
    left_join(pod_tab |> select(covariate, pod_snps = snps,
                                pod_ge20 = n_ge20, pod_ge30 = n_ge30),
              by = "covariate") |>
    mutate(exp_ge20 = pod_ge20 * snps / pod_snps,
           exp_ge30 = pod_ge30 * snps / pod_snps) |>
    select(covariate, n_ge20, exp_ge20, n_ge30, exp_ge30) |>
    pr()
cat("\n== 2. Top 10 regions per covariate (top 50 SNPs merged within",
    "1,000 bp)\n")
for (cv in cov_levels) {
    cat("\n", cv, ": ", cov_labels[[cv]], "\n", sep = "")
    pr(filter(top_regions, covariate == cv) |> select(-covariate))
}
cat("\n== 3. Regions beyond the null in the 2026-11 runs: max median BF",
    "over their mp075 SNPs\n(NA: no mp075 SNP passing the depth filter)\n")
pr(select(bn_wide, region, snps_mp075, all_of(old_covs)))
cat("\n")
pr(select(bn_wide, region, all_of(new_covs[1:4])))
cat("\n")
pr(select(bn_wide, region, all_of(new_covs[5:7])))
sink()
