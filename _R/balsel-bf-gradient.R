#'
#' Does lower local diversity go with higher BayPass BFs across the whole
#' genome, not just among the top SNPs? (Owner, 2026-12-17; follow-up to
#' `_data/balsel-test.txt`, where the top SNPs' 1-kb windows were 4-9%
#' less diverse than matched controls.) Descriptive; chosen after that
#' result.
#'
#' If the same gradient appears for every covariate, including those
#' unrelated to abundance (water temperature, δ13C, cohort), it points to
#' something general: linked selection, or BayPass's single genome-wide Ω
#' understating drift where local Ne is low. A gradient specific to the
#' abundance covariates would point to abundance.
#'
#' SNPs: mp075, median relative depth >= 0.5, with a 1-kb window θ_π in the
#' 18 spatial pools (`_data/balsel-diversity.rds`). Single-generation
#' covariates: `logN` (logN_larval1), `logN_lag1` (logN_adult1),
#' `wtemp_1`, `d13C_1`, `cohort`. Strata as in `_R/balsel-test.R`
#' (minor-allele frequency in 0.05 bins, relative-depth deciles, pools with
#' data), since frequency and depth affect both BFs and diversity.
#'
#' Per covariate:
#'   1. Share of SNPs with median BF >= 20 dB and the 99.9th percentile of
#'      BF, by decile of window θ_π (1 = least diverse).
#'   2. Within-stratum Spearman correlation of θ_π with BF, averaged over
#'      strata weighted by their SNPs. No p-values: SNPs are linked and
#'      clustered, so they aren't independent.
#'
#' Writes `_data/balsel-bf-gradient.txt`.
#'

library(tidyverse)
options(width = 140)

out_txt <- "_data/balsel-bf-gradient.txt"
min_rel_depth <- 0.5
n_pools <- 17L
covs <- c(logN = "logN_larval1", logN_lag1 = "logN_adult1",
          wtemp_1 = "wtemp_1", d13C_1 = "d13C_1", cohort = "cohort")

depth <- read_rds("_data/baypass-snp-depth.rds") |>
    filter(tag == "mp075") |>
    mutate(pos = as.integer(pos)) |>
    select(sub, contig, pos, rel_depth, missing)
freq <- read_rds("_data/balsel-snp-freq.rds") |>
    filter(tag == "mp075") |>
    select(sub, contig, pos, mean_freq)
div <- read_rds("_data/balsel-diversity.rds") |>
    filter(set == "space") |>
    mutate(pos = as.integer(pos)) |>
    select(contig, pos, theta_pi)

snps <- bind_rows(read_rds("_data/baypass-bf.rds") |> filter(tag == "mp075"),
                  read_rds("_data/baypass-bf-env.rds")) |>
    filter(covariate %in% names(covs)) |>
    mutate(contig = as.character(contig), pos = as.integer(pos)) |>
    select(covariate, sub, contig, pos, bf_db) |>
    left_join(depth, by = c("sub", "contig", "pos")) |>
    left_join(freq, by = c("sub", "contig", "pos")) |>
    filter(rel_depth >= min_rel_depth) |>
    inner_join(div, by = c("contig", "pos"))
stopifnot(!anyNA(snps$mean_freq), setequal(unique(snps$covariate), names(covs)))

#' Strata and θ_π deciles from the SNP set (the same SNPs for every
#' covariate).
strata <- snps |>
    distinct(sub, contig, pos, rel_depth, missing, mean_freq, theta_pi) |>
    mutate(maf = pmin(mean_freq, 1 - mean_freq),
           stratum = paste(cut(maf, seq(0, 0.5, 0.05), include.lowest = TRUE),
                           ntile(rel_depth, 10),
                           n_pools - missing >= n_pools - 1L),
           pi_decile = ntile(theta_pi, 10)) |>
    select(sub, contig, pos, stratum, pi_decile)
snps <- snps |>
    left_join(strata, by = c("sub", "contig", "pos")) |>
    mutate(covariate = factor(covs[covariate], levels = covs))

by_decile <- snps |>
    group_by(covariate, pi_decile) |>
    summarize(snps = n(), theta_pi = median(theta_pi),
              pct_ge20 = 100 * mean(bf_db >= 20),
              bf_q999 = quantile(bf_db, 0.999), .groups = "drop")
#' Ratio of the share >= 20 dB in the least to the most diverse decile:
ratio <- by_decile |>
    group_by(covariate) |>
    summarize(ratio_d1_d10 = pct_ge20[pi_decile == 1] /
                  pct_ge20[pi_decile == 10], .groups = "drop")
rho <- snps |>
    group_by(covariate, stratum) |>
    filter(n() >= 100) |>
    summarize(n = n(), rho = cor(theta_pi, bf_db, method = "spearman"),
              .groups = "drop") |>
    group_by(covariate) |>
    summarize(strata = n(), snps = sum(n),
              rho_weighted = weighted.mean(rho, n, na.rm = TRUE),
              strata_negative = mean(rho < 0, na.rm = TRUE),
              .groups = "drop")

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))
sink(out_txt)
cat("BayPass BF vs. local diversity, all SNPs (_R/balsel-bf-gradient.R;",
    "descriptive, chosen after\n_data/balsel-test.txt)\n\n")
cat("SNPs: mp075, relative depth >= 0.5, with 1-kb window theta_pi in the",
    "18 spatial pools:", n_distinct(snps$sub, snps$contig, snps$pos), "\n")
cat("No p-values: SNPs are linked and clustered.\n\n")
cat("== 1. Share of SNPs with median BF >= 20 dB (%) by decile of window",
    "theta_pi (1 = least diverse)\n")
by_decile |>
    select(covariate, pi_decile, pct_ge20) |>
    mutate(pct_ge20 = round(pct_ge20, 3)) |>
    pivot_wider(names_from = pi_decile, values_from = pct_ge20,
                names_prefix = "d") |>
    left_join(fmt(ratio), by = "covariate") |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nMedian theta_pi per decile:",
    paste(signif(filter(by_decile, covariate == covs[[1]])$theta_pi, 3),
          collapse = " "), "\n")
cat("\n99.9th percentile of median BF (dB) by decile\n")
by_decile |>
    select(covariate, pi_decile, bf_q999) |>
    mutate(bf_q999 = round(bf_q999, 1)) |>
    pivot_wider(names_from = pi_decile, values_from = bf_q999,
                names_prefix = "d") |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\n== 2. Within-stratum Spearman correlation of theta_pi with BF",
    "(strata: frequency x depth x\npools with data, >= 100 SNPs),",
    "weighted by SNPs\n")
rho |> fmt() |> as.data.frame() |> print(row.names = FALSE)
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
