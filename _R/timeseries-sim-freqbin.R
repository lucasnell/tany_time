#'
#' Trajectory-model simulation study: is the false-positive excess at
#' s = 0 (`_data/timeseries-sim-summary.txt`, section 5) concentrated in
#' rare SNPs, and does calibrating within frequency bins remove it?
#' (Owner, 2026-12-16.) Prompted by the null z's SD rising at low
#' minor-allele frequency (section 7).
#'
#' Per combination of true drift model, fitted drift model, and strength
#' (as `_R/timeseries-sim-summary.R`):
#'
#'   1. SNPs per frequency bin: fitted-model null (`fnull`, source of the
#'      cutoffs) and s = 0 SNPs (`fitset`, pi0 = 1 replicates).
#'   2. SD of z by bin, null and s = 0.
#'   3. False-positive rate by bin with the current cutoffs (one pair of
#'      |z| quantiles per combination, from the whole null).
#'   4. Bin cutoffs: |z| quantiles at alpha 0.01 and 0.001 from the null
#'      SNPs of the same bin; false-positive rate overall and by bin.
#'   5. Power (fixed-s cells) with the current and the bin cutoffs.
#'   6. The same as 3, by number of pools with data (n_pools), a second
#'      candidate for uneven z spread.
#'
#' Bin variable: minor-allele frequency of the SNP's true mean (a_true,
#' logit scale), the only frequency in the stage-2 outputs. On real data
#' the bin would come from the observed mean frequency; the simulated
#' a_true values were drawn from the observed means of mp075 SNPs, so
#' the bins are comparable, but a SNP's observed mean scatters around its
#' true one, which this check doesn't include.
#'
#' Reads `tany_dir("tsim", "stage2")`. Writes
#' `_data/timeseries-sim-freqbin.txt`.
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")
options(width = 120)

base <- Sys.getenv("TSIM_DIR", tany_dir("tsim"))
out_txt <- "_data/timeseries-sim-freqbin.txt"
ALPHAS <- c(0.01, 0.001)
combo_vars <- c("true_m", "fit_m", "strength")
bin_breaks <- c(0, 0.1, 0.2, 0.3, 0.5)

s2_files <- list.files(file.path(base, "stage2"), "^tsim-s2-.*\\.rds$",
                       full.names = TRUE)
stopifnot(length(s2_files) == 280)
s2 <- map(s2_files, \(f) read_rds(f)$res) |>
    list_rbind() |>
    filter(set %in% c("fnull", "fitset", "cells")) |>
    mutate(z = mean / sd,
           maf = pmin(plogis(a_true), 1 - plogis(a_true)),
           freq_bin = cut(maf, bin_breaks, include.lowest = TRUE),
           wrong = true_m != fit_m)
stopifnot(!anyNA(s2$freq_bin), !anyNA(s2$z))

fnull <- filter(s2, set == "fnull")
null0 <- filter(s2, set == "fitset", pi0 == 1)
cells <- filter(s2, set == "cells")

binom_ci <- function(x, n) {
    ci <- binom.test(x, n)$conf.int
    sprintf("%.4f-%.4f", ci[1], ci[2])
}
fmt <- \(d) d |> mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame()
pr <- \(d) print(fmt(d), row.names = FALSE)

#' Cutoffs: whole null (current) and per bin.
q_abs <- \(z, a) quantile(abs(z), 1 - a, names = FALSE)
cut_all <- fnull |>
    group_by(across(all_of(combo_vars))) |>
    summarize(c01 = q_abs(z, 0.01), c001 = q_abs(z, 0.001),
              .groups = "drop")
cut_bin <- fnull |>
    group_by(across(all_of(combo_vars)), freq_bin) |>
    summarize(null_snps = n(), b01 = q_abs(z, 0.01),
              b001 = q_abs(z, 0.001), .groups = "drop")

null0 <- null0 |>
    left_join(cut_all, by = combo_vars) |>
    left_join(select(cut_bin, -null_snps), by = c(combo_vars, "freq_bin"))
cells <- cells |>
    left_join(cut_all, by = combo_vars) |>
    left_join(select(cut_bin, -null_snps), by = c(combo_vars, "freq_bin"))

sink(out_txt)
cat("Trajectory-model simulation: false positives and power by frequency",
    "bin\n(_R/timeseries-sim-freqbin.R; bins of the minor-allele",
    "frequency of the true mean)\n")
cat("Current cutoffs: |z| quantiles of the whole fitted-model null;",
    "bin cutoffs: of the null\nSNPs in the same bin. Nominal: 0.01 and",
    "0.001.\n")

cat("\n== 1. SNPs per bin (null: 50,000 per combination; s = 0: 45,000)\n")
bind_rows(fnull |> mutate(what = "null"), null0 |> mutate(what = "s=0")) |>
    count(what, freq_bin) |>
    group_by(what) |>
    mutate(share = n / sum(n)) |>
    ungroup() |>
    mutate(n = n / 8) |>
    rename(per_combination = n) |>
    pr()

cat("\n== 2. SD of z by bin (null / s = 0), per combination\n")
bind_rows(fnull |> mutate(what = "null"), null0 |> mutate(what = "s=0")) |>
    group_by(across(all_of(combo_vars)), what, freq_bin) |>
    summarize(z_sd = sd(z), .groups = "drop") |>
    pivot_wider(names_from = freq_bin, values_from = z_sd) |>
    arrange(across(all_of(combo_vars)), what) |>
    pr()

fp_tab <- function(d, by) {
    d |>
        group_by(across(all_of(c(combo_vars, by)))) |>
        summarize(snps = n(),
                  fp01 = sum(abs(z) > c01), fp001 = sum(abs(z) > c001),
                  bfp01 = sum(abs(z) > b01), bfp001 = sum(abs(z) > b001),
                  .groups = "drop") |>
        mutate(fpr_0.01 = fp01 / snps, fpr_0.001 = fp001 / snps,
               bin_fpr_0.01 = bfp01 / snps, bin_fpr_0.001 = bfp001 / snps)
}

cat("\n== 3. False-positive rate by bin, current cutoffs\n")
fp_bin <- fp_tab(null0, "freq_bin")
fp_bin |>
    select(all_of(combo_vars), freq_bin, snps, fpr_0.01, fpr_0.001) |>
    pivot_wider(names_from = freq_bin,
                values_from = c(snps, fpr_0.01, fpr_0.001)) |>
    select(all_of(combo_vars), starts_with("fpr_0.01_"),
           starts_with("fpr_0.001_")) |>
    pr()
cat("\nPooled over the 8 combinations, by bin:\n")
fp_bin |>
    group_by(freq_bin) |>
    summarize(snps = sum(snps), fp01 = sum(fp01), fp001 = sum(fp001)) |>
    mutate(fpr_0.01 = fp01 / snps, ci_0.01 = map2_chr(fp01, snps, binom_ci),
           fpr_0.001 = fp001 / snps,
           ci_0.001 = map2_chr(fp001, snps, binom_ci)) |>
    select(-fp01, -fp001) |>
    pr()

cat("\n== 4. Bin cutoffs: false-positive rate overall (with 95% interval)",
    "and by bin\n")
cat("Null SNPs per bin and the bin cutoffs (|z|; normal 2.576, 3.291):\n")
cut_bin |>
    select(all_of(combo_vars), freq_bin, null_snps, b01, b001) |>
    pivot_wider(names_from = freq_bin,
                values_from = c(null_snps, b01, b001)) |>
    pr()
cat("\nOverall, current vs. bin cutoffs:\n")
fp_tab(null0, character()) |>
    mutate(wrong_model = true_m != fit_m,
           ci_0.01 = map2_chr(fp01, snps, binom_ci),
           ci_0.001 = map2_chr(fp001, snps, binom_ci),
           bin_ci_0.01 = map2_chr(bfp01, snps, binom_ci),
           bin_ci_0.001 = map2_chr(bfp001, snps, binom_ci)) |>
    select(all_of(combo_vars), wrong_model, fpr_0.01, ci_0.01,
           bin_fpr_0.01, bin_ci_0.01, fpr_0.001, ci_0.001, bin_fpr_0.001,
           bin_ci_0.001) |>
    pr()
cat("\nBin cutoffs, by bin:\n")
fp_bin |>
    select(all_of(combo_vars), freq_bin, bin_fpr_0.01, bin_fpr_0.001) |>
    pivot_wider(names_from = freq_bin,
                values_from = c(bin_fpr_0.01, bin_fpr_0.001)) |>
    pr()

cat("\n== 5. Power (fixed-s cells), current vs. bin cutoffs, pooled over",
    "the 8 combinations\n")
cells |>
    group_by(s_true) |>
    summarize(snps = n(),
              power_0.01 = mean(abs(z) > c01),
              bin_power_0.01 = mean(abs(z) > b01),
              power_0.001 = mean(abs(z) > c001),
              bin_power_0.001 = mean(abs(z) > b001),
              .groups = "drop") |>
    pr()
cat("\nBy bin, s = 0.02:\n")
cells |>
    filter(s_true == 0.02) |>
    group_by(freq_bin) |>
    summarize(snps = n(),
              power_0.01 = mean(abs(z) > c01),
              bin_power_0.01 = mean(abs(z) > b01),
              power_0.001 = mean(abs(z) > c001),
              bin_power_0.001 = mean(abs(z) > b001),
              .groups = "drop") |>
    pr()

cat("\n== 6. By number of pools with data (current cutoffs), pooled over",
    "the 8 combinations\n")
null0 |>
    mutate(pools = cut(n_pools, c(0, 17, 19, 20, 21))) |>
    group_by(pools) |>
    summarize(snps = n(), fp01 = sum(abs(z) > c01),
              fp001 = sum(abs(z) > c001), z_sd = sd(z),
              .groups = "drop") |>
    mutate(fpr_0.01 = fp01 / snps, ci_0.01 = map2_chr(fp01, snps, binom_ci),
           fpr_0.001 = fp001 / snps,
           ci_0.001 = map2_chr(fp001, snps, binom_ci)) |>
    select(-fp01, -fp001) |>
    pr()
cat("Null (fnull) z SD by the same groups:\n")
fnull |>
    mutate(pools = cut(n_pools, c(0, 17, 19, 20, 21))) |>
    group_by(pools) |>
    summarize(snps = n(), z_sd = sd(z), .groups = "drop") |>
    pr()
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
