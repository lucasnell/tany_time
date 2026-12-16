#'
#' Trajectory-model simulation: are the mixture (`ashr`) problems in
#' `_data/timeseries-sim-summary.txt` (section 7: pi0 estimated 0.91-0.99
#' when it is 1; no calls at lfdr <= 0.05 when 1% of SNPs are selected)
#' only the null being too narrow? (Owner, 2026-12-16.)
#'
#' Diagnostic, not a fix: the posterior SDs of s are scaled by the SD of
#' z among the s = 0 SNPs simulated under the true model (the stage-1
#' SNPs of the 5 pi0 = 1 replicates), which real data can't provide.
#' If pi0 then comes out near 1 under the null, the mixture's problems
#' come from the null's width; if not, from `ashr` itself.
#'
#' Scalings of the SD of s, per combination of true drift model, fitted
#' drift model, and strength (as section 7, replicate 1: `ashr` fitted on
#' the stage-1 SNPs, applied to the 20,000 `score` SNPs):
#'   none        1
#'   null        SD of z in the fitted-model null (current method)
#'   true        SD of z at s = 0, true model (one factor)
#'   true_bin    the same per bin of minor-allele frequency (of a_true)
#'
#' Reads `tany_dir("tsim", "stage2")`. Writes
#' `_data/timeseries-sim-ashr-check.txt`.
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")
options(width = 120)

base <- Sys.getenv("TSIM_DIR", tany_dir("tsim"))
out_txt <- "_data/timeseries-sim-ashr-check.txt"
combo_vars <- c("true_m", "fit_m", "strength")
bin_breaks <- c(0, 0.1, 0.2, 0.3, 0.5)

s2_files <- list.files(file.path(base, "stage2"), "^tsim-s2-.*\\.rds$",
                       full.names = TRUE)
stopifnot(length(s2_files) == 280)
s2 <- map(s2_files, \(f) read_rds(f)$res) |>
    list_rbind() |>
    filter(set %in% c("fnull", "fitset", "score")) |>
    mutate(z = mean / sd,
           maf = pmin(plogis(a_true), 1 - plogis(a_true)),
           freq_bin = cut(maf, bin_breaks, include.lowest = TRUE))

f_null <- s2 |>
    filter(set == "fnull") |>
    group_by(across(all_of(combo_vars))) |>
    summarize(f_null = sd(z), .groups = "drop")
null0 <- filter(s2, set == "fitset", pi0 == 1)
f_true <- null0 |>
    group_by(across(all_of(combo_vars))) |>
    summarize(f_true = sd(z), .groups = "drop")
f_true_bin <- null0 |>
    group_by(across(all_of(combo_vars)), freq_bin) |>
    summarize(f_true_bin = sd(z), .groups = "drop")

d1 <- s2 |>
    filter(rep == 1, set %in% c("fitset", "score")) |>
    left_join(f_null, by = combo_vars) |>
    left_join(f_true, by = combo_vars) |>
    left_join(f_true_bin, by = c(combo_vars, "freq_bin")) |>
    mutate(f_none = 1)
stopifnot(!anyNA(d1$f_true_bin))

scalings <- c(none = "f_none", null = "f_null", true = "f_true",
              true_bin = "f_true_bin")

run_ash <- function(d, fcol) {
    fit_d <- filter(d, set == "fitset")
    sc_d <- filter(d, set == "score")
    a <- ashr::ash(fit_d$mean, fit_d$sd * fit_d[[fcol]],
                   mixcompdist = "normal")
    b <- ashr::ash(sc_d$mean, sc_d$sd * sc_d[[fcol]],
                   g = ashr::get_fitted_g(a), fixg = TRUE)
    lf <- ashr::get_lfdr(b)
    null <- sc_d$s_true == 0
    list(summary = tibble(pi0_hat = ashr::get_pi0(a),
                          true_nonnull = sum(!null),
                          called_0.05 = sum(lf <= 0.05),
                          false_0.05 = sum(lf <= 0.05 & null),
                          called_0.2 = sum(lf <= 0.2),
                          false_0.2 = sum(lf <= 0.2 & null),
                          min_lfdr = min(lf)),
         bins = tibble(lfdr = lf, null = null) |>
             mutate(bin = cut(lfdr, c(0, 0.05, 0.2, 0.5, 0.8, 1),
                              include.lowest = TRUE)) |>
             group_by(bin) |>
             summarize(snps = n(), mean_lfdr = mean(lfdr),
                       share_null = mean(null), .groups = "drop"))
}

res <- d1 |>
    group_by(across(all_of(combo_vars)), pi0) |>
    group_split() |>
    map(\(d) {
        key <- d[1, c(combo_vars, "pi0")]
        map(names(scalings), \(sc) {
            r <- run_ash(d, scalings[[sc]])
            list(summary = bind_cols(key, scaling = sc, r$summary),
                 bins = bind_cols(key, scaling = sc, r$bins))
        })
    }) |>
    list_flatten()
summ <- list_rbind(map(res, "summary")) |>
    mutate(scaling = factor(scaling, levels = names(scalings)))
bins <- list_rbind(map(res, "bins")) |>
    mutate(scaling = factor(scaling, levels = names(scalings)))

fmt <- \(d) d |> mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame()
pr <- \(d) print(fmt(d), row.names = FALSE)

sink(out_txt)
cat("Trajectory-model simulation: ashr with the null's SD vs. the true",
    "s = 0 SD\n(_R/timeseries-sim-ashr-check.R; replicate 1; diagnostic:",
    "the true SD isn't available on real data)\n")
cat("Scalings of the SD of s: none = 1; null = SD of z in the",
    "fitted-model null (current);\ntrue = SD of z at s = 0 under the true",
    "model; true_bin = the same per minor-allele\nfrequency bin.\n")
cat("\n== 1. Scaling factors\n")
f_null |>
    left_join(f_true, by = combo_vars) |>
    left_join(f_true_bin |>
                  pivot_wider(names_from = freq_bin, values_from = f_true_bin,
                              names_prefix = "true_bin_"),
              by = combo_vars) |>
    pr()
cat("\n== 2. pi0 estimate, by scaling (columns), per combination and true",
    "pi0\n")
summ |>
    select(all_of(combo_vars), pi0, scaling, pi0_hat) |>
    pivot_wider(names_from = scaling, values_from = pi0_hat) |>
    pr()
cat("\nMedian pi0 estimate over the 8 combinations:\n")
summ |>
    group_by(pi0, scaling) |>
    summarize(median = median(pi0_hat), min = min(pi0_hat),
              max = max(pi0_hat), .groups = "drop") |>
    pr()
cat("\n== 3. Calls (score SNPs, 20,000 per row): called and false at lfdr",
    "<= 0.05 and <= 0.2\n")
summ |>
    select(all_of(combo_vars), pi0, scaling, true_nonnull, called_0.05,
           false_0.05, called_0.2, false_0.2, min_lfdr) |>
    arrange(pi0, across(all_of(combo_vars)), scaling) |>
    pr()
cat("\n== 4. lfdr calibration, pooled over combinations: mean lfdr vs.",
    "observed share of null SNPs\n")
bins |>
    group_by(pi0, scaling, bin) |>
    summarize(mean_lfdr = weighted.mean(mean_lfdr, snps),
              share_null = weighted.mean(share_null, snps),
              snps = sum(snps), .groups = "drop") |>
    arrange(pi0, scaling, bin) |>
    pr()
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
