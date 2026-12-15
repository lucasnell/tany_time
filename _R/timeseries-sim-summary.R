#'
#' Summary of the trajectory model's simulation study
#' (`_R/timeseries-design.md`, sections 3, 5, and 7; cluster step
#' `_bash/05-trajectory/`). Reads the stage-1 and stage-2 outputs copied
#' to `tany_dir("tsim", "stage1")` and `tany_dir("tsim", "stage2")` (or the
#' folder in the environment variable TSIM_DIR, for tests).
#'
#' Per combination of true drift model, fitted drift model, and strength:
#'
#'   1. Stage 1: recovery of e_j (median estimate / truth, 90% interval
#'      coverage) and the drift parameter; sampler diagnostics.
#'   2. Stage 2 diagnostics: fits with R-hat > 1.05 or divergences.
#'   3. s = 0 (the stage-1 SNPs of the 5 replicates with pi0 = 1): bias,
#'      SD of z = posterior mean / SD of s, 90% coverage.
#'   4. Cutoffs: two-sided quantiles of |z| at alpha = 0.01 and 0.001 from
#'      the null simulated from each stage-1 fit (set `fnull`, pooled over
#'      replicates), as on real data (design section 3).
#'   5. False-positive rate: share of the s = 0 SNPs beyond each cutoff,
#'      with a 95% binomial interval, pooled and by replicate. The pass
#'      rule (design section 5): near nominal when the fitted drift model
#'      is the wrong one.
#'   6. Fixed-s cells: bias, 90% coverage, and power at each cutoff, by s.
#'   7. Mixture (replicate 1; design section 7, items 3 and 11): z
#'      calibrated so the null's z has SD 1 (the factor is reported, also
#'      by frequency bin), `ashr` (normal mixture) fitted on the stage-1
#'      SNPs, then applied to the 20,000 `score` SNPs: estimated pi0, and
#'      local false discovery rates (lfdr) vs. the observed share of
#'      null SNPs, by lfdr bin.
#'
#' Writes `_data/timeseries-sim-summary.txt` and
#' `_data/timeseries-sim-summary.csv` (false-positive rates and power).
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")

base <- Sys.getenv("TSIM_DIR", tany_dir("tsim"))
out_txt <- Sys.getenv("TSIM_OUT_TXT", "_data/timeseries-sim-summary.txt")
out_csv <- Sys.getenv("TSIM_OUT_CSV", "_data/timeseries-sim-summary.csv")
ALPHAS <- c(0.01, 0.001)
combo_vars <- c("true_m", "fit_m", "strength")

s1_files <- list.files(file.path(base, "stage1"), "^tsim-s1-.*\\.rds$",
                       full.names = TRUE)
s2_files <- list.files(file.path(base, "stage2"), "^tsim-s2-.*\\.rds$",
                       full.names = TRUE)
#' With stage-1 outputs only, section 1 alone is written.
stopifnot(length(s1_files) > 0)

s1 <- map(s1_files, read_rds)
s2 <- map(s2_files, \(f) read_rds(f)$res) |> list_rbind()
if (nrow(s2) > 0) s2 <- mutate(s2, z = mean / sd)

binom_ci <- function(x, n) {
    ci <- binom.test(x, n)$conf.int
    sprintf("%.4f-%.4f", ci[1], ci[2])
}
fmt <- \(d) d |> mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame()

sink(out_txt)
cat("== Trajectory model simulation study:", length(s1_files),
    "stage-1 outputs,", length(s2_files), "stage-2 outputs,", nrow(s2),
    "stage-2 fits\n")
cat("Combination = true drift model, fitted drift model, strength",
    "(true drift x 1 or 10; the fitted model's prior stays at 1x).\n")



# =============================================================================*
# ---- 1. stage 1 ----
# =============================================================================*

st1 <- map(s1, \(x) {
    e <- x$shared[grepl("^e\\[", x$shared$variable), ]
    th <- x$shared[x$shared$variable == "theta", ]
    tibble(true_m = x$true_m, fit_m = x$fit_m, strength = x$strength,
           rep = x$rep, pi0 = x$pi0,
           e_ratio_median = median(e$median / x$e_true),
           e_covered = mean(e$q5 <= x$e_true & x$e_true <= e$q95),
           theta_true = x$theta_true, theta_hat = th$median,
           theta_q5 = th$q5, theta_q95 = th$q95,
           divergent = x$divergent, max_treedepth = x$max_treedepth,
           max_rhat = x$max_rhat, minutes = x$minutes)
}) |>
    list_rbind()
cat("\n== 1. Stage 1 (theta: the fitted model's drift parameter; under a",
    "wrong model it isn't comparable with the truth)\n")
st1 |>
    group_by(across(all_of(combo_vars)), pi0) |>
    summarize(fits = n(), e_ratio_median = median(e_ratio_median),
              e_covered = mean(e_covered),
              theta_true = first(theta_true),
              theta_hat_median = median(theta_hat),
              theta_hat_min = min(theta_hat), theta_hat_max = max(theta_hat),
              divergent = sum(divergent), max_rhat = max(max_rhat),
              hours_max = max(minutes) / 60, .groups = "drop") |>
    fmt() |>
    print()
cat("\nStage-1 fits with any divergence:",
    sum(st1$divergent > 0), "of", nrow(st1), "\n")
#' Fitted drift relative to the fitted model's prior center (1x value):
cat("\nFitted drift parameter / its prior center, by combination",
    "(median over replicates; 1 = the prior's center):\n")
st1 |>
    mutate(center = if_else(fit_m == "A", 1.17e-5, 1.22e-4),
           ratio = theta_hat / center,
           covered = if_else(true_m == fit_m,
                             theta_q5 <= theta_true & theta_true <= theta_q95,
                             NA)) |>
    group_by(across(all_of(combo_vars)), pi0) |>
    summarize(ratio_median = median(ratio), ratio_min = min(ratio),
              ratio_max = max(ratio),
              true_in_90 = if (all(is.na(covered))) NA_character_ else
                  paste0(sum(covered), "/", n()),
              .groups = "drop") |>
    fmt() |>
    print()

if (nrow(s2) == 0) {
    cat("\n(no stage-2 outputs yet)\n")
    sink()
    read_lines(out_txt) |>
        str_remove("[[:space:]]+$") |>
        write_lines(out_txt)
    quit(save = "no")
}



# =============================================================================*
# ---- 2. stage-2 diagnostics ----
# =============================================================================*

cat("\n== 2. Stage-2 fits with problems\n")
s2 |>
    group_by(across(all_of(combo_vars))) |>
    summarize(fits = n(), rhat_over_1.05 = sum(rhat > 1.05),
              with_divergences = sum(divergent > 0),
              treedepth_hits = sum(max_treedepth > 0),
              min_ess = min(ess_bulk), .groups = "drop") |>
    fmt() |>
    print()



# =============================================================================*
# ---- 3-6. s = 0, cutoffs, false positives, power ----
# =============================================================================*

null0 <- filter(s2, set == "fitset", pi0 == 1)
fnull <- filter(s2, set == "fnull")
cells <- filter(s2, set == "cells")

cat("\n== 3. s = 0: the stage-1 SNPs of the pi0 = 1 replicates\n")
null0 |>
    group_by(across(all_of(combo_vars))) |>
    summarize(snps = n(), reps = n_distinct(rep), bias = mean(mean),
              z_sd = sd(z), coverage_90 = mean(q5 <= 0 & 0 <= q95),
              .groups = "drop") |>
    fmt() |>
    print()

cuts <- fnull |>
    group_by(across(all_of(combo_vars))) |>
    summarize(fnull_snps = n(), fnull_z_sd = sd(z),
              cut_0.01 = quantile(abs(z), 1 - 0.01, names = FALSE),
              cut_0.001 = quantile(abs(z), 1 - 0.001, names = FALSE),
              .groups = "drop")
cat("\n== 4. Null cutoffs for |z| from the fitted-model null (normal:",
    "2.576 and 3.291)\n")
print(fmt(cuts))

fpr <- null0 |>
    inner_join(cuts, by = combo_vars) |>
    group_by(across(all_of(combo_vars))) |>
    summarize(snps = n(),
              fp_0.01 = sum(abs(z) > first(cut_0.01)),
              fp_0.001 = sum(abs(z) > first(cut_0.001)),
              .groups = "drop") |>
    mutate(fpr_0.01 = fp_0.01 / snps, ci_0.01 = map2_chr(fp_0.01, snps, binom_ci),
           fpr_0.001 = fp_0.001 / snps,
           ci_0.001 = map2_chr(fp_0.001, snps, binom_ci),
           wrong_model = true_m != fit_m)
cat("\n== 5. False-positive rate at s = 0 (pass rule: near nominal when",
    "wrong_model is TRUE)\n")
fpr |>
    select(all_of(combo_vars), wrong_model, snps, fpr_0.01, ci_0.01,
           fpr_0.001, ci_0.001) |>
    fmt() |>
    print()
cat("\nBy replicate (each with its own stage-1 fit):\n")
null0 |>
    inner_join(cuts, by = combo_vars) |>
    group_by(across(all_of(combo_vars)), rep) |>
    summarize(fpr_0.01 = mean(abs(z) > first(cut_0.01)),
              fpr_0.001 = mean(abs(z) > first(cut_0.001)),
              .groups = "drop") |>
    pivot_wider(names_from = rep, values_from = c(fpr_0.01, fpr_0.001)) |>
    fmt() |>
    print()

pow <- cells |>
    inner_join(cuts, by = combo_vars) |>
    group_by(across(all_of(combo_vars)), s_true) |>
    summarize(snps = n(), bias = mean(mean - s_true),
              coverage_90 = mean(q5 <= s_true & s_true <= q95),
              power_0.01 = mean(abs(z) > first(cut_0.01)),
              power_0.001 = mean(abs(z) > first(cut_0.001)),
              .groups = "drop")
cat("\n== 6. Fixed-s cells: bias, coverage, power\n")
print(fmt(pow))

bind_rows(fpr |> transmute(across(all_of(combo_vars)), s_true = 0,
                           snps, rate_0.01 = fpr_0.01,
                           rate_0.001 = fpr_0.001),
          pow |> transmute(across(all_of(combo_vars)), s_true, snps,
                           rate_0.01 = power_0.01,
                           rate_0.001 = power_0.001)) |>
    write_csv(out_csv)



# =============================================================================*
# ---- 7. mixture ----
# =============================================================================*

cat("\n== 7. Mixture (replicate 1): ashr on the stage-1 SNPs, applied to",
    "the score SNPs\n")
#' Calibration factor: SD of z in the fitted-model null, overall and by
#' bin of the SNP's true mean frequency (a_true on the logit scale).
calib <- fnull |>
    mutate(freq_bin = cut(pmin(plogis(a_true), 1 - plogis(a_true)),
                          c(0, 0.1, 0.2, 0.3, 0.5), include.lowest = TRUE))
cat("SD of null z by minor-allele frequency bin (calibration factors):\n")
calib |>
    group_by(across(all_of(combo_vars)), freq_bin) |>
    summarize(z_sd = sd(z), .groups = "drop") |>
    pivot_wider(names_from = freq_bin, values_from = z_sd) |>
    fmt() |>
    print()

mix <- s2 |>
    filter(rep == 1, set %in% c("fitset", "score")) |>
    group_by(across(all_of(combo_vars)), pi0) |>
    group_split() |>
    map(\(d) {
        key <- d[1, c(combo_vars, "pi0")]
        f <- filter(cuts, true_m == key$true_m, fit_m == key$fit_m,
                    strength == key$strength)$fnull_z_sd
        if (length(f) == 0) f <- 1
        fit_d <- filter(d, set == "fitset")
        sc_d <- filter(d, set == "score")
        if (nrow(fit_d) < 10 || nrow(sc_d) < 10) return(NULL)
        a <- ashr::ash(fit_d$mean, fit_d$sd * f, mixcompdist = "normal")
        b <- ashr::ash(sc_d$mean, sc_d$sd * f, g = ashr::get_fitted_g(a),
                       fixg = TRUE)
        lf <- ashr::get_lfdr(b)
        bins <- tibble(lfdr = lf, null = sc_d$s_true == 0) |>
            mutate(bin = cut(lfdr, c(0, 0.05, 0.2, 0.5, 0.8, 1),
                             include.lowest = TRUE)) |>
            group_by(bin) |>
            summarize(snps = n(), mean_lfdr = mean(lfdr),
                      share_null = mean(null), .groups = "drop")
        list(summary = key |>
                 mutate(calib_factor = f, pi0_hat = ashr::get_pi0(a),
                        score_snps = nrow(sc_d),
                        score_true_nonnull = sum(sc_d$s_true != 0),
                        called_lfdr_0.05 = sum(lf <= 0.05),
                        false_calls_lfdr_0.05 = sum(lf <= 0.05 &
                                                        sc_d$s_true == 0)),
             bins = bind_cols(key, bins))
    }) |>
    compact()
if (length(mix) > 0) {
    print(fmt(list_rbind(map(mix, "summary"))))
    cat("\nCalibration of lfdr: mean lfdr vs. observed share of null SNPs,",
        "by lfdr bin (score SNPs)\n")
    print(fmt(list_rbind(map(mix, "bins"))))
} else {
    cat("(no replicate-1 fitset and score outputs yet)\n")
}
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
