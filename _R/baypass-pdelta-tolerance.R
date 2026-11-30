#'
#' How much does the real data's higher P(δ) matter for the POD null?
#' (Owner, 2026-11-26: option to add a tolerance to the P(δ) rule of
#' `_R/baypass-pdelta-check.R`, justified independently of the result.)
#'
#' Mechanism. BayPass's auxiliary-model BF (manual v3.1, §3.1.3) is
#'   BF = 10 log10[ PIP / (1 - PIP) x (1 - E(P)) / E(P) ],
#' with PIP the posterior inclusion probability of a SNP and E(P) = 0.01
#' the fixed prior mean of P. For a given SNP, PIP / (1 - PIP) is about
#' its likelihood ratio times P / (1 - P), with P the proportion of
#' associated SNPs estimated from all SNPs together (P(δ)). So a run with
#' a higher P(δ) raises every SNP's BF by about
#'   Δ = 10 log10[ odds(P_1) / odds(P_0) ] dB,   odds(p) = p / (1 - p),
#' and a null whose P(δ) is lower than the real data's has BFs about Δ
#' too low.
#'
#' Reports, per missing-data setting x covariate:
#'   1. Δ between the real P(δ) (mean of 3 subsamples x 10 runs) and the
#'      POD's (mean and maximum of 10 runs);
#'   2. a check of the mechanism within the POD: across the 10 runs of a
#'      pair, the run's BF quantiles (0.5, 0.9, 0.99, 0.999) against its
#'      predicted Δ relative to the pair's mean P(δ) (slope 1 if the
#'      mechanism holds); the 18-pool spike test gave a predicted 2.28 dB
#'      against observed shifts of 2.58 (median), 1.65 (90th), and 1.70
#'      (99th percentile) dB (`_data/baypass-pod-spike.txt`);
#'   3. what shifting the POD null up by Δ (real mean vs. POD mean) does
#'      to its tail: number of POD SNPs whose median BF is at least the
#'      null's 99.9% and 99.99% quantiles and its maximum, before and
#'      after the shift, and the ratio (the factor by which empirical
#'      p-values near those points would be too small without it).
#' Uses only P(δ) from the real runs; no real BF is read.
#'
#' Owner's decision (2026-11-26): correct the null by Δ rather than set a
#' tolerance. Step 5 of `_R/baypass-pod-threshold.R` shifts each pair's POD
#' BFs up by its Δ (real mean vs. POD mean; no shift where Δ <= 0), with
#' 2Δ as a sensitivity analysis.
#'
#' Reads `tany_dir("baypass-beta")`, `tany_dir("baypass-pod")`, and
#' `pod-null-stats.rds` (`_R/baypass-pod-stat-compare.R`). Writes
#' `_data/baypass-pdelta-tolerance.txt` and `_data/baypass-pdelta-shift.csv`
#' (per pair: P(δ) means and Δ, read by `_R/baypass-pod-threshold.R`).
#'

library(tidyverse)

source("_R/data-dir.R")

out_file <- "_data/baypass-pdelta-tolerance.txt"
sink(out_file, split = TRUE)

mp_tags <- c("mp050", "mp075", "mp100")
covariates <- c("hm_logN_6", "logN", "logN_lag1")
n_runs <- 10
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)

odds <- function(p) p / (1 - p)
shift_db <- function(p1, p0) 10 * log10(odds(p1) / odds(p0))

#' Extract one member of a tar to a temporary folder; returns its path.
untar_one <- function(tar, member) {
    tmp <- tempfile()
    untar(tar, files = member, exdir = tmp)
    file.path(tmp, member)
}

read_pdelta <- function(tar, member) {
    read_table(untar_one(tar, member), col_types = cols())$M_P
}



# =============================================================================*
# ---- P(δ) ----
# =============================================================================*


real <- crossing(tag = mp_tags, sub = 1:3, covariate = covariates,
                 run = seq_len(n_runs)) |>
    mutate(p_delta = pmap_dbl(list(tag, sub, covariate, run), \(t, k, cv, r) {
        nm <- sprintf("baypass-%s-sub%i-%s-beta0-run%i", t, k, cv, r)
        read_pdelta(tany_dir("baypass-beta", paste0(nm, ".tar")),
                    file.path(nm, sprintf("tany-%s-sub%i-%s-beta0-run%i_summary_Pdelta.out",
                                          t, k, cv, r)))
    }))
pod <- crossing(tag = mp_tags, covariate = covariates, run = seq_len(n_runs)) |>
    mutate(p_delta = pmap_dbl(list(tag, covariate, run), \(t, cv, r) {
        nm <- sprintf("baypass-pod-%s-%s-run%i", t, cv, r)
        read_pdelta(tany_dir("baypass-pod", paste0(nm, ".tar")),
                    file.path(nm, sprintf("tany-pod-%s-%s-run%i_summary_Pdelta.out",
                                          t, cv, r)))
    }))

pairs <- real |>
    group_by(tag, covariate) |>
    summarize(real_mean = mean(p_delta), .groups = "drop") |>
    left_join(pod |>
                  group_by(tag, covariate) |>
                  summarize(pod_mean = mean(p_delta), pod_max = max(p_delta),
                            .groups = "drop"),
              by = c("tag", "covariate")) |>
    mutate(delta_vs_mean = shift_db(real_mean, pod_mean),
           delta_vs_max = shift_db(real_mean, pod_max),
           delta_pod_spread = shift_db(pod_max, pod_mean))

pairs |>
    select(tag, covariate, real_mean, pod_mean, delta = delta_vs_mean) |>
    write_csv("_data/baypass-pdelta-shift.csv")

cat("== 1. Predicted shift of null BFs (dB) from the P(δ) difference\n")
cat("(delta_pod_spread: POD max vs. POD mean, i.e. run-to-run spread",
    "already in the null)\n")
pairs |>
    mutate(across(c(real_mean, pod_mean, pod_max), \(x) signif(x, 3)),
           across(starts_with("delta"), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- mechanism check within the POD ----
# =============================================================================*


read_pod_bf <- function(t, cv, r) {
    nm <- sprintf("baypass-pod-%s-%s-run%i", t, cv, r)
    fn <- untar_one(tany_dir("baypass-pod", paste0(nm, ".tar")),
                    file.path(nm, sprintf("tany-pod-%s-%s-run%i_summary_betai.out.gz",
                                          t, cv, r)))
    data.table::fread(cmd = paste0("gzip -dc '", fn, "'"),
                      select = "BF(dB)")[[1]]
}

probs <- c(0.5, 0.9, 0.99, 0.999)
run_q <- pod |>
    mutate(q = pmap(list(tag, covariate, run), \(t, cv, r) {
        bf <- read_pod_bf(t, cv, r)
        tibble(prob = probs, bf_q = unname(quantile(bf, probs)))
    })) |>
    unnest(q) |>
    group_by(tag, covariate) |>
    mutate(pred = shift_db(p_delta, mean(p_delta))) |>
    group_by(tag, covariate, prob) |>
    mutate(obs = bf_q - mean(bf_q)) |>
    ungroup()

cat("\n== 2. Mechanism check: run BF quantile minus pair mean vs. predicted",
    "shift (10 POD runs per pair)\n")
cat("Range of predicted shifts across runs within a pair (dB):",
    sprintf("%.3f-%.3f\n", min(run_q$pred), max(run_q$pred)))
cat("Pooled over the 9 pairs (slope of observed on predicted; 1 = mechanism",
    "holds):\n")
run_q |>
    group_by(prob) |>
    summarize(slope = coef(lm(obs ~ pred))[[2]],
              se = summary(lm(obs ~ pred))$coefficients[2, 2],
              r = cor(obs, pred), .groups = "drop") |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- effect on the null tail ----
# =============================================================================*


pod_null <- read_rds(tany_dir("baypass-pod", "pod-null-stats.rds"))

#' Shifted null; the ceiling still caps BF, and a SNP at the ceiling stays
#' there (its uncapped BF is unknown).
n_shifted <- function(bf, d, b) {
    s <- ifelse(bf >= bf_ceiling - 1e-6, bf, pmin(bf + d, bf_ceiling))
    sum(s >= b)
}
#' Shift by Δ, and by 2Δ as a bound: section 2's slope at the 99.9%
#' quantile is above 1 (noisy; the spike test's tail shift was below Δ).
tail_df <- pairs |>
    select(tag, covariate, delta = delta_vs_mean) |>
    mutate(x = pmap(list(tag, covariate, delta), \(t, cv, d) {
        bf <- pod_null$bf[pod_null$tag == t & pod_null$covariate == cv]
        pts <- c(q999 = unname(quantile(bf, 0.999)),
                 q9999 = unname(quantile(bf, 0.9999)), max = max(bf))
        tibble(point = names(pts), bf_db = pts,
               n_before = map_int(pts, \(b) sum(bf >= b)),
               n_after = map_int(pts, \(b) n_shifted(bf, d, b)),
               n_after_2x = map_int(pts, \(b) n_shifted(bf, 2 * d, b)))
    })) |>
    unnest(x) |>
    mutate(ratio = n_after / n_before, ratio_2x = n_after_2x / n_before)

cat("\n== 3. POD null shifted up by delta_vs_mean (and by twice that):",
    "POD SNPs at least as extreme as each point\n")
tail_df |>
    mutate(delta = round(delta, 3), bf_db = round(bf_db, 2),
           across(starts_with("ratio"), \(x) round(x, 2))) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
