#'
#' Median Bayes factors for the indel BayPass runs (`_R/indel-design.md`,
#' step 3; `_bash/03-select-time/03-baypass-beta-indel`, 2026-12): two
#' sets (homopolymer, `hp`; non-homopolymer, `nonhp`), mp075, Ω fixed from
#' SNP mp075 subsample 1, the five single-generation covariates, 10 runs
#' each (Ising beta = 0). No indel PODs exist (`_bash/RERUN-CHECKLIST.md`,
#' M3), so nothing here is called beyond a null; SNP BFs for the same
#' covariates are shown beside them for context only, since indels differ
#' from SNPs in depth, frequency spectrum, and error profile.
#'
#' Covariate names: `logN` = `logN_larval1` and `logN_lag1` =
#' `logN_adult1` (2026-12 convention; BayPass file names unchanged).
#'
#' Inputs: the 100 job archives in `tany_dir("baypass-beta")` (each holds
#' `_summary_betai.out.gz`, `_summary_Pdelta.out`, and the set's
#' `.details`: one row per indel, in BayPass marker order); for the SNP
#' comparison, `_data/baypass-bf.rds`, `_data/baypass-bf-env.rds`, and
#' `_data/baypass-snp-depth.rds` (`_R/baypass-read-bf.R`,
#' `_R/baypass-snp-depth.R`), and `_data/beyond-null-regions.csv`.
#' The indels already passed the depth filter (median relative depth
#' >= 0.5) in `_R/indel-combine.R`; SNPs get the same filter here.
#'
#' Outputs:
#'   _data/baypass-bf-indel.rds          per indel x covariate: median
#'                                        over runs of BF (dB), z, M_Beta
#'                                        (git-ignored)
#'   _data/baypass-indel-summary.txt      run checks, distributions (also
#'                                        by length), top regions, and the
#'                                        SNP beyond-null regions
#'   _data/baypass-indel-top-regions.csv  top 10 regions per set and
#'                                        covariate
#'
#' Run from the repo root: `Rscript _R/baypass-indel-bf.R`
#'

library(tidyverse)
options(width = 120)

source("_R/data-dir.R")

beta_dir <- tany_dir("baypass-beta")
sets <- c("hp", "nonhp")
covariates <- c("logN", "logN_lag1", "wtemp_1", "d13C_1", "cohort")
cov_labels <- c(logN = "logN_larval1: abundance, larval, w = 1",
                logN_lag1 = "logN_adult1: abundance, adult, w = 1",
                wtemp_1 = "water temperature, w = 1",
                d13C_1 = "d13C, w = 1 (16 pools)",
                cohort = "cohort (b vs. a)")
n_runs <- 10
min_rel_depth <- 0.5
#' Largest possible BF (as `_R/baypass-read-bf.R`): 59.96 dB.
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)
#' Indel length classes of `_R/indel-design.md`, step 6.
len_class <- \(len) cut(abs(len), c(0, 5, 20, Inf),
                        labels = c("1-5", "6-20", ">20"))



# =============================================================================*
# Reading baypass output ----
# =============================================================================*

job_df <- crossing(set = sets, covariate = covariates, run = 1:n_runs) |>
    mutate(name = sprintf("baypass-mp075-indel-%s-%s-beta0-run%i", set,
                          covariate, run),
           file = file.path(beta_dir, paste0(name, ".tar")),
           found = file.exists(file))
cat(sprintf("Indel BayPass outputs found: %i of %i\n", sum(job_df$found),
            nrow(job_df)))
stopifnot(all(job_df$found))

#' Extract one member of a job's tar to a temporary folder; returns its path.
untar_one <- function(name, member) {
    tmp <- tempfile()
    untar(file.path(beta_dir, paste0(name, ".tar")),
          files = file.path(name, member), exdir = tmp)
    file.path(tmp, name, member)
}
prefix <- \(name) str_remove(name, "^baypass-") |> paste0("tany-", x = _)

read_details <- function(name, set) {
    untar_one(name, sprintf("indels-mp075-%s.details", set)) |>
        read_tsv(col_types = "cicciiiddi", progress = FALSE) |>
        mutate(mrk = row_number(), .before = 1)
}
read_betai <- function(name) {
    untar_one(name, paste0(prefix(name), "_summary_betai.out.gz")) |>
        read_table(col_types = "iidddd", skip = 1,
                   col_names = c("cov", "mrk", "m_beta", "sd_beta",
                                 "pip", "bf_db"),
                   progress = FALSE) |>
        mutate(z = ifelse(sd_beta > 0, abs(m_beta) / sd_beta, 0))
}
read_pdelta <- function(name) {
    untar_one(name, paste0(prefix(name), "_summary_Pdelta.out")) |>
        read_table(col_types = "idd", skip = 1,
                   col_names = c("cov", "m_p", "sd_p"), progress = FALSE)
}

details <- map(sets, \(s) {
    d <- map(filter(job_df, set == s)$name,
             \(n) read_details(n, s))
    # Every job of a set has the same indels:
    stopifnot(all(map_lgl(d, \(x) identical(x, d[[1]]))))
    mutate(d[[1]], set = s, .before = 1)
}) |>
    list_rbind()

#' Per run: P(δ) and the count of indels >= 20 dB, to see agreement among
#' runs; per indel: medians over the 10 runs.
run_stats <- list()
bf_df <- job_df |>
    group_by(set, covariate) |>
    group_split() |>
    map(\(jd) {
        runs <- map(seq_len(nrow(jd)), \(i) {
            read_betai(jd$name[[i]]) |> mutate(run = jd$run[[i]])
        }) |>
            list_rbind()
        n_mrk <- sum(details$set == jd$set[[1]])
        stopifnot(all(count(runs, run)$n == n_mrk))
        run_stats[[length(run_stats) + 1]] <<- runs |>
            group_by(run) |>
            summarize(n_ge20 = sum(bf_db >= 20), .groups = "drop") |>
            left_join(map(seq_len(nrow(jd)), \(i) {
                read_pdelta(jd$name[[i]]) |>
                    transmute(run = jd$run[[i]], p_delta = m_p)
            }) |> list_rbind(), by = "run") |>
            mutate(set = jd$set[[1]], covariate = jd$covariate[[1]])
        runs |>
            group_by(mrk) |>
            #' Counts over runs first (`summarize()` evaluates in order).
            summarize(n_runs = n(),
                      n_runs_30 = sum(bf_db >= 30),
                      n_runs_ceiling = sum(bf_db >= bf_ceiling - 1e-3),
                      bf_db = median(bf_db),
                      z = median(z),
                      m_beta = median(m_beta),
                      .groups = "drop") |>
            mutate(set = jd$set[[1]], covariate = jd$covariate[[1]])
    }) |>
    list_rbind() |>
    left_join(details, by = c("set", "mrk")) |>
    mutate(covariate = factor(covariate, levels = covariates),
           contig = factor(contig, levels = paste0("CONTIG", 1:45)),
           len_class = len_class(len)) |>
    select(set, covariate, mrk, contig, pos, ref, alt, len, len_class,
           everything()) |>
    arrange(set, covariate, contig, pos)
stopifnot(!anyNA(bf_df$contig), !anyNA(bf_df$bf_db))
run_stats <- list_rbind(run_stats)

write_rds(bf_df, "_data/baypass-bf-indel.rds", compress = "gz")



# =============================================================================*
# SNPs, same covariates ----
# =============================================================================*

snp_depth <- read_rds("_data/baypass-snp-depth.rds") |>
    filter(tag == "mp075") |>
    select(sub, contig, pos, rel_depth)
snp_df <- bind_rows(read_rds("_data/baypass-bf.rds") |>
                        filter(tag == "mp075"),
                    read_rds("_data/baypass-bf-env.rds")) |>
    filter(covariate %in% covariates) |>
    mutate(contig = as.character(contig)) |>
    left_join(snp_depth, by = c("sub", "contig", "pos"))
stopifnot(!anyNA(snp_df$rel_depth),
          setequal(unique(snp_df$covariate), covariates))
snp_df <- snp_df |>
    filter(rel_depth >= min_rel_depth) |>
    mutate(covariate = factor(covariate, levels = covariates),
           contig = factor(contig, levels = paste0("CONTIG", 1:45)))



# =============================================================================*
# Summaries ----
# =============================================================================*

qs <- c(0.5, 0.99, 0.999, 0.9999)
dist_of <- function(x) {
    tibble(n = length(x),
           q50 = quantile(x, qs[1]), q99 = quantile(x, qs[2]),
           q999 = quantile(x, qs[3]), q9999 = quantile(x, qs[4]),
           max = max(x), n_ge20 = sum(x >= 20), n_ge30 = sum(x >= 30),
           pct_ge20 = 100 * mean(x >= 20))
}
dist_tab <- bind_rows(
    bf_df |>
        group_by(covariate, set) |>
        reframe(dist_of(bf_db), n_ceiling = sum(n_runs_ceiling == n_runs)),
    snp_df |>
        group_by(covariate) |>
        reframe(dist_of(bf_db), n_ceiling = sum(n_runs_ceiling == n_runs)) |>
        mutate(set = "SNP")) |>
    mutate(set = factor(set, levels = c("nonhp", "hp", "SNP"))) |>
    arrange(covariate, set)

len_tab <- bf_df |>
    group_by(set, covariate, len_class) |>
    reframe(dist_of(bf_db)) |>
    select(set, covariate, len_class, n, q50, q99, max, n_ge20, pct_ge20)

run_tab <- run_stats |>
    group_by(set, covariate) |>
    summarize(p_delta_mean = mean(p_delta),
              p_delta_min = min(p_delta), p_delta_max = max(p_delta),
              ge20_min = min(n_ge20), ge20_max = max(n_ge20),
              .groups = "drop") |>
    mutate(covariate = factor(covariate, levels = covariates)) |>
    arrange(set, covariate)

#' Top regions per set and covariate, as `_R/baypass-env-summary.R`: the
#' 50 indels with the highest median BF (ties by z), merged into regions
#' when within 1,000 bp on a contig; the 10 regions with the highest BF.
#' `dir` is the sign of the top indel's median M_Beta: + means the indel
#' allele's frequency rises with the covariate (BayPass counts the
#' reference, non-indel allele first, so its M_Beta sign is flipped).
top_regions <- bf_df |>
    group_by(set, covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    arrange(contig, pos, .by_group = TRUE) |>
    mutate(region = cumsum(contig != lag(contig, default = first(contig)) |
                               pos - lag(pos, default = first(pos)) > 1000 |
                               row_number() == 1)) |>
    group_by(set, covariate, region) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    summarize(contig = first(contig), from = min(pos), to = max(pos),
              indels = n(), max_bf = first(bf_db), max_z = first(z),
              top_len = first(len), dir = if_else(first(m_beta) < 0,
                                                  "+", "-"),
              top_freq = first(mean_freq), top_rel_depth = first(rel_depth),
              .groups = "drop_last") |>
    arrange(desc(max_bf), desc(max_z), .by_group = TRUE) |>
    slice_head(n = 10) |>
    mutate(rank = row_number()) |>
    ungroup() |>
    select(set, covariate, rank, contig, from, to, indels, max_bf, max_z,
           top_len, dir, top_freq, top_rel_depth)

#' The 16 SNP regions beyond the null in the 2026-11 runs (all but one
#' found with `hm_logN_6`, which the indel runs don't use): max median
#' indel BF within 1,000 bp of the region (the merge distance above), next
#' to the max SNP BF in the region itself, for the two abundance
#' covariates. SNPs within 5 bp of an indel were masked, so an indel
#' tagged by a region's SNPs need not sit inside the region.
bn <- read_csv("_data/beyond-null-regions.csv", show_col_types = FALSE) |>
    select(region, contig, from, to)
bn_max <- function(df, pad) {
    bn |>
        mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
        inner_join(filter(df, covariate %in% c("logN", "logN_lag1")) |>
                       select(covariate, contig, pos, bf_db),
                   by = "contig", relationship = "many-to-many") |>
        filter(pos >= from - pad, pos <= to + pad) |>
        group_by(region, covariate) |>
        summarize(n = n(), max_bf = max(bf_db), .groups = "drop")
}
bn_tab <- bind_rows(
    bn_max(filter(bf_df, set == "nonhp"), 1000) |> mutate(what = "nonhp"),
    bn_max(filter(bf_df, set == "hp"), 1000) |> mutate(what = "hp"),
    bn_max(snp_df, 0) |> mutate(what = "SNP")) |>
    mutate(covariate = recode(as.character(covariate),
                              logN = "larval1", logN_lag1 = "adult1")) |>
    pivot_wider(id_cols = region,
                names_from = c(what, covariate),
                values_from = c(n, max_bf), names_sep = "_") |>
    right_join(select(bn, region), by = "region") |>
    arrange(match(region, bn$region))
bn_tab <- bn_tab |>
    transmute(region,
              n_nonhp = n_nonhp_larval1, n_hp = n_hp_larval1,
              nonhp_larval1 = max_bf_nonhp_larval1,
              hp_larval1 = max_bf_hp_larval1,
              snp_larval1 = max_bf_SNP_larval1,
              nonhp_adult1 = max_bf_nonhp_adult1,
              hp_adult1 = max_bf_hp_adult1,
              snp_adult1 = max_bf_SNP_adult1) |>
    mutate(across(c(n_nonhp, n_hp), \(x) replace_na(x, 0L)))

write_csv(top_regions, "_data/baypass-indel-top-regions.csv")



# =============================================================================*
# Report ----
# =============================================================================*

fmt <- \(d) mutate(d, across(where(is.double) & !starts_with("p_delta"),
                              \(x) round(x, 2)))
pr <- \(d) print(as.data.frame(fmt(d)), row.names = FALSE)

sink("_data/baypass-indel-summary.txt")
cat("Indel BayPass median BFs (dB), mp075, single-generation covariates",
    "(_R/baypass-indel-bf.R)\n\n")
cat("Uncalibrated: no indel PODs, so no indel is called beyond a null;\n",
    "SNP BFs are context only. Medians over 10 runs per indel.\n",
    "Sets: nonhp = non-homopolymer, hp = homopolymer (reference run",
    " >= 8 bp).\n",
    "Indels: ", sum(details$set == "nonhp"), " nonhp, ",
    sum(details$set == "hp"), " hp. SNPs: ",
    n_distinct(snp_df$sub, snp_df$mrk), " after the depth filter",
    " (median relative\ndepth >= ", min_rel_depth,
    "; indels passed it in _R/indel-combine.R).\n\n", sep = "")
cat("Covariates:\n")
cat(paste0("  ", format(covariates), "  ", cov_labels[covariates]),
    sep = "\n")
cat("\n== 1. Runs: P(delta) (posterior mean; min-max over 10 runs) and",
    "indels >= 20 dB per run\n")
pr(mutate(run_tab, across(starts_with("p_delta"), \(x) signif(x, 3))))
cat("\n== 2. Distribution of median BF (n_ceiling: all 10 runs at the",
    "ceiling,", round(bf_ceiling, 2), "dB)\n")
pr(dist_tab)
cat("\n== 3. By indel length (bp; _R/indel-design.md, step 6)\n")
for (s in c("nonhp", "hp")) {
    cat("\n", s, "\n", sep = "")
    pr(filter(len_tab, set == s) |> select(-set))
}
cat("\n== 4. Top 10 regions per set and covariate (top 50 indels merged",
    "within 1,000 bp).\n",
    "top_*: the region's highest-BF indel (length: + insertion,",
    "- deletion; freq: mean indel\nfrequency over pools);",
    "dir: + if the indel allele rises with the covariate\n")
for (s in c("nonhp", "hp")) {
    for (cv in covariates) {
        cat("\n", s, ", ", cov_labels[[cv]], "\n", sep = "")
        pr(filter(top_regions, set == s, covariate == cv) |>
               select(-set, -covariate))
    }
}
cat("\n== 5. SNP regions beyond the null in the 2026-11 runs: max median",
    "BF of indels within\n1,000 bp (n_*: indels there) and of the",
    "region's SNPs, larval1 and adult1 abundance\n(NA: none)\n")
pr(bn_tab)
sink()

cat(read_lines("_data/baypass-indel-summary.txt"), sep = "\n")
