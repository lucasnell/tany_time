#'
#' Median Bayes factors for the 21-pool BayPass runs (N6 of
#' `_bash/RERUN-CHECKLIST.md`, section N; owner, 2026-12-16): 17 SN pools
#' plus H-1-11, H-1-06, KS-1-77, and KS-1-11, abundance = SN + KS counts
#' summed per generation, log(1 + N). Covariates: `logN_snks` (larval, the
#' pool's own generation t; 21 pools) and `logN_lag1_snks` (adult, t - 1;
#' 20 pools, without KS-1-77). Tag `mp075n21`.
#'
#' No PODs were run for these runs, so nothing is called beyond the null
#' (owner, 2026-12-03: report median BFs). The 17-pool SN-only runs
#' (2026-11, mp075; `logN` and `logN_lag1`, same timing, SN abundance) are
#' shown beside them for context, with their POD null. The two sets share
#' 17 pools and nearly the same abundance series, so agreement between
#' them is not replication.
#'
#' Inputs: `_data/baypass-bf-n21.rds`, `_data/baypass-snp-depth-n21.rds`
#' (`_R/baypass-read-bf.R` and `_R/baypass-snp-depth.R` with `bf_set` /
#' `depth_set` = "n21"), `_data/baypass-bf.rds`, `_data/baypass-snp-
#' depth.rds`, the POD null in `tany_dir("baypass-pod")`, and
#' `_data/beyond-null-regions.csv`. SNPs with median relative depth < 0.5
#' are dropped (owner, 2026-12-01), each set by its own depths.
#'
#' Outputs:
#'   _data/baypass-n21-summary.txt      distributions, top regions, the
#'                                      2026-11 beyond-null regions, the
#'                                      Dhc1 SNP, agreement with 17 pools
#'   _data/baypass-n21-top-regions.csv  top 10 regions per covariate
#'

library(tidyverse)

source("_R/data-dir.R")

min_rel_depth <- 0.5
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)
n21_covs <- c("logN_snks", "logN_lag1_snks")
#' 17-pool covariate with the same timing:
pair_of <- c(logN_snks = "logN", logN_lag1_snks = "logN_lag1")
cov_labels <- c(logN_snks = "larval abundance (t), SN + KS, 21 pools",
                logN_lag1_snks = "adult abundance (t - 1), SN + KS, 20 pools",
                logN = "larval abundance (t), SN, 17 pools (2026-11)",
                logN_lag1 = "adult abundance (t - 1), SN, 17 pools (2026-11)")
dhc1 <- c(contig = "CONTIG39", pos = 4267464L)

# ---- Read ----
n21 <- read_rds("_data/baypass-bf-n21.rds") |>
    mutate(contig = as.character(contig)) |>
    left_join(read_rds("_data/baypass-snp-depth-n21.rds") |>
                  select(sub, contig, pos, rel_depth),
              by = c("sub", "contig", "pos"))
stopifnot(!anyNA(n21$rel_depth), setequal(unique(n21$covariate), n21_covs),
          all(count(n21, covariate)$n == 962809),
          all(n21$n_runs == 10))
n21_all <- n_distinct(n21$sub, n21$mrk)
n21 <- n21 |> filter(rel_depth >= min_rel_depth)

p17 <- read_rds("_data/baypass-bf.rds") |>
    filter(tag == "mp075", covariate %in% pair_of) |>
    mutate(contig = as.character(contig)) |>
    left_join(read_rds("_data/baypass-snp-depth.rds") |>
                  filter(tag == "mp075") |>
                  select(sub, contig, pos, rel_depth),
              by = c("sub", "contig", "pos"))
stopifnot(!anyNA(p17$rel_depth), all(count(p17, covariate)$n == 964052))
p17 <- p17 |> filter(rel_depth >= min_rel_depth)

pod_depth <- read_rds(tany_dir("baypass-pod", "pod-rel-depth.rds"))
pod_null <- read_rds(tany_dir("baypass-pod", "pod-null-stats.rds")) |>
    filter(tag == "mp075", covariate %in% pair_of) |>
    group_by(covariate) |>
    mutate(rel_depth = pod_depth$rel_depth[pod_depth$tag == "mp075"]) |>
    ungroup() |>
    filter(rel_depth >= min_rel_depth)

both <- bind_rows(n21 |> mutate(set = "21 pools"),
                  p17 |> mutate(set = "17 pools")) |>
    mutate(covariate = factor(covariate, levels = c(n21_covs, pair_of)),
           contig = factor(contig, levels = paste0("CONTIG", 1:45)))

# ---- 1. Distributions ----
qs <- c(0.5, 0.99, 0.999, 0.9999)
dist_of <- function(x) {
    tibble(snps = length(x),
           q50 = quantile(x, qs[1]), q99 = quantile(x, qs[2]),
           q999 = quantile(x, qs[3]), q9999 = quantile(x, qs[4]),
           max = max(x), n_ge20 = sum(x >= 20), n_ge30 = sum(x >= 30))
}
dist_tab <- both |>
    group_by(covariate) |>
    reframe(dist_of(bf_db), n_ceiling = sum(n_runs_ceiling == n_runs))
pod_tab <- pod_null |>
    group_by(covariate) |>
    reframe(dist_of(bf))

# ---- 2. Top regions (as in `_R/baypass-env-summary.R`) ----
top_regions <- n21 |>
    mutate(covariate = factor(covariate, levels = n21_covs),
           contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    group_by(covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    arrange(contig, pos, .by_group = TRUE) |>
    mutate(region = cumsum(contig != lag(contig, default = first(contig)) |
                               pos - lag(pos, default = first(pos)) > 1000 |
                               row_number() == 1)) |>
    group_by(covariate, region) |>
    summarize(contig = first(contig), from = min(pos), to = max(pos),
              snps = n(), max_bf = max(bf_db), med_bf = median(bf_db),
              max_z = max(z), med_z = median(z),
              min_rel_depth = min(rel_depth), .groups = "drop_last") |>
    arrange(desc(max_bf), desc(max_z), .by_group = TRUE) |>
    slice_head(n = 10) |>
    mutate(rank = row_number()) |>
    ungroup() |>
    select(covariate, rank, contig, from, to, snps, max_bf, med_bf, max_z,
           med_z, min_rel_depth)
#' Max 17-pool BF (same timing) in each top region, for comparison.
top_regions <- top_regions |>
    mutate(bf_17 = pmap_dbl(list(covariate, contig, from, to),
                            \(cv, ct, f, t) {
        x <- p17$bf_db[p17$covariate == pair_of[[as.character(cv)]] &
                           p17$contig == ct & p17$pos >= f & p17$pos <= t]
        if (length(x) == 0) NA_real_ else max(x)
    }))

# ---- 3. The 2026-11 beyond-null regions ----
bn <- read_csv("_data/beyond-null-regions.csv", show_col_types = FALSE) |>
    select(region, contig, from, to, beyond_in)
bn_tab <- bn |>
    inner_join(both |> mutate(contig = as.character(contig)) |>
                   select(covariate, contig, pos, bf_db),
               by = "contig", relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    group_by(region, covariate) |>
    summarize(max_bf = max(bf_db), .groups = "drop") |>
    pivot_wider(names_from = covariate, values_from = max_bf)
bn_tab <- bn |>
    select(region, beyond_in) |>
    left_join(bn_tab, by = "region") |>
    select(region, beyond_in, any_of(c("logN", "logN_snks", "logN_lag1",
                                       "logN_lag1_snks")))

# ---- 4. The Dhc1 SNP ----
dhc1_tab <- both |>
    group_by(set, covariate) |>
    mutate(rank = rank(-bf_db, ties.method = "min"), n = n()) |>
    filter(contig == dhc1[["contig"]], pos == as.integer(dhc1[["pos"]])) |>
    ungroup() |>
    transmute(set, covariate, bf_db, n_runs_ceiling, z, rank, of = n,
              at_ceiling = sum(n_runs_ceiling == 10))
ceil_n <- both |>
    group_by(covariate) |>
    summarize(snps_at_ceiling = sum(n_runs_ceiling == n_runs),
              .groups = "drop")
dhc1_tab <- dhc1_tab |>
    select(-at_ceiling) |>
    left_join(ceil_n, by = "covariate")

# ---- 5. Agreement with the 17-pool runs ----
agree <- map(n21_covs, \(cv) {
    a <- n21 |> filter(covariate == cv) |> select(contig, pos, bf21 = bf_db)
    b <- p17 |> filter(covariate == pair_of[[cv]]) |>
        select(contig, pos, bf17 = bf_db)
    j <- inner_join(a, b, by = c("contig", "pos"))
    top21 <- j |> slice_max(bf21, n = 1000, with_ties = FALSE)
    top17 <- j |> slice_max(bf17, n = 1000, with_ties = FALSE)
    tibble(covariate = cv, vs = pair_of[[cv]], shared_snps = nrow(j),
           spearman = cor(j$bf21, j$bf17, method = "spearman"),
           top1000_overlap = length(intersect(
               paste(top21$contig, top21$pos), paste(top17$contig, top17$pos))),
           ge20_both = sum(j$bf21 >= 20 & j$bf17 >= 20),
           ge20_21_only = sum(j$bf21 >= 20 & j$bf17 < 20),
           ge20_17_only = sum(j$bf21 < 20 & j$bf17 >= 20))
}) |>
    list_rbind()

# ---- Write ----
write_csv(top_regions, "_data/baypass-n21-top-regions.csv")

fmt <- \(d) mutate(d, across(where(\(v) is.double(v) &&
                                       any(v != round(v), na.rm = TRUE)),
                             \(x) round(x, 2)))
pr <- \(d) print(as.data.frame(fmt(d)), row.names = FALSE)

sink("_data/baypass-n21-summary.txt")
cat("BayPass median BFs (dB), 21 pools with SN + KS abundance, mp075n21",
    "(_R/baypass-n21-summary.R)\n\n")
cat("Uncalibrated: no PODs for these runs, so no SNP is called beyond the",
    "null.\nThe 17-pool SN-only runs (2026-11, mp075) are shown for",
    "context; the two share\n17 pools and nearly the same abundance, so",
    "agreement is not replication.\n")
cat("Depth filter: median relative depth >= ", min_rel_depth,
    ". 21-pool SNPs: ", n21_all, " before, ", n_distinct(n21$sub, n21$mrk),
    " after.\n\n", sep = "")
cat("Covariates:\n")
cat(paste0("  ", format(names(cov_labels)), "  ", cov_labels), sep = "\n")

cat("\n== 1. Distribution of median BF per SNP (n_ceiling: all 10 runs at",
    "the ceiling,", round(bf_ceiling, 2), "dB)\n")
pr(dist_tab)
cat("\nPOD null of the 17-pool covariates (400,000 simulated SNPs before",
    "the depth filter):\n")
pr(pod_tab)

cat("\n== 2. Top 10 regions per covariate (top 50 SNPs merged within",
    "1,000 bp); med_bf, med_z:\nmedians over the region's SNPs among the",
    "top 50; bf_17: max median BF of the 17-pool covariate with the",
    "same timing in the region\n")
for (cv in n21_covs) {
    cat("\n", cv, ": ", cov_labels[[cv]], "\n", sep = "")
    pr(filter(top_regions, covariate == cv) |> select(-covariate))
}

cat("\n== 3. Regions beyond the null in the 2026-11 runs: max median BF",
    "over their SNPs\n(NA: no SNP passing the depth filter)\n")
pr(bn_tab)

cat("\n== 4. The Dhc1 SNP (CONTIG39:4,267,464): median BF and rank (1 =",
    "highest; ties share\nthe best rank, so SNPs at the ceiling all rank",
    "1)\n")
pr(dhc1_tab)

cat("\n== 5. Agreement with the 17-pool runs, same timing (SNPs in both",
    "sets after\ntheir depth filters): Spearman correlation of median BF;",
    "overlap of the top 1,000;\nSNPs >= 20 dB in both or one\n")
pr(agree)
sink()
cat(readLines("_data/baypass-n21-summary.txt"), sep = "\n")
