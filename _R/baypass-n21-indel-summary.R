#'
#' Median Bayes factors for the 21-pool indel BayPass runs (N9 of
#' `_bash/RERUN-CHECKLIST.md`): two sets (homopolymer, `hp`;
#' non-homopolymer, `nonhp`), tag `mp075n21`, Ω fixed from SNP `mp075n21`
#' subsample 1, 10 runs each. Covariates as in the 21-pool SNP runs
#' (`_R/baypass-n21-summary.R`): `logN_snks` (larval abundance, t; 21
#' pools) and `logN_lag1_snks` (adult, t - 1; 20 pools, no KS-1-77),
#' abundance = SN + KS counts per generation, log(1 + N).
#'
#' No null exists for these runs, so no indel is called significant. The
#' 17-pool indel runs with the same timing (`logN`, `logN_lag1`; SN
#' abundance) and the 21-pool SNPs are shown for context. The 17- and
#' 21-pool indels were also called separately (freebayes on 35 vs. 21
#' pools), so their agreement reflects calling as well as BayPass. They
#' share 17 pools, so agreement is not replication.
#'
#' Inputs: the 40 job archives in `tany_dir("baypass-beta")`;
#' `_data/baypass-bf-indel.rds` (`_R/baypass-indel-bf.R`);
#' `_data/baypass-bf-n21.rds`, `_data/baypass-snp-depth-n21.rds`.
#' Indels passed the depth filter (median relative depth >= 0.5) in
#' `_R/indel-combine.R`; SNPs get the same filter here.
#'
#' Outputs:
#'   _data/baypass-bf-indel-n21.rds           per indel x covariate:
#'                                             medians over runs
#'                                             (git-ignored)
#'   _data/baypass-n21-indel-summary.txt      run checks, distributions,
#'                                             top regions, agreement with
#'                                             17 pools, and the indels at
#'                                             the CONTIG39 ~3.62 Mb
#'                                             haplotype
#'   _data/baypass-n21-indel-top-regions.csv  top 10 regions per set and
#'                                             covariate
#'

library(tidyverse)
options(width = 130)

source("_R/data-dir.R")

beta_dir <- tany_dir("baypass-beta")
tag <- "mp075n21"
sets <- c("nonhp", "hp")
covariates <- c("logN_snks", "logN_lag1_snks")
#' 17-pool covariate with the same timing:
pair_of <- c(logN_snks = "logN", logN_lag1_snks = "logN_lag1")
cov_labels <- c(logN_snks = "larval abundance (t), 21 pools",
                logN_lag1_snks = "adult abundance (t - 1), 20 pools")
n_runs <- 10
min_rel_depth <- 0.5
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)
#' Span of the CONTIG39 ~3.62 Mb haplotype (`_data/c39_362-haplotype.txt`)
#' and the 6-bp insertion found on it from raw reads
#' (`_data/c39_362-insertion.txt`), left-aligned.
c39 <- list(contig = "CONTIG39", from = 3619052L, to = 3623859L,
            ins = 3623023L)

# ---- Read ----
job_df <- crossing(set = sets, covariate = covariates, run = 1:n_runs) |>
    mutate(name = sprintf("baypass-%s-indel-%s-%s-beta0-run%i", tag, set,
                          covariate, run))
stopifnot(all(file.exists(file.path(beta_dir, paste0(job_df$name, ".tar")))))

#' Extract members of a job's tar once; returns the folder.
untar_job <- function(name, members) {
    tmp <- tempfile()
    untar(file.path(beta_dir, paste0(name, ".tar")),
          files = file.path(name, members), exdir = tmp)
    file.path(tmp, name)
}
read_job <- function(set, covariate, run, name) {
    pre <- paste0("tany-", str_remove(name, "^baypass-"))
    m <- c(sprintf("indels-%s-%s.details", tag, set),
           paste0(pre, c("_summary_betai.out.gz", "_summary_Pdelta.out")))
    d <- untar_job(name, m)
    on.exit(unlink(dirname(d), recursive = TRUE))
    list(details = read_tsv(file.path(d, m[1]), col_types = "cicciiiddi",
                            progress = FALSE),
         beta = read_table(file.path(d, m[2]), col_types = "iidddd", skip = 1,
                           col_names = c("cov", "mrk", "m_beta", "sd_beta",
                                         "pip", "bf_db"),
                           progress = FALSE) |>
             transmute(mrk, m_beta, bf_db,
                       z = ifelse(sd_beta > 0, abs(m_beta) / sd_beta, 0),
                       set = set, covariate = covariate, run = run),
         p_delta = read_table(file.path(d, m[3]), col_types = "idd", skip = 1,
                              col_names = c("cov", "m_p", "sd_p"),
                              progress = FALSE)$m_p)
}
#' Four jobs at a time (each reads a large tar).
res <- parallel::mclapply(seq_len(nrow(job_df)), \(i)
                          do.call(read_job, as.list(job_df[i, ])),
                          mc.cores = 4)
stopifnot(all(map_lgl(res, is.list)))

#' Every job of a set must hold the same indels, in the same order.
details <- map(sets, \(s) {
    d <- map(res[job_df$set == s], "details")
    stopifnot(all(map_lgl(d, \(x) isTRUE(all.equal(x, d[[1]],
                                                   check.attributes = FALSE)))))
    d[[1]] |> mutate(set = s, mrk = row_number(), .before = 1)
}) |>
    list_rbind()
#' Counts written by `_R/indel-combine.R` (`_data/indel-combine-n21.txt`):
stopifnot(sum(details$set == "nonhp") == 179187,
          sum(details$set == "hp") == 36240)

runs <- map(res, "beta") |> list_rbind()
stopifnot(!anyNA(runs$bf_db))
run_tab <- runs |>
    group_by(set, covariate, run) |>
    summarize(n = n(), n_ge20 = sum(bf_db >= 20), .groups = "drop") |>
    left_join(job_df |> mutate(p_delta = map_dbl(res, "p_delta")) |>
                  select(set, covariate, run, p_delta),
              by = c("set", "covariate", "run")) |>
    group_by(set, covariate) |>
    summarize(indels = unique(n), p_delta_mean = mean(p_delta),
              p_delta_min = min(p_delta), p_delta_max = max(p_delta),
              ge20_min = min(n_ge20), ge20_max = max(n_ge20),
              .groups = "drop")
rm(res)

bf_df <- runs |>
    group_by(set, covariate, mrk) |>
    #' Counts over runs first (`summarize()` evaluates in order).
    summarize(n_runs = n(),
              n_runs_ceiling = sum(bf_db >= bf_ceiling - 1e-3),
              bf_min = min(bf_db), bf_max = max(bf_db),
              bf_db = median(bf_db), z = median(z), m_beta = median(m_beta),
              .groups = "drop") |>
    left_join(details, by = c("set", "mrk")) |>
    group_by(set, covariate) |>
    mutate(rank = rank(-bf_db, ties.method = "min")) |>
    ungroup()
rm(runs)
stopifnot(all(bf_df$n_runs == n_runs), !anyNA(bf_df$contig),
          nrow(bf_df) == 2 * nrow(details))
write_rds(bf_df, "_data/baypass-bf-indel-n21.rds", compress = "gz")

p17 <- read_rds("_data/baypass-bf-indel.rds") |>
    filter(covariate %in% pair_of) |>
    mutate(contig = as.character(contig), covariate = as.character(covariate))
snp <- read_rds("_data/baypass-bf-n21.rds") |>
    mutate(contig = as.character(contig)) |>
    left_join(read_rds("_data/baypass-snp-depth-n21.rds") |>
                  select(sub, contig, pos, rel_depth),
              by = c("sub", "contig", "pos")) |>
    filter(rel_depth >= min_rel_depth)

# ---- 1. Distributions ----
dist_of <- function(x, n_ceiling) {
    tibble(n = length(x), q50 = quantile(x, 0.5), q99 = quantile(x, 0.99),
           q999 = quantile(x, 0.999), max = max(x), n_ge20 = sum(x >= 20),
           n_ge30 = sum(x >= 30), pct_ge20 = 100 * mean(x >= 20),
           n_ceiling = n_ceiling)
}
dist_tab <- bind_rows(
    bf_df |> mutate(what = paste("21 pools,", set), timing = covariate),
    p17 |> mutate(what = paste("17 pools,", set),
                  timing = names(pair_of)[match(covariate, pair_of)]),
    snp |> mutate(what = "21 pools, SNP", timing = covariate)) |>
    mutate(timing = factor(timing, levels = covariates,
                           labels = c("larval", "adult")),
           what = factor(what, levels = c("21 pools, nonhp", "17 pools, nonhp",
                                          "21 pools, hp", "17 pools, hp",
                                          "21 pools, SNP"))) |>
    group_by(timing, what) |>
    reframe(dist_of(bf_db, sum(n_runs_ceiling == n_runs)))

# ---- 2. Top regions ----
#' As in `_R/baypass-n21-summary.R`: top 50 indels (ties by z) merged
#' within 1,000 bp; 10 regions with the highest BF. `dir`: + if the indel
#' allele's frequency rises with the covariate (BayPass counts the
#' non-indel allele first, so M_Beta's sign is flipped). `bf_17`: highest
#' 17-pool BF, same set and timing, among indels within the region.
#' `snp_1kb`: highest 21-pool SNP BF within 1,000 bp.
max_in <- function(d, cv, ct, f, t) {
    x <- d$bf_db[d$covariate == cv & d$contig == ct & d$pos >= f & d$pos <= t]
    if (length(x) == 0) NA_real_ else max(x)
}
top_regions <- bf_df |>
    mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    group_by(set, covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    arrange(contig, pos, .by_group = TRUE) |>
    mutate(region = cumsum(contig != lag(contig, default = first(contig)) |
                               pos - lag(pos, default = first(pos)) > 1000 |
                               row_number() == 1)) |>
    group_by(set, covariate, region) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    summarize(contig = as.character(first(contig)), from = min(pos),
              to = max(pos), indels = n(), max_bf = first(bf_db),
              med_bf = median(bf_db), max_z = first(z),
              top_len = first(len),
              dir = if_else(first(m_beta) < 0, "+", "-"),
              top_freq = first(mean_freq), top_rel_depth = first(rel_depth),
              .groups = "drop_last") |>
    arrange(desc(max_bf), desc(max_z), .by_group = TRUE) |>
    slice_head(n = 10) |>
    mutate(rank = row_number()) |>
    ungroup() |>
    mutate(bf_17 = pmap_dbl(list(set, covariate, contig, from, to),
                            \(s, cv, ct, f, t)
                            max_in(filter(p17, set == s), pair_of[[cv]],
                                   ct, f, t)),
           snp_1kb = pmap_dbl(list(covariate, contig, from, to),
                              \(cv, ct, f, t)
                              max_in(snp, cv, ct, f - 1000, t + 1000))) |>
    select(set, covariate, rank, everything(), -region)
write_csv(top_regions, "_data/baypass-n21-indel-top-regions.csv")

# ---- 3. Agreement with the 17-pool indel runs ----
agree <- crossing(set = sets, covariate = covariates) |>
    pmap(\(set, covariate) {
        a <- bf_df |> filter(set == !!set, covariate == !!covariate) |>
            select(contig, pos, ref, alt, bf21 = bf_db)
        b <- p17 |> filter(set == !!set, covariate == pair_of[[!!covariate]]) |>
            select(contig, pos, ref, alt, bf17 = bf_db)
        j <- inner_join(a, b, by = c("contig", "pos", "ref", "alt"))
        top <- \(v) order(-v)[1:1000]
        tibble(set, covariate, n_21 = nrow(a), n_17 = nrow(b),
               shared = nrow(j),
               spearman = cor(j$bf21, j$bf17, method = "spearman"),
               top1000_both = length(intersect(top(j$bf21), top(j$bf17))),
               ge20_both = sum(j$bf21 >= 20 & j$bf17 >= 20),
               ge20_21_only = sum(j$bf21 >= 20 & j$bf17 < 20),
               ge20_17_only = sum(j$bf21 < 20 & j$bf17 >= 20))
    }) |>
    list_rbind()

# ---- 4. CONTIG39 ~3.62 Mb ----
c39_tab <- bf_df |>
    filter(contig == c39$contig, pos >= c39$from, pos <= c39$to) |>
    mutate(cv = recode(covariate, logN_snks = "larval",
                       logN_lag1_snks = "adult")) |>
    select(set, pos, len, mean_freq, rel_depth, cv, bf = bf_db, z, rank) |>
    pivot_wider(names_from = cv, values_from = c(bf, z, rank)) |>
    select(set, pos, len, mean_freq, rel_depth, bf_adult, z_adult, rank_adult,
           bf_larval) |>
    arrange(pos)
ins <- bf_df |> filter(contig == c39$contig, pos == c39$ins)
stopifnot(nrow(ins) == 2)

# ---- Write ----
fmt <- \(d) mutate(d, across(where(is.double) & !starts_with("p_delta"),
                             \(x) round(x, 2)))
pr <- \(d) print(as.data.frame(fmt(d)), row.names = FALSE)
out <- "_data/baypass-n21-indel-summary.txt"
sink(out)
cat("Indel BayPass median BFs (dB), 21 pools, SN + KS abundance, mp075n21",
    "(_R/baypass-n21-indel-summary.R)\n\n")
cat("No null for these runs: no indel is called significant. Medians over 10",
    "runs.\nnonhp = non-homopolymer, hp = homopolymer (reference run >= 8",
    "bp).\n")
cat("\nCovariates:\n")
cat(paste0("  ", format(covariates), "  ", cov_labels[covariates]), sep = "\n")
cat("\n== 1. Runs: P(delta) (posterior mean; min-max over 10 runs) and indels",
    ">= 20 dB per run\n")
pr(mutate(run_tab, across(starts_with("p_delta"), \(x) signif(x, 3))))
cat("\n== 2. Distribution of median BF (n_ceiling: all 10 runs at ",
    round(bf_ceiling, 2), " dB)\n", sep = "")
pr(dist_tab)
cat("\n== 3. Top 10 regions per set and covariate (top 50 indels merged within",
    "1,000 bp).\ntop_*: the region's highest-BF indel (length: + insertion, -",
    "deletion); dir: + if the\nindel allele rises with the covariate; bf_17:",
    "highest 17-pool indel BF in the region;\nsnp_1kb: highest 21-pool SNP BF",
    "within 1,000 bp\n")
for (s in sets) for (cv in covariates) {
    cat("\n", s, ", ", cov_labels[[cv]], "\n", sep = "")
    pr(filter(top_regions, set == s, covariate == cv) |>
           select(-set, -covariate))
}
cat("\n== 4. Agreement with the 17-pool indel runs, same timing (indels with",
    "the same position\nand alleles in both)\n")
pr(agree)
cat("\n== 5. Indels in the CONTIG39 ~3.62 Mb haplotype (", c39$from, "-",
    c39$to, "); rank: within\nset and covariate\n", sep = "")
pr(c39_tab)
cat("\nThe 6-bp insertion on that haplotype (", c39$ins, "):\n", sep = "")
pr(ins |> select(set, covariate, ref, alt, mean_freq, rel_depth, bf_db, bf_min,
                 bf_max, z, m_beta, rank))
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
cat(read_lines(out), sep = "\n")
