#'
#' Data for the HTML report of the 21-pool BayPass indel runs
#' (`_plots/baypass-n21-indel-report.html`; owner, 2026-12-30): the numbers
#' of `_R/baypass-n21-indel-summary.R`, the raw-read check, the repeat
#' screen, the top 50 indels along the genome, and genes at the top
#' regions. As in the 21-pool SNP report, nothing on PODs or the 2026-11
#' beyond-null regions.
#'
#' Names: larval abundance (t; BayPass `logN_snks`) is `logN_larval1`,
#' adult abundance (t - 1; `logN_lag1_snks`) `logN_adult1`.
#'
#' Sources `_R/baypass-n21-indel-summary.R` and
#' `_R/baypass-env-top-genes.R`. Run first: `_R/indel-raw-reads.R` with
#' `pool_set <- "n21"`, `_R/indel-raw-other-n21.R`, and
#' `_R/n21-repeat-screen.R`. Output: `_data/baypass-n21-indel-report.json`,
#' `_data/baypass-n21-indel-top-genes.csv`, and the page (from
#' `_R/baypass-n21-indel-report.html.in`).
#'

library(tidyverse)
library(jsonlite)

source("_R/baypass-n21-indel-summary.R")
top_regions_file <- "_data/baypass-n21-indel-top-regions.csv"
top_genes_file <- "_data/baypass-n21-indel-top-genes.csv"
source("_R/baypass-env-top-genes.R")

nm <- \(x) unname(c(logN_snks = "logN_larval1",
                    logN_lag1_snks = "logN_adult1")[as.character(x)])
r2 <- \(d, d2 = 2) mutate(d, across(where(is.double), \(x) round(x, d2)))

contig_len <- snp |>
    filter(covariate == "logN_snks") |>
    mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    group_by(contig) |>
    summarize(len = max(pos), .groups = "drop") |>
    arrange(contig) |>
    mutate(offset = cumsum(lag(len, default = 0)), contig = as.character(contig))

# ---- Repeat screen ----
screen <- read_csv("_data/n21-repeat-screen.csv", show_col_types = FALSE) |>
    filter(type != "SNP", group == "top") |>
    select(set = type, covariate, contig, pos, copies)
scr_reg <- read_csv("_data/n21-repeat-screen-regions.csv",
                    show_col_types = FALSE) |>
    filter(type != "SNP") |>
    select(set = type, covariate, rank, contig, from, to, top_pos,
           copies = top_copies)
top_indels <- bf_df |>
    group_by(set, covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    left_join(screen, by = c("set", "covariate", "contig", "pos")) |>
    left_join(select(contig_len, contig, offset), by = "contig") |>
    transmute(set, covariate = nm(covariate), contig, pos, x = offset + pos,
              len, bf = round(bf_db, 2), z = round(z, 2),
              freq = round(mean_freq, 2), rel_depth = round(rel_depth, 2),
              copies)
top_regions <- top_regions |>
    left_join(scr_reg, by = c("set", "covariate", "rank", "contig", "from",
                              "to"))
#' The screen must be of the current top indels:
stopifnot(!anyNA(top_indels$copies), !anyNA(top_regions$copies),
          !anyNA(top_indels$x))

# ---- Raw reads ----
#' `hap_r`: where the two-allele call fails (raw-mapped r < 0.5 or none),
#' the covariate r of the read sequence whose share best matches the
#' mapped frequency (r >= 0.6).
raw <- read_csv("_data/indel-raw-reads-n21-summary.csv",
                show_col_types = FALSE) |>
    left_join(read_csv("_data/indel-raw-other-n21.csv",
                       show_col_types = FALSE) |>
                  filter(r_mapped >= 0.6) |>
                  select(id, side, hap_r = r_cov), by = c("id", "side")) |>
    mutate(rank = as.integer(str_extract(why, "(?<=top )[0-9]+")))
raw_ok <- raw |> filter(pools_10 >= 10, !is.na(r_map_cov), !is.na(r_raw_cov))
raw_assoc <- raw |> filter(pools_10 >= 10) |>
    group_by(set) |>
    summarize(n = n(), map = median(abs(r_map_cov), na.rm = TRUE),
              raw = median(abs(r_raw_cov), na.rm = TRUE),
              same_sign = mean(sign(r_raw_cov) == sign(r_map_cov),
                               na.rm = TRUE),
              r_raw_map = median(r_raw_map, na.rm = TRUE),
              gap = median(gap, na.rm = TRUE), other = median(other),
              .groups = "drop")
#' One row per top region, with why it shouldn't be interpreted, if so.
#' CONTIG20:300597: no read carries the assembly's allele
#' (`_data/indel-raw-reads-n21.txt`).
side_of <- \(s) raw |> filter(side == s, !is.na(rank)) |>
    select(set, covariate, rank, r_raw_cov, hap_r)
top_regions <- top_regions |>
    left_join(raw |> filter(!is.na(rank)) |>
                  group_by(set, covariate, rank) |>
                  summarize(r_map = first(na.omit(r_map_cov)),
                            .groups = "drop"),
              by = c("set", "covariate", "rank")) |>
    left_join(side_of("left") |> rename(raw_l = r_raw_cov, hap_l = hap_r),
              by = c("set", "covariate", "rank")) |>
    left_join(side_of("right") |> rename(raw_r = r_raw_cov, hap_r = hap_r),
              by = c("set", "covariate", "rank")) |>
    mutate(why_not = case_when(
        contig == "CONTIG20" & top_pos == 300597 ~ "no read has the assembly's allele",
        copies > 0 ~ sprintf("repeated sequence (%i other %s)", copies,
                             if_else(copies == 1, "copy", "copies")))) |>
    mutate(covariate = nm(covariate))
stopifnot(nrow(top_regions) == 40, sum(!is.na(top_regions$why_not)) == 3)

by_len <- bf_df |>
    mutate(len_class = cut(abs(len), c(0, 5, 20, Inf),
                           labels = c("1-5", "6-20", ">20"))) |>
    group_by(set, covariate, len_class) |>
    summarize(n = n(), q50 = median(bf_db), q99 = quantile(bf_db, 0.99),
              max = max(bf_db), n_ge20 = sum(bf_db >= 20),
              pct_ge20 = 100 * mean(bf_db >= 20), .groups = "drop")

out <- list(
    n_indels = list(nonhp = sum(details$set == "nonhp"),
                    hp = sum(details$set == "hp")),
    n_snps = n_distinct(snp$sub, snp$mrk),
    dist = dist_tab |> mutate(across(c(timing, what), as.character)) |> r2(4),
    by_len = by_len |> mutate(covariate = nm(covariate),
                              len_class = as.character(len_class)) |> r2(4),
    runs = run_tab |> mutate(covariate = nm(covariate)) |> r2(5),
    agree = agree |> mutate(covariate = nm(covariate)) |> r2(5),
    raw = raw_ok |> mutate(covariate = nm(covariate)) |>
        select(id, set, covariate, side, reads, other, r_raw_map, r_map_cov,
               r_raw_cov) |> r2(3),
    raw_assoc = r2(raw_assoc, 5),
    top_indels = top_indels,
    top_regions = r2(top_regions),
    top_genes = genes |>
        mutate(covariate = nm(covariate),
               fly = coalesce(fb_symbol, dmel_gene),
               pident = round(pident, 1), evalue = signif(evalue, 2)) |>
        select(set, covariate, rank, tg_gene, dist, fly, fb_fullname, fbgn,
               pident, evalue, rbh),
    contigs = select(contig_len, contig, offset, len))

write_json(out, "_data/baypass-n21-indel-report.json", dataframe = "rows",
           na = "null", auto_unbox = TRUE, digits = NA)
tmpl <- read_file("_R/baypass-n21-indel-report.html.in")
json <- read_file("_data/baypass-n21-indel-report.json") |> str_trim()
stopifnot(str_count(tmpl, fixed("/*DATA*/")) == 1)
write_file(str_replace(tmpl, fixed("/*DATA*/"), json),
           "_plots/baypass-n21-indel-report.html")
