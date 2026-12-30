#'
#' Data for the HTML report of the 21-pool BayPass SNP runs
#' (`_plots/baypass-n21-report.html`; owner, 2026-12-22): the numbers of
#' `_R/baypass-n21-summary.R` for the two 21-pool covariates, beside the
#' 17-pool runs with the same timing, plus each covariate's top 50 SNPs
#' along the genome and the genes and FlyBase hits at the 21-pool top
#' regions. Left out by the owner's request: the POD null (not run for
#' this data set) and the 2026-11 beyond-null regions.
#'
#' Repeat flags (2026-12-30): copies elsewhere in the assembly of the
#' sequence around each top SNP, from `_R/n21-repeat-screen.R` (run it
#' first); the 17-pool top SNPs weren't screened. Raw-read and linkage
#' checks of the unflagged top SNPs (2026-12-30): `_R/n21-snp-raw-reads.R`
#' and `_R/n21-haplotypes.R` (run them first too). The numbered notes in the
#' template are written by hand for these top regions.
#'
#' Names follow the 2026-12 convention (owner, 2026-12-08): larval
#' abundance (t) is `logN_larval1`, adult abundance (t - 1) `logN_adult1`;
#' the set (21 or 17 pools) is a separate field. BayPass names: 21 pools
#' `logN_snks`, `logN_lag1_snks`; 17 pools `logN`, `logN_lag1`.
#'
#' Sources `_R/baypass-n21-summary.R` and `_R/baypass-env-top-genes.R`
#' (on `_data/baypass-n21-top-regions.csv` → `_data/baypass-n21-top-genes.csv`).
#' Output: `_data/baypass-n21-report.json` and the page
#' `_plots/baypass-n21-report.html` (from `_R/baypass-n21-report.html.in`).
#'

library(tidyverse)
library(jsonlite)

source("_R/baypass-n21-summary.R")
top_regions_file <- "_data/baypass-n21-top-regions.csv"
top_genes_file <- "_data/baypass-n21-top-genes.csv"
source("_R/baypass-env-top-genes.R")

key_of <- c(logN_snks = "larval1_21", logN_lag1_snks = "adult1_21",
            logN = "larval1_17", logN_lag1 = "adult1_17")
kk <- \(x) unname(key_of[as.character(x)])
defs <- tribble(
    ~key,         ~name,          ~set,       ~agent,                            ~value,                                ~window, ~pools,
    "larval1_21", "logN_larval1", "21 pools", "Abundance during larval growth",  "log(1 + N), N = SN + KS trap counts", "t",     21L,
    "adult1_21",  "logN_adult1",  "21 pools", "Abundance at mating",             "log(1 + N), N = SN + KS trap counts", "t-1",   20L,
    "larval1_17", "logN_larval1", "17 pools", "Abundance during larval growth",  "log(1 + N), N = SN trap count",       "t",     17L,
    "adult1_17",  "logN_adult1",  "17 pools", "Abundance at mating",             "log(1 + N), N = SN trap count",       "t-1",   17L)
stopifnot(setequal(defs$key, key_of))

#' Genome axis: contigs in assembly order, each as long as its last
#' 21-pool BayPass SNP, laid end to end.
contig_len <- n21 |>
    filter(covariate == "logN_snks") |>
    mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    group_by(contig) |>
    summarize(len = max(pos), .groups = "drop") |>
    arrange(contig) |>
    mutate(offset = cumsum(lag(len, default = 0)))

top_snps <- both |>
    group_by(covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    mutate(contig = as.character(contig)) |>
    inner_join(contig_len |> mutate(contig = as.character(contig)) |>
                   select(contig, offset), by = "contig") |>
    transmute(key = kk(covariate), contig, pos, x = offset + pos,
              bf = round(bf_db, 2), z = round(z, 2),
              rel_depth = round(rel_depth, 2))

screen <- read_csv("_data/n21-repeat-screen.csv", show_col_types = FALSE) |>
    filter(type == "SNP", group == "top") |>
    transmute(key = kk(covariate), contig, pos, copies)
top_snps <- top_snps |> left_join(screen, by = c("key", "contig", "pos"))
scr_reg <- read_csv("_data/n21-repeat-screen-regions.csv",
                    show_col_types = FALSE) |>
    filter(type == "SNP") |>
    select(covariate, rank, contig, from, to, copies = top_copies)
#' The screen must be of the current top SNPs and regions:
stopifnot(!anyNA(top_snps$copies[str_ends(top_snps$key, "_21")]),
          nrow(scr_reg) == nrow(top_regions))
top_regions <- top_regions |>
    mutate(across(c(covariate, contig), as.character)) |>
    left_join(scr_reg, by = c("covariate", "rank", "contig", "from", "to"))
stopifnot(!anyNA(top_regions$copies))

#' Checks, one row per top region that passed the repeat screen:
cov_of <- c(larval = "logN_snks", adult = "logN_lag1_snks")
checks <- read_csv("_data/n21-snp-raw-reads.csv", show_col_types = FALSE) |>
    filter(rank != "Dhc1") |>
    group_by(timing, rank, id, verdict) |>
    summarize(r_map = mean(r_map_cov, na.rm = TRUE),
              raw_l = r_raw_cov[side == "left"],
              raw_r = r_raw_cov[side == "right"],
              agree_l = r_raw_map[side == "left"],
              agree_r = r_raw_map[side == "right"], .groups = "drop") |>
    mutate(covariate = unname(cov_of[timing]), rank = as.integer(rank)) |>
    left_join(read_csv("_data/n21-haplotypes.csv", show_col_types = FALSE) |>
                  filter(rank != "Dhc1") |>
                  transmute(covariate, rank = as.integer(rank), linked,
                            linked_bf20, r_linked, r_focal),
              by = c("covariate", "rank"))
stopifnot(nrow(checks) == sum(top_regions$copies == 0), !anyNA(checks$linked),
          all(checks$id == with(filter(top_regions, copies == 0) |>
                  arrange(desc(covariate), rank) |>
                  left_join(read_csv("_data/n21-repeat-screen-regions.csv",
                                     show_col_types = FALSE) |>
                                filter(type == "SNP") |>
                                select(covariate, rank, top_pos),
                            by = c("covariate", "rank")) |>
                  (\(x) x[match(paste(checks$covariate, checks$rank),
                                paste(x$covariate, x$rank)), ])(),
              paste0(contig, ":", top_pos))))

out <- list(
    checks = checks |>
        mutate(key = kk(covariate),
               across(where(is.double), \(x) round(x, 3))) |>
        select(key, everything(), -covariate, -timing),
    snps_before = n21_all,
    snps_after = n_distinct(n21$sub, n21$mrk),
    snps_17 = n_distinct(p17$sub, p17$mrk),
    covariates = defs,
    dist = dist_tab |>
        mutate(key = kk(covariate),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2))) |>
        select(key, everything(), -covariate),
    agree = agree |>
        mutate(key = kk(covariate), vs = kk(vs),
               spearman = round(spearman, 3)) |>
        select(key, vs, everything(), -covariate),
    top_regions = top_regions |>
        mutate(key = kk(covariate), contig = as.character(contig),
               across(c(max_bf, med_bf, max_z, med_z, min_rel_depth, bf_17),
                      \(x) round(x, 2))) |>
        select(key, everything(), -covariate),
    top_genes = genes |>
        mutate(key = kk(covariate),
               fly = coalesce(fb_symbol, dmel_gene),
               pident = round(pident, 1),
               evalue = signif(evalue, 2)) |>
        select(key, rank, tg_gene, dist, fly, fb_fullname, fbgn,
               pident, evalue, rbh),
    top_snps = top_snps,
    contigs = contig_len |>
        mutate(contig = as.character(contig)) |>
        select(contig, offset, len))

write_json(out, "_data/baypass-n21-report.json", dataframe = "rows",
           na = "null", auto_unbox = TRUE, digits = NA)

#' The report page: `_R/baypass-n21-report.html.in` with the data inlined.
tmpl <- read_file("_R/baypass-n21-report.html.in")
json <- read_file("_data/baypass-n21-report.json") |> str_trim()
stopifnot(str_count(tmpl, fixed("/*DATA*/")) == 1)
write_file(str_replace(tmpl, fixed("/*DATA*/"), json),
           "_plots/baypass-n21-report.html")
