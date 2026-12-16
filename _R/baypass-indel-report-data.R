#'
#' Data for the HTML report of the indel BayPass runs
#' (`_plots/baypass-indel-report.html`), modelled on the SNP report
#' (`_R/baypass-env-report-data.R`): the numbers of
#' `_R/baypass-indel-bf.R`, the genome positions of each set and
#' covariate's top 50 indels, the genes and FlyBase hits at each top
#' region, and the raw-read check (`_R/indel-raw-reads.R`). Sources
#' `_R/baypass-indel-bf.R` (reads the 100 BayPass archives) and
#' `_R/baypass-env-top-genes.R` (on the indel top regions).
#'
#' Inputs besides those: `_data/indel-raw-reads-summary.csv` (per indel,
#' anchor, and covariate) and `_data/indel-combine.txt` (record counts).
#'
#' Output: `_data/baypass-indel-report.json` and the page,
#' `_plots/baypass-indel-report.html` (from
#' `_R/baypass-indel-report.html.in`).
#'

library(tidyverse)
library(jsonlite)

source("_R/baypass-indel-bf.R")
top_regions_file <- "_data/baypass-indel-top-regions.csv"
top_genes_file <- "_data/baypass-indel-top-genes.csv"
source("_R/baypass-env-top-genes.R")

#' Report names (2026-12 convention; BayPass file names unchanged).
rpt_names <- c(logN_lag1 = "logN_adult1", logN = "logN_larval1",
               wtemp_1 = "wtemp_1", d13C_1 = "d13C_1", cohort = "cohort")
rn <- \(x) unname(rpt_names[as.character(x)])
defs <- tribble(
    ~covariate,     ~agent,                                      ~value,                                    ~window, ~pools,
    "logN_adult1",  "Abundance at mating",                       "log(1 + N), N = SN trap count",           "t-1",   17L,
    "logN_larval1", "Abundance during larval growth",            "log(1 + N), N = SN trap count",           "t",     17L,
    "wtemp_1",      "Water temperature during larval growth",    "mean water temperature, z within cohort", "t",     17L,
    "d13C_1",       "Food quality during larval growth",         "δ13C of adults minus cohort mean",        "t",     16L,
    "cohort",       "Season (seasonally fluctuating selection)", "1 = after mid-July (b), 0 = before (a)",  "t",     17L)
stopifnot(setequal(defs$covariate, rpt_names))

#' Genome axis as the SNP report: contigs in assembly order, each as long
#' as its last mp075 SNP, laid end to end.
contig_len <- read_rds("_data/baypass-bf.rds") |>
    filter(tag == "mp075", covariate == "logN") |>
    mutate(contig = factor(as.character(contig),
                           levels = paste0("CONTIG", 1:45))) |>
    group_by(contig) |>
    summarize(len = max(pos), .groups = "drop") |>
    arrange(contig) |>
    mutate(offset = cumsum(lag(len, default = 0)))

top_indels <- bf_df |>
    group_by(set, covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    left_join(select(contig_len, contig, offset), by = "contig") |>
    transmute(set, covariate = rn(covariate), contig = as.character(contig),
              pos, len, x = offset + pos, bf = round(bf_db, 2),
              z = round(z, 2), rel_depth = round(rel_depth, 2),
              freq = round(mean_freq, 3))
#' Indels past the last SNP of a contig would fall in the next contig:
stopifnot(all(top_indels$pos <= contig_len$len[match(top_indels$contig,
                                                     contig_len$contig)] +
                  1e5))

raw_sum <- read_csv("_data/indel-raw-reads-summary.csv",
                    show_col_types = FALSE) |>
    mutate(covariate = rn(covariate))
#' Reference bias by set and length, as section 1 of
#' `_data/indel-raw-reads.txt` (anchors with >= 10 pools of >= 10 reads).
raw_len <- raw_sum |>
    filter(pools_10 >= 10) |>
    distinct(id, side, .keep_all = TRUE) |>
    mutate(len_class = as.character(cut(abs(len), c(0, 5, 20, Inf),
                                        labels = c("1-5", "6-20", ">20")))) |>
    group_by(set, len_class) |>
    summarize(anchors = n(), indels = n_distinct(id),
              med_other = median(other), med_gap = median(gap),
              q10_gap = quantile(gap, 0.1), q90_gap = quantile(gap, 0.9),
              med_r_raw_map = median(r_raw_map, na.rm = TRUE),
              .groups = "drop")
raw_assoc <- raw_sum |>
    filter(pools_10 >= 10) |>
    group_by(set) |>
    summarize(n = n(),
              med_abs_r_map = median(abs(r_map_cov), na.rm = TRUE),
              med_abs_r_raw = median(abs(r_raw_cov), na.rm = TRUE),
              same_sign = mean(sign(r_raw_cov) == sign(r_map_cov),
                               na.rm = TRUE),
              raw_half = mean(abs(r_raw_cov) >= abs(r_map_cov) / 2,
                              na.rm = TRUE),
              .groups = "drop")

#' Records after each step of `_R/indel-combine.R`:
comb <- read_lines("_data/indel-combine.txt")
steps <- comb[(which(str_detect(comb, "^Records after each step")) + 2):
                  (which(str_detect(comb, "one record per indel")))] |>
    str_trim() |>
    str_match("^(.*\\S)\\s+(\\d+)$")
steps <- tibble(step = steps[, 2], records = as.integer(steps[, 3]))
stopifnot(nrow(steps) >= 8, !anyNA(steps$records))

out <- list(
    n_indels = details |> count(set) |> deframe() |> as.list(),
    n_snps = n_distinct(snp_df$sub, snp_df$mrk),
    combine_steps = steps,
    covariates = defs,
    runs = run_tab |>
        mutate(covariate = rn(covariate),
               across(starts_with("p_delta"), \(x) signif(x, 3))),
    dist = dist_tab |>
        mutate(covariate = rn(covariate), set = as.character(set),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2)),
               pct_ge20 = round(pct_ge20, 4)),
    by_len = len_tab |>
        mutate(covariate = rn(covariate), len_class = as.character(len_class),
               across(c(q50, q99, max), \(x) round(x, 2)),
               pct_ge20 = round(pct_ge20, 4)),
    top_regions = top_regions |>
        mutate(covariate = rn(covariate), contig = as.character(contig),
               across(c(max_bf, max_z, top_freq, top_rel_depth),
                      \(x) round(x, 2))),
    top_genes = genes |>
        mutate(covariate = rn(covariate),
               fly = coalesce(fb_symbol, dmel_gene),
               pident = round(pident, 1), evalue = signif(evalue, 2)) |>
        select(set, covariate, rank, tg_gene, dist, fly, fb_fullname, fbgn,
               pident, evalue, rbh),
    beyond_null = bn_tab |>
        mutate(across(where(is.double), \(x) round(x, 2))),
    raw_len = raw_len |>
        mutate(across(where(is.double), \(x) round(x, 3))),
    raw_assoc = raw_assoc |>
        mutate(across(where(is.double), \(x) round(x, 3))),
    raw = raw_sum |>
        mutate(across(where(is.double), \(x) round(x, 3))),
    top_indels = top_indels,
    contigs = contig_len |>
        mutate(contig = as.character(contig)) |>
        select(contig, offset, len))

write_json(out, "_data/baypass-indel-report.json", dataframe = "rows",
           na = "null", auto_unbox = TRUE, digits = NA)

tmpl <- read_file("_R/baypass-indel-report.html.in")
json <- read_file("_data/baypass-indel-report.json") |> str_trim()
stopifnot(str_count(tmpl, fixed("/*DATA*/")) == 1)
write_file(str_replace(tmpl, fixed("/*DATA*/"), json),
           "_plots/baypass-indel-report.html")
