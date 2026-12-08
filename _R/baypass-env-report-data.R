#'
#' Data for the HTML report of the BayPass covariates timed by mechanism
#' (`_plots/baypass-env-report.html`): the same numbers as
#' `_R/baypass-env-summary.R`, plus the genome positions of each
#' covariate's top 50 SNPs and the genes and FlyBase hits at each top
#' region, with the covariates renamed and defined (below). Sources
#' `_R/baypass-env-summary.R` and `_R/baypass-env-top-genes.R`.
#'
#' Output: `_data/baypass-env-report.json` and the page,
#' `_plots/baypass-env-report.html` (from `_R/baypass-env-report.html.in`).
#'

library(tidyverse)
library(jsonlite)

source("_R/baypass-env-summary.R")
#' Genes and FlyBase hits at the top regions (`_data/baypass-env-top-genes.csv`):
source("_R/baypass-env-top-genes.R")

#' Genome axis: contigs in assembly order, each as long as its last BayPass
#' SNP (mp075), laid end to end.
contig_len <- bind_rows(read_rds("_data/baypass-bf.rds") |>
                            filter(tag == "mp075", covariate == "logN")) |>
    mutate(contig = factor(as.character(contig),
                           levels = paste0("CONTIG", 1:45))) |>
    group_by(contig) |>
    summarize(len = max(pos), .groups = "drop") |>
    arrange(contig) |>
    mutate(offset = cumsum(lag(len, default = 0)))

top_snps <- bf_df |>
    group_by(covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    left_join(select(contig_len, contig, offset), by = "contig") |>
    transmute(covariate = as.character(covariate),
              contig = as.character(contig), pos, x = offset + pos,
              bf = round(bf_db, 2), z = round(z, 2),
              rel_depth = round(rel_depth, 2))

#' Names in the report follow the 2026-12 convention (`<agent>_<w>`, with
#' `adult`/`larval` for abundance; owner, 2026-12-08): the 2026-11 runs
#' `logN` and `logN_lag1` are shown as `logN_larval1` and `logN_adult1`.
#' `hm_logN_6` is left out (no longer used; owner, 2026-12-08). BayPass
#' file names are unchanged.
rpt_names <- c(logN_lag1 = "logN_adult1", logN_adult6 = "logN_adult6",
               logN = "logN_larval1", logN_larval6 = "logN_larval6",
               wtemp_1 = "wtemp_1", wtemp_6 = "wtemp_6",
               d13C_1 = "d13C_1", d13C_6 = "d13C_6", cohort = "cohort")
rn <- \(x) unname(rpt_names[as.character(x)])
defs <- tribble(
    ~covariate,     ~agent,                        ~value,                                       ~window,       ~pools, ~pod,
    "logN_adult1",  "Abundance at mating",         "log(1 + N), N = SN trap count",              "t-1",         17L,    TRUE,
    "logN_adult6",  "Abundance at mating",         "log(1 + N), arithmetic mean",                "t-6 to t-1",  17L,    FALSE,
    "logN_larval1", "Abundance during larval growth", "log(1 + N), N = SN trap count",           "t",           17L,    TRUE,
    "logN_larval6", "Abundance during larval growth", "log(1 + N), arithmetic mean",             "t-5 to t",    17L,    FALSE,
    "wtemp_1",      "Water temperature during larval growth", "mean water temperature, z within cohort", "t",  17L,    FALSE,
    "wtemp_6",      "Water temperature during larval growth", "the same, mean over generations", "t-5 to t",    17L,    FALSE,
    "d13C_1",       "Food quality during larval growth", "δ13C of adults minus cohort mean",     "t",           16L,    FALSE,
    "d13C_6",       "Food quality during larval growth", "the same, mean over measured generations", "t-5 to t", 17L,  FALSE,
    "cohort",       "Season (seasonally fluctuating selection)", "1 = after mid-July (b), 0 = before (a)", "t", 17L, FALSE)
stopifnot(setequal(defs$covariate, rpt_names))
keep <- names(rpt_names)

exp_tab <- dist_tab |>
    filter(covariate %in% old_covs) |>
    left_join(pod_tab |> select(covariate, pod_snps = snps,
                                pod_ge20 = n_ge20, pod_ge30 = n_ge30),
              by = "covariate") |>
    transmute(covariate = as.character(covariate),
              exp_ge20 = round(pod_ge20 * snps / pod_snps, 1),
              exp_ge30 = round(pod_ge30 * snps / pod_snps, 1))

out <- list(
    snps_before = n_all,
    snps_after = n_distinct(bf_df$sub, bf_df$mrk),
    covariates = defs,
    dist = dist_tab |>
        filter(covariate %in% keep) |>
        mutate(covariate = as.character(covariate),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2))) |>
        left_join(exp_tab, by = "covariate") |>
        mutate(covariate = rn(covariate)),
    pod = pod_tab |>
        filter(covariate %in% keep) |>
        mutate(covariate = rn(covariate),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2))),
    top_regions = top_regions |>
        filter(covariate %in% keep) |>
        mutate(covariate = rn(covariate),
               contig = as.character(contig),
               across(c(max_bf, max_z, min_rel_depth), \(x) round(x, 2))),
    beyond_null = bn_wide |>
        select(region, snps_mp075, all_of(keep)) |>
        rename_with(rn, all_of(keep)) |>
        mutate(across(all_of(unname(rpt_names)), \(x) round(x, 2))),
    top_genes = genes |>
        filter(covariate %in% keep) |>
        mutate(covariate = rn(covariate),
               fly = coalesce(fb_symbol, dmel_gene),
               pident = round(pident, 1),
               evalue = signif(evalue, 2)) |>
        select(covariate, rank, tg_gene, dist, fly, fb_fullname, fbgn,
               pident, evalue, rbh),
    top_snps = top_snps |>
        filter(covariate %in% keep) |>
        mutate(covariate = rn(covariate)),
    contigs = contig_len |>
        mutate(contig = as.character(contig)) |>
        select(contig, offset, len))

write_json(out, "_data/baypass-env-report.json", dataframe = "rows",
           na = "null", auto_unbox = TRUE, digits = NA)

#' The report page: `_R/baypass-env-report.html.in` with the data inlined.
tmpl <- read_file("_R/baypass-env-report.html.in")
json <- read_file("_data/baypass-env-report.json") |> str_trim()
stopifnot(str_count(tmpl, fixed("/*DATA*/")) == 1)
write_file(str_replace(tmpl, fixed("/*DATA*/"), json),
           "_plots/baypass-env-report.html")
