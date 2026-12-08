#'
#' Data for the HTML report of the BayPass covariates timed by mechanism
#' (`_plots/baypass-env-report.html`): the same numbers as
#' `_R/baypass-env-summary.R`, plus the genome positions of each
#' covariate's top 50 SNPs. Sources `_R/baypass-env-summary.R`.
#'
#' Output: `_data/baypass-env-report.json` and the page,
#' `_plots/baypass-env-report.html` (from `_R/baypass-env-report.html.in`).
#'

library(tidyverse)
library(jsonlite)

source("_R/baypass-env-summary.R")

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
    covariates = tibble(covariate = cov_levels,
                        label = unname(cov_labels[cov_levels])),
    dist = dist_tab |>
        mutate(covariate = as.character(covariate),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2))) |>
        left_join(exp_tab, by = "covariate"),
    pod = pod_tab |>
        mutate(covariate = as.character(covariate),
               across(c(q50, q99, q999, q9999, max), \(x) round(x, 2))),
    top_regions = top_regions |>
        mutate(covariate = as.character(covariate),
               contig = as.character(contig),
               across(c(max_bf, max_z, min_rel_depth), \(x) round(x, 2))),
    beyond_null = bn_wide |>
        mutate(across(all_of(cov_levels), \(x) round(x, 2))),
    top_snps = top_snps,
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
