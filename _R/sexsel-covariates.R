#'
#' Confound check for the gene-set test of density-dependent sexual
#' selection (`_R/sexsel-design.md`, section 7): do the abundance
#' covariates move with water temperature or food (δ13C) over the same
#' generations, across the 17 SN pools?
#'
#' Environmental data: Botsch et al., Dryad doi:10.5061/dryad.79cnp5j2m
#' (v2023-11-02, CC0), `Data/full_data_28Sep22.csv`, copied to
#' `_data/midge-size-dryad.csv`. Per generation (`Overwintering` = a,
#' `Summer` = b):
#'   - `wtempanomz`: mean water temperature during the generation, z-scored
#'     within cohort (the Dryad column; gaps filled from air temperature
#'     where `filled_using_airtemps`).
#'   - δ13C anomaly: `d13C` minus its cohort mean (the cohorts differ by
#'     ~2 ‰), NA where not measured.
#' Each is summarised over the generations of each abundance covariate
#' (`_R/baypass-covariates.R`): mean over t−6 to t−1 for `hm_logN_6`, t−1
#' for `logN_lag1`, t for `logN`, with the number of generations missing.
#'
#' Output: `_data/sexsel-covariates.txt`.
#'

library(tidyverse)

dryad <- read_csv("_data/midge-size-dryad.csv", show_col_types = FALSE) |>
    mutate(gen = if_else(gen == "Overwintering", "a", "b")) |>
    group_by(gen) |>
    mutate(d13C_anom = d13C - mean(d13C, na.rm = TRUE)) |>
    ungroup() |>
    select(year, gen, wtemp = wtempanomz, d13C = d13C_anom)

abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number()) |>
    left_join(dryad, by = c("year", "gen"))
stopifnot(nrow(abund) == n_distinct(abund$g))

covs <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    left_join(select(abund, year, gen, g), by = c("year", "gen"))
stopifnot(!anyNA(covs$g), nrow(covs) == 17)

# Generations each covariate spans, relative to the pool's generation.
spans <- list(hm_logN_6 = -6:-1, logN_lag1 = -1, logN = 0)

env_sum <- map_dfr(names(spans), \(cv) {
    map_dfr(seq_len(nrow(covs)), \(i) {
        w <- filter(abund, g %in% (covs$g[i] + spans[[cv]]))
        stopifnot(nrow(w) == length(spans[[cv]]))
        tibble(pool = covs$pool[i], covariate = cv,
               abund = covs[[cv]][i],
               wtemp = mean(w$wtemp, na.rm = TRUE),
               d13C = mean(w$d13C, na.rm = TRUE),
               wtemp_miss = sum(is.na(w$wtemp)),
               d13C_miss = sum(is.na(w$d13C)))
    })
}) |>
    mutate(across(c(wtemp, d13C), \(x) if_else(is.nan(x), NA_real_, x)))

cor_tab <- env_sum |>
    pivot_longer(c(wtemp, d13C), names_to = "env", values_to = "value") |>
    group_by(covariate, env) |>
    summarize(n = sum(!is.na(value)),
              r = cor(abund, value, use = "complete.obs"),
              rho = cor(abund, value, use = "complete.obs",
                        method = "spearman"),
              p = cor.test(abund, value)$p.value,
              .groups = "drop") |>
    mutate(covariate = factor(covariate, levels = names(spans))) |>
    arrange(covariate, env)

miss_tab <- env_sum |>
    group_by(covariate) |>
    summarize(gens_per_pool = length(spans[[covariate[1]]]),
              wtemp_missing = sum(wtemp_miss), d13C_missing = sum(d13C_miss),
              pools_no_d13C = sum(is.na(d13C)), .groups = "drop")

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))

sink("_data/sexsel-covariates.txt")
cat("Abundance covariates vs. water temperature and d13C over the same",
    "generations, 17 SN pools\n(_R/sexsel-covariates.R; Dryad",
    "doi:10.5061/dryad.79cnp5j2m -> _data/midge-size-dryad.csv)\n\n")
cat("wtemp: water-temperature anomaly (z within cohort); d13C: d13C minus",
    "cohort mean.\nEach is averaged over t-6..t-1 (hm_logN_6), t-1",
    "(logN_lag1), or t (logN).\n\n")
cat("Correlations (r Pearson, rho Spearman; p from cor.test, Pearson):\n")
print(as.data.frame(fmt(cor_tab)), row.names = FALSE)
cat("\nMissing generations (summed over pools):\n")
print(as.data.frame(miss_tab), row.names = FALSE)
cat("\nPer pool:\n")
print(as.data.frame(fmt(arrange(env_sum, covariate, pool))), row.names = FALSE)
sink()
