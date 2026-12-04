#'
#' Candidate environmental covariates for BayPass, from the drivers of
#' wing length in Botsch et al. 2024 (Glob Change Biol 30:e17014; Zotero
#' `EJ6JMT2E`): water temperature, δ13C (food quality), cohort, and a
#' time trend. Checks, for the 17 SN pools, how much each covariate is
#' missing, how strongly the candidates correlate with each other and with
#' the abundance covariates, and the variance inflation factor (VIF) each
#' would have in a joint regression. Reads no allele frequencies.
#'
#' Data: Botsch et al., Dryad doi:10.5061/dryad.79cnp5j2m, copied to
#' `_data/midge-size-dryad.csv`. In that data set a generation's water
#' temperature is the mean over its larval development (summer cohort,
#' `b`: 1 June to 1 August; overwintering cohort, `a`: 2 August to ice-on
#' of the year before plus ice-off to 31 May), and δ13C is measured on
#' that generation's adults. So the same-generation (t) values describe the
#' environment the sampled adults grew up in; lag 1 (t−1) is the parents'.
#'
#'   wtemp_raw   mean water temperature (°C), not centered by cohort
#'   wtemp       `wtempanomz` (z-scored within cohort)
#'   d13C        δ13C minus its cohort mean (NA where not measured)
#'   *_lag1      the same for generation t−1
#'   *_6         mean over t−6..t−1 (the window of `hm_logN_6`), with the
#'               number of generations missing
#'   am_logN_6   mean of log(1 + N) over t−6..t−1 (A-adult, w = 6,
#'               `_R/env-design.md`)
#'   wtemp_w2, wtemp_w6  mean of `wtempanomz` over t−1..t and t−5..t
#'               (model T at w = 2 and 6)
#'   year        calendar year + 0.5 for `b` (time trend)
#'   cohort      1 for `b`, 0 for `a`
#'
#' Output: `_data/env-covariate-check.txt`.
#'

library(tidyverse)

dryad <- read_csv("_data/midge-size-dryad.csv", show_col_types = FALSE) |>
    mutate(gen = if_else(gen == "Overwintering", "a", "b")) |>
    group_by(gen) |>
    mutate(d13C_anom = d13C - mean(d13C, na.rm = TRUE)) |>
    ungroup() |>
    select(year, gen, wtemp_raw = mean_wtemp, wtemp = wtempanomz,
           d13C = d13C_anom)

abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number()) |>
    left_join(dryad, by = c("year", "gen"))
stopifnot(nrow(abund) == n_distinct(abund$g))

covs <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    left_join(select(abund, year, gen, g), by = c("year", "gen"))
stopifnot(!anyNA(covs$g), nrow(covs) == 17)

env_at <- \(gs, v) {
    x <- abund[[v]][match(gs, abund$g)]
    c(value = if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE),
      miss = sum(is.na(x)))
}

env_df <- covs |>
    rowwise() |>
    mutate(wtemp_raw_t = env_at(g, "wtemp_raw")[["value"]],
           wtemp_t = env_at(g, "wtemp")[["value"]],
           d13C_t = env_at(g, "d13C")[["value"]],
           wtemp_lag1 = env_at(g - 1, "wtemp")[["value"]],
           d13C_lag1 = env_at(g - 1, "d13C")[["value"]],
           wtemp_6 = env_at(g - 6:1, "wtemp")[["value"]],
           d13C_6 = env_at(g - 6:1, "d13C")[["value"]],
           d13C_6_miss = env_at(g - 6:1, "d13C")[["miss"]],
           am_logN_6 = env_at(g - 6:1, "logN")[["value"]],
           wtemp_w2 = env_at(g - 1:0, "wtemp")[["value"]],
           wtemp_w6 = env_at(g - 5:0, "wtemp")[["value"]]) |>
    ungroup() |>
    mutate(year_t = year + if_else(gen == "b", 0.5, 0),
           cohort = as.integer(gen == "b"))

env_vars <- c("wtemp_raw_t", "wtemp_t", "wtemp_w2", "wtemp_w6", "wtemp_lag1",
              "wtemp_6",
              "d13C_t", "d13C_lag1", "d13C_6", "year_t", "cohort")
abund_vars <- c("hm_logN_6", "am_logN_6", "logN", "logN_lag1")

miss_tab <- tibble(covariate = env_vars,
                   pools_missing = map_int(env_vars,
                                           \(v) sum(is.na(env_df[[v]]))),
                   pools_missing_which = map_chr(env_vars, \(v) {
                       p <- env_df$pool[is.na(env_df[[v]])]
                       if (length(p) == 0) "-" else paste(p, collapse = " ")
                   }))

cor_mat <- cor(select(env_df, all_of(c(abund_vars, env_vars))),
               use = "pairwise.complete.obs")

#' VIF of each covariate in candidate joint models (complete pools only).
#' VIF_j = 1 / (1 − R²_j), R²_j from regressing covariate j on the others.
vif <- \(vars) {
    d <- drop_na(select(env_df, all_of(vars)))
    map_dfr(vars, \(v) {
        r2 <- summary(lm(reformulate(setdiff(vars, v), v), data = d))$r.squared
        tibble(covariate = v, vif = 1 / (1 - r2))
    }) |>
        mutate(n_pools = nrow(d))
}
models <- list(
    "am_logN_6 + wtemp_w2 (design draft J)" = c("am_logN_6", "wtemp_w2"),
    "am_logN_6 + wtemp_w6" = c("am_logN_6", "wtemp_w6"),
    "hm_logN_6 + wtemp_lag1 + d13C_lag1" =
        c("hm_logN_6", "wtemp_lag1", "d13C_lag1"),
    "hm_logN_6 + wtemp_6 + d13C_6" = c("hm_logN_6", "wtemp_6", "d13C_6"),
    "hm_logN_6 + wtemp_t + d13C_t" = c("hm_logN_6", "wtemp_t", "d13C_t"),
    "hm_logN_6 + wtemp_lag1 + d13C_lag1 + year_t + cohort" =
        c("hm_logN_6", "wtemp_lag1", "d13C_lag1", "year_t", "cohort"),
    "logN + wtemp_t + d13C_t + year_t + cohort" =
        c("logN", "wtemp_t", "d13C_t", "year_t", "cohort"))
vif_tab <- imap_dfr(models, \(vars, nm) mutate(vif(vars), model = nm)) |>
    select(model, n_pools, covariate, vif)

fmt <- \(d) mutate(d, across(where(is.double) & !any_of("year_t"),
                                   \(x) signif(x, 3)))

sink("_data/env-covariate-check.txt")
cat("Candidate environmental covariates for BayPass, 17 SN pools\n",
    "(_R/env-covariate-check.R; Botsch et al. 2024 Dryad data,\n",
    "_data/midge-size-dryad.csv)\n\n", sep = "")
cat("Water temperature and d13C at t describe the sampled generation's",
    "larval period;\nlag1 is the parents' (t-1); _6 is the mean over",
    "t-6..t-1. wtemp is z within cohort;\nd13C is centered within cohort;",
    "wtemp_raw_t is not centered.\n\n")
cat("Cohort means of raw water temperature (deg C), all 78 generations:\n")
print(as.data.frame(fmt(summarize(group_by(dryad, gen),
                                  mean = mean(wtemp_raw),
                                  sd = sd(wtemp_raw)))), row.names = FALSE)
cat("\nPools missing each covariate (the BayPass manual\n",
    "describes no handling of missing covariate values):\n", sep = "")
print(as.data.frame(miss_tab), row.names = FALSE)
cat("\nGenerations missing d13C within the 6-generation window (sum over",
    "pools):", sum(env_df$d13C_6_miss), "of", paste0(6 * nrow(env_df), "\n"))
cat("\nPearson correlations (pairwise complete pools):\n")
print(round(cor_mat, 2))
cat("\nVIF in candidate joint models (pools with complete covariates):\n")
print(as.data.frame(fmt(vif_tab)), row.names = FALSE)
cat("\nPer pool:\n")
print(as.data.frame(fmt(select(env_df, pool, all_of(abund_vars),
                               all_of(env_vars), d13C_6_miss))),
      row.names = FALSE)
sink()
