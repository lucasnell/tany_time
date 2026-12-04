#'
#' Write the BayPass covariate files for `_bash/03-select-time/03-baypass-beta`.
#' Each covariate runs in its own job, because BayPass's AUX model with
#' several covariates in one file fits a multiple regression (manual v3.1,
#' section 6.2), not one test per covariate.
#'
#' 2026-11 rerun (owner's choices, 2026-11-04):
#'   hm_logN_6  log of the harmonic mean of (N + 1) over the 6 generations
#'              before the pool's (t−6..t−1). Primary in that rerun; its
#'              effective-size rationale doesn't carry over to selection
#'              (`_R/env-design.md`, section 1), but its runs and PODs stay.
#'   logN       log(1 + N) at t (= larval abundance, w = 1, below).
#'   logN_lag1  log(1 + N) at t−1 (= adult abundance, w = 1, below).
#'
#' Covariate timing by mechanism (`_R/env-design.md`; owner, 2026-12-04).
#' w = generations averaged (arithmetic mean); larval windows end at the
#' pool's generation t, adult (mating) windows at t−1; w = 1 and 6 only.
#'   logN_adult6   mean of log(1 + N) over t−6..t−1
#'   logN_larval6  mean of log(1 + N) over t−5..t
#'   wtemp_1       water-temperature anomaly at t (`wtempanomz`, z within
#'                 cohort; mean over the generation's larval period)
#'   wtemp_6       mean of the anomaly over t−5..t
#'   d13C_1        δ13C minus its cohort mean, at t; SN-1-02_S55 has no
#'                 value and is dropped from this covariate's runs
#'   d13C_6        mean of the observed δ13C anomalies over t−5..t
#'                 (generations without δ13C, mostly crashes, are skipped,
#'                 not imputed; every pool has at least one)
#'   cohort        1 for `b` (after mid-July), 0 for `a`
#'
#' N is the SN trap count (`_data/tany-abundances.csv`). Temperature and
#' δ13C are from Botsch et al. 2024 (Dryad doi:10.5061/dryad.79cnp5j2m,
#' `_data/midge-size-dryad.csv`). Values are in the order of
#' `_bash/samples/time-pools.txt`, the pool order of the BayPass inputs;
#' BayPass scales each covariate to mean 0 and SD 1. Reads no allele
#' frequencies. Drafts and alternatives: `_R/crash-covariate-drafts.R`.
#'
#' Output, per covariate, in `_bash/03-select-time/covariates/`:
#'   <covariate>.txt    values of the pools used (one line, space separated)
#'   <covariate>.pools  1 (used) or 0 (dropped) for every pool in
#'                      `time-pools.txt` order (`bin/baypass-drop-pools.sh`)
#' and `_data/baypass-covariates.csv` (all covariates; NA = pool dropped).
#'

library(tidyverse)

pools <- read_lines("_bash/samples/time-pools.txt")

dryad <- read_csv("_data/midge-size-dryad.csv", show_col_types = FALSE) |>
    mutate(gen = if_else(gen == "Overwintering", "a", "b")) |>
    group_by(gen) |>
    mutate(d13C = d13C - mean(d13C, na.rm = TRUE)) |>
    ungroup() |>
    select(year, gen, wtemp = wtempanomz, d13C)

abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number()) |>
    left_join(dryad, by = c("year", "gen"))
stopifnot(nrow(abund) == n_distinct(abund$g))

#' Values of column `v` for generations `gs`; fails if a generation is
#' absent from the series.
at <- \(gs, v) {
    i <- match(gs, abund$g)
    stopifnot(!anyNA(i))
    abund[[v]][i]
}
mean_obs <- \(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

cov_df <- tibble(pool = pools) |>
    mutate(gen = if_else(str_sub(pool, 4, 4) == "1", "a", "b"),
           yy = as.integer(str_sub(pool, 6, 7)),
           year = if_else(yy < 70, 2000L + yy, 1900L + yy)) |>
    left_join(select(abund, year, gen, g, N, logN), by = c("year", "gen")) |>
    (\(d) { stopifnot(!anyNA(d$g)); d })() |>
    rowwise() |>
    mutate(hm_logN_6 = log(1 / mean(1 / (at(g - 6:1, "N") + 1))),
           logN_lag1 = at(g - 1, "logN"),
           logN_adult6 = mean(at(g - 6:1, "logN")),
           logN_larval6 = mean(at(g - 5:0, "logN")),
           wtemp_1 = at(g, "wtemp"),
           wtemp_6 = mean(at(g - 5:0, "wtemp")),
           d13C_1 = at(g, "d13C"),
           d13C_6 = mean_obs(at(g - 5:0, "d13C")),
           d13C_6_n_obs = sum(!is.na(at(g - 5:0, "d13C")))) |>
    ungroup() |>
    mutate(cohort = as.integer(gen == "b")) |>
    select(pool, year, gen, N, hm_logN_6, logN, logN_lag1, logN_adult6,
           logN_larval6, wtemp_1, wtemp_6, d13C_1, d13C_6, d13C_6_n_obs,
           cohort)

covariates <- c("hm_logN_6", "logN", "logN_lag1", "logN_adult6",
                "logN_larval6", "wtemp_1", "wtemp_6", "d13C_1", "d13C_6",
                "cohort")

stopifnot(nrow(cov_df) == length(pools),
          !anyNA(select(cov_df, all_of(setdiff(covariates, "d13C_1")))),
          identical(cov_df$pool[is.na(cov_df$d13C_1)], "SN-1-02_S55"))

dir.create("_bash/03-select-time/covariates", showWarnings = FALSE)
for (v in covariates) {
    used <- !is.na(cov_df[[v]])
    cov_df[[v]][used] |>
        round(4) |>
        paste(collapse = " ") |>
        write_lines(sprintf("_bash/03-select-time/covariates/%s.txt", v))
    paste(as.integer(used), collapse = " ") |>
        write_lines(sprintf("_bash/03-select-time/covariates/%s.pools", v))
}
write_csv(cov_df, "_data/baypass-covariates.csv")

print(mutate(cov_df, across(where(is.double), \(x) round(x, 2))), n = Inf,
      width = Inf)
print(round(cor(select(cov_df, all_of(covariates)),
                use = "pairwise.complete.obs"), 2))
