#'
#' Inputs for choosing covariate windows (`_R/env-design.md`), from the
#' 1977–2015 series only (no allele frequencies):
#'
#'   1. Autocorrelation of log(1 + N), the water-temperature anomaly, and
#'      the δ13C anomaly at lags of 1–12 generations: how long each
#'      selective agent stays above or below its mean.
#'   2. Whether generations missing δ13C are low-abundance generations
#'      (Botsch et al. 2024: some generations had too few midges).
#'
#' Data: `_data/tany-abundances.csv` (SN trap) and
#' `_data/midge-size-dryad.csv` (Botsch et al. 2024 Dryad data;
#' temperature anomaly `wtempanomz`, z within cohort; δ13C centered within
#' cohort).
#'
#' Output: `_data/env-window-check.txt`.
#'

library(tidyverse)

dryad <- read_csv("_data/midge-size-dryad.csv", show_col_types = FALSE) |>
    mutate(gen = if_else(gen == "Overwintering", "a", "b")) |>
    group_by(gen) |>
    mutate(d13C = d13C - mean(d13C, na.rm = TRUE)) |>
    ungroup() |>
    select(year, gen, wtemp = wtempanomz, d13C)

ser <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    filter(year <= 2015) |>
    left_join(dryad, by = c("year", "gen"))
stopifnot(nrow(ser) == 78, !anyNA(ser$logN), !anyNA(ser$wtemp))

acf_tab <- map_dfr(c("logN", "wtemp", "d13C"), \(v) {
    a <- acf(ser[[v]], lag.max = 12, na.action = na.pass, plot = FALSE)
    tibble(series = v, lag = 1:12, r = as.numeric(a$acf)[-1])
}) |>
    pivot_wider(names_from = series, values_from = r)

miss <- ser |>
    mutate(d13C_missing = is.na(d13C))

sink("_data/env-window-check.txt")
cat("Series used for covariate windows, 78 generations 1977-2015",
    "(_R/env-window-check.R)\n\n")
cat("Autocorrelation by lag (generations; acf with NA passed):\n")
print(as.data.frame(mutate(acf_tab, across(-lag, \(x) round(x, 2)))),
      row.names = FALSE)
cat("\nGenerations missing d13C:\n")
print(as.data.frame(select(filter(miss, d13C_missing), year, gen, N)),
      row.names = FALSE)
cat("\nlog(1 + N) in generations with and without d13C:\n")
print(as.data.frame(summarize(group_by(miss, d13C_missing), n = n(),
                              median_logN = round(median(logN), 2),
                              min_logN = round(min(logN), 2))),
      row.names = FALSE)
sink()
