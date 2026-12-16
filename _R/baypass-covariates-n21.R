#'
#' BayPass covariate files for the 21-pool runs (tag `mp075n21`; owner,
#' 2026-12-16): the 17 SN pools plus H-1-11, H-1-06, KS-1-77, and KS-1-11
#' (`_bash/samples/trajectory-pools.txt`, the pool order of the
#' `time21` inputs), with abundance from the SN and KS traps summed per
#' generation (`_data/tany-abundances-snks.csv`, `_R/abundance-snks.R`).
#' Only the two single-generation abundance covariates (owner):
#'   logN_snks       log(1 + N) at the pool's generation t (larval
#'                   abundance; reported as logN_larval1)
#'   logN_lag1_snks  log(1 + N) at t - 1 (adult abundance at mating;
#'                   reported as logN_adult1). KS-1-77 (1977 a) has no
#'                   t - 1 (the counts start in 1977 a), so it is dropped
#'                   from this covariate's runs (`bin/baypass-drop-pools.sh`).
#'
#' Output, per covariate, in `_bash/03-select-time/covariates/`:
#'   <covariate>.txt    values of the pools used (one line)
#'   <covariate>.pools  1 (used) or 0 (dropped) for every pool in
#'                      `trajectory-pools.txt` order
#' and `_data/baypass-covariates-n21.csv`.
#'

library(tidyverse)

pools <- read_lines("_bash/samples/trajectory-pools.txt")
stopifnot(length(pools) == 21)

abund <- read_csv("_data/tany-abundances-snks.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number())
stopifnot(abund$year[1] == 1977, abund$gen[1] == "a")

m <- str_match(pools, "^([A-Z]+)-([12])-([0-9]{2})_")
cov_df <- tibble(pool = pools, site = m[, 2],
                 gen = c("a", "b")[as.integer(m[, 3])],
                 year = as.integer(m[, 4])) |>
    mutate(year = if_else(year < 70, 2000L + year, 1900L + year)) |>
    left_join(select(abund, year, gen, g, N, logN), by = c("year", "gen")) |>
    mutate(logN_snks = logN,
           logN_lag1_snks = abund$logN[match(g - 1L, abund$g)]) |>
    select(pool, site, year, gen, N, logN_snks, logN_lag1_snks)
stopifnot(!anyNA(cov_df$logN_snks),
          identical(cov_df$pool[is.na(cov_df$logN_lag1_snks)],
                    "KS-1-77_S47"))

covariates <- c("logN_snks", "logN_lag1_snks")
for (v in covariates) {
    used <- !is.na(cov_df[[v]])
    cov_df[[v]][used] |>
        round(4) |>
        paste(collapse = " ") |>
        write_lines(sprintf("_bash/03-select-time/covariates/%s.txt", v))
    paste(as.integer(used), collapse = " ") |>
        write_lines(sprintf("_bash/03-select-time/covariates/%s.pools", v))
}
write_csv(cov_df, "_data/baypass-covariates-n21.csv")

print(mutate(cov_df, across(where(is.double), \(x) round(x, 2))), n = Inf)
cat("r(larval, adult) over the 20 pools with both:",
    round(cor(cov_df$logN_snks, cov_df$logN_lag1_snks, use = "complete"), 2),
    "\n")
