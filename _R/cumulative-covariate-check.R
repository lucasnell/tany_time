#'
#' Under a model with a constant selection coefficient per unit of a
#' covariate and little drift (owner's Stan idea, 2026-12-11), an allele's
#' logit frequency in generation t follows the cumulative sum of the
#' covariate up to t, not its value at t (the BayPass covariate). How
#' different are the two at the sampled generations, how collinear is the
#' cumulative sum with time, and can larval (sum through t) and mating
#' (sum through t - 1) timing be told apart? Abundance only, log(1 + N)
#' from the SN trap, centered on its 1977-2015 mean.
#'
#' Pools: the 17 SN pools, and those plus the 5 non-SN pools predicted to
#' pass QC (`TODO.md`).
#'
#' Writes `_data/cumulative-covariate-check.txt`.
#'

library(tidyverse)

a <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number(),
           x = logN - mean(logN),
           C_larval = cumsum(x),
           C_mating = lag(C_larval, default = 0),
           C_raw = cumsum(logN))

pool_gen <- function(p) {
    m <- str_match(p, "^[A-Z]+-([12])-([0-9]{2})")
    yy <- as.integer(m[, 3])
    tibble(pool = p, year = if_else(yy < 70, 2000L + yy, 1900L + yy),
           gen = if_else(m[, 2] == "1", "a", "b"))
}
sn <- pool_gen(read_lines("_bash/samples/time-pools.txt"))
non_sn <- pool_gen(c("KS-1-77", "H-1-06", "KS-2-09-B", "H-1-11", "KS-1-11"))

summ <- function(d, label) {
    d <- left_join(d, a, by = c("year", "gen"))
    stopifnot(!anyNA(d$x))
    #' Cumulative sum after removing a linear time trend (a per-SNP trend
    #' term would absorb constant directional selection or the choice of
    #' centering).
    res <- residuals(lm(C_larval ~ g, data = d))
    tibble(pools = label, n = nrow(d),
           `cor(x_t, C_larval)` = cor(d$x, d$C_larval),
           `cor(x_t, C_larval detrended)` = cor(d$x, res),
           `cor(C_larval, generation)` = cor(d$C_larval, d$g),
           `cor(uncentered cumsum, generation)` = cor(d$C_raw, d$g),
           `cor(C_larval, C_mating)` = cor(d$C_larval, d$C_mating))
}

out <- bind_rows(summ(sn, "17 SN"), summ(bind_rows(sn, non_sn), "22 (+5 non-SN)")) |>
    pivot_longer(-c(pools, n), names_to = "statistic") |>
    pivot_wider(names_from = pools, values_from = value, id_cols = statistic) |>
    mutate(across(-statistic, \(z) sprintf("%.3f", z)))

out_file <- "_data/cumulative-covariate-check.txt"
sink(out_file, split = TRUE)
cat("== Covariate at t vs. its cumulative sum through t, at sampled generations\n")
cat("x_t: log(1 + N) at t minus its 1977-2015 mean; C_larval: sum of x through t;",
    "C_mating: through t - 1.\n")
print(as.data.frame(out), right = FALSE, row.names = FALSE)
sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
