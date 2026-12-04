#'
#' How the primary BayPass covariate `hm_logN_6` (log of the harmonic mean
#' of N + 1 over generations t−6..t−1) compares with other ways of
#' averaging abundance over the same window, for the 17 SN pools.
#'
#' Under additive selection whose coefficient is linear in a covariate x
#' (s_τ = b x_τ), the change in logit allele frequency over a window is
#' b Σ x_τ, so the matching summary is the arithmetic mean of x. With
#' x = log(1 + N), that is `am_logN_6`. The harmonic mean of N + 1 is
#' instead dominated by the smallest generation; `share_min` is the
#' fraction of Σ 1/(N + 1) that comes from that generation.
#'
#'   hm_logN_6    current covariate
#'   am_logN_6    mean of log(1 + N) over t−6..t−1
#'   min_logN_6   min of log(1 + N) over t−6..t−1
#'   ew_logN_h<k> exponentially weighted mean of log(1 + N) over t−12..t
#'                (weights halve every k generations, weight 1 at t)
#'   logN, logN_lag1  as in `_R/baypass-covariates.R`
#'
#' Output: `_data/abundance-averaging-check.txt`.
#'

library(tidyverse)

abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number())

covs <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    left_join(select(abund, year, gen, g), by = c("year", "gen"))
stopifnot(!anyNA(covs$g), nrow(covs) == 17, min(covs$g) > 12)

ew <- \(gi, h) {
    lags <- 0:12
    w <- 0.5^(lags / h)
    sum(w * abund$logN[match(gi - lags, abund$g)]) / sum(w)
}

avg_df <- covs |>
    rowwise() |>
    mutate(win = list(abund$N[match(g - 6:1, abund$g)]),
           hm_check = log(1 / mean(1 / (win + 1))),
           am_logN_6 = mean(log1p(win)),
           min_logN_6 = min(log1p(win)),
           share_min = max(1 / (win + 1)) / sum(1 / (win + 1)),
           ew_logN_h1 = ew(g, 1),
           ew_logN_h2 = ew(g, 2),
           ew_logN_h3 = ew(g, 3)) |>
    ungroup()
stopifnot(isTRUE(all.equal(avg_df$hm_check, avg_df$hm_logN_6)))

vars <- c("hm_logN_6", "am_logN_6", "min_logN_6", "logN", "logN_lag1",
          "ew_logN_h1", "ew_logN_h2", "ew_logN_h3")

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))

sink("_data/abundance-averaging-check.txt")
cat("Ways of averaging abundance over the window before each pool,",
    "17 SN pools\n(_R/abundance-averaging-check.R)\n\n")
cat("Pearson correlations:\n")
print(round(cor(select(avg_df, all_of(vars))), 2))
cat("\nShare of sum 1/(N+1) over t-6..t-1 from the smallest generation:\n")
q <- quantile(avg_df$share_min, c(0, 0.25, 0.5, 0.75, 1))
cat(paste0(c("min", "q25", "median", "q75", "max"), " ", round(q, 2),
           collapse = ", "), "\n", sep = "")
cat("\nPer pool:\n")
print(as.data.frame(fmt(select(avg_df, pool, all_of(vars), share_min))),
      row.names = FALSE)
sink()
