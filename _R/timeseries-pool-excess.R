#'
#' Excess noise e_j of the 4 non-SN trajectory pools (H-1-11, H-1-06,
#' KS-1-77, KS-1-11), for the simulation study (`_R/timeseries-design.md`,
#' section 7, item 7; owner, 2026-12-13: the pairwise-divergence fit of
#' `_R/pool-excess.R`, extended to the 21 trajectory pools).
#'
#' Pairwise divergence Δ_jk between the 21 pools (moment estimate from
#' reads with sampling variance for the pool's haplotypes and depth
#' removed, over mean e(1 - e); as in `_R/pool-excess.R` and
#' `_R/nonsn-pool-checks.R`), on the counts cached by
#' `_R/nonsn-pool-checks.R` (132,150 SNPs with depth >= 10 in all 22 pools;
#' KS-2-09-B dropped here). Then, by non-negative least squares,
#'
#'   A: Δ_jk = e_j + e_k + b |g_j - g_k|,
#'   B: Δ_jk = e_j + e_k + c |Dbase_j - Dbase_k|, Dbase = sum of 1 / (N + 1)
#'      over the generations from the first sample (design section 1).
#'
#' The SN pools' e_j from this fit are compared with `_data/pool-excess.txt`
#' (mp050 BayPass inputs of the first rerun, 17 SN pools), which the
#' simulation uses for the SN pools (design section 7, item 7).
#'
#' Writes `_data/timeseries-pool-excess.txt` and
#' `_data/timeseries-pool-excess.csv` (one row per pool).
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")
source("_bash/bin/tsim-functions.R")

pools <- read_lines("_bash/samples/trajectory-pools.txt")
sn <- read_lines("_bash/samples/time-pools.txt")
short <- \(x) str_remove(x, "_S[0-9]+$")
n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
hap <- 2L * n_adults$n_adults[match(pools, n_adults$pool)]
gens <- tsim_generations(read_csv("_data/tany-abundances.csv",
                                  show_col_types = FALSE))
pinfo <- tsim_pool_info(pools, hap, rep(0, length(pools)), gens)

cts <- read_rds(tany_dir("nonsn-checks", "counts.rds"))
stopifnot(all(pools %in% colnames(cts$ref)))
ref <- cts$ref[, pools]
dep <- cts$dep[, pools]
P <- ref / dep
e_bar <- rowMeans(P)
v <- e_bar * (1 - e_bar)
cc <- function(dp, h) 1 / dp + 1 / h - 1 / (dp * h)
J <- length(pools)
delta <- matrix(NA_real_, J, J)
for (j in 1:(J - 1)) for (k in (j + 1):J) {
    delta[j, k] <- delta[k, j] <-
        sum((P[, j] - P[, k])^2 - v * (cc(dep[, j], hap[j]) +
                                           cc(dep[, k], hap[k]))) / sum(v)
}

pr <- t(combn(J, 2))
y <- delta[pr]
fit_one <- function(dist) {
    X <- matrix(0, nrow(pr), J + 1)
    X[cbind(seq_len(nrow(pr)), pr[, 1])] <- 1
    X[cbind(seq_len(nrow(pr)), pr[, 2])] <- 1
    X[, J + 1] <- abs(dist[pr[, 1]] - dist[pr[, 2]])
    f <- nnls::nnls(X, y)
    list(e = f$x[1:J], drift = f$x[J + 1],
         r2 = 1 - sum((y - X %*% f$x)^2) / sum((y - mean(y))^2))
}
fA <- fit_one(pinfo$g)
fB <- fit_one(pinfo$Dbase_B)

old <- read_lines("_data/pool-excess.txt")
old <- old[grepl("^ *[0-9]+ +SN-", old)]
old <- read_table(I(old), col_names = c("i", "pool", "year", "haploid",
                                        "median_depth", "excess", "n_eff",
                                        "omega_diag"),
                  col_types = cols()) |>
    select(pool, excess_mp050 = excess)

res <- tibble(pool = pools, set = if_else(pools %in% sn, "SN", "non-SN"),
              haploid = hap, e_A = fA$e, e_B = fB$e) |>
    left_join(old, by = "pool")
write_csv(res, "_data/timeseries-pool-excess.csv")

out_file <- "_data/timeseries-pool-excess.txt"
sink(out_file)
cat("== Excess noise e_j of the 21 trajectory pools, pairwise-divergence fit\n")
cat(sprintf("%d SNPs (depth >= 10 in all pools); %d pairs\n", nrow(P),
            nrow(pr)))
cat(sprintf("A: b = %.3g per generation, R^2 %.4f; B: c = %.3g, R^2 %.4f\n",
            fA$drift, fA$r2, fB$drift, fB$r2))
cat("(drift estimates from 21 pools, for reference; the simulation's are",
    "from `_data/ne-model-check.txt`)\n\n")
res |>
    mutate(pool = short(pool),
           across(c(e_A, e_B, excess_mp050), \(x) signif(x, 3))) |>
    arrange(set, desc(e_A)) |>
    as.data.frame() |>
    print()
s <- filter(res, set == "SN")
cat(sprintf("\nSN pools, this fit (A) vs. `_data/pool-excess.txt`: Spearman %.3f; median ratio %.2f (range %.2f-%.2f)\n",
            cor(s$e_A, s$excess_mp050, method = "spearman"),
            median(s$e_A / s$excess_mp050), min(s$e_A / s$excess_mp050),
            max(s$e_A / s$excess_mp050)))
cat(sprintf("Largest |e_A - e_B| over pools: %.2g\n", max(abs(res$e_A - res$e_B))))
sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)
