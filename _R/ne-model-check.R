#'
#' Does drift between SN pools follow trap abundance, as it would if Ne
#' tracked census size, or accumulate evenly in time (constant Ne)?
#' (Owner, 2026-12-11: the trajectory model in `_R/timeseries-design.md`
#' is pitched around crashes but assumed a constant Ne.)
#'
#' Pairwise divergence Δ_jk between the 17 SN pools as in
#' `_R/pool-excess.R` (moment estimate from reads, pool and read sampling
#' removed; mp050 BayPass inputs of the first rerun, 3 subsamples), fit by
#' non-negative least squares to
#'   A (constant Ne):  Δ_jk = e_j + e_k + b × (generations between them)
#'   B (Ne ∝ N + m):   Δ_jk = e_j + e_k + c × Σ_u 1 / (N_u + m)
#'   A + B:            both drift terms
#' where e_j is pool j's excess, N_u the SN trap count of generation u,
#' and the sum runs over the parent generations u = t_j, ..., t_k − 1
#' between the earlier pool (t_j) and the later (t_k). Under B, drift in
#' the generation bred by u is 1 / (2 Ne_u) with Ne_u = (N_u + m) / (2 c).
#' m = 1, 10, 100: trap counts reach 0 (2004 b), so the floor m sets how
#' much a crash dominates; there is no independent basis for it.
#'
#' AIC here treats the 136 pairwise divergences as independent, which
#' they aren't (17 pools), so differences in AIC are only a rough guide.
#'
#' Writes `_data/ne-model-check.txt`.
#'
#' With `ABUND=snks` in the environment, N is the SN + KS count summed per
#' generation (`_data/tany-abundances-snks.csv`, `_R/abundance-snks.R`;
#' owner, 2026-12-16), over the same years (1977-2015), and the output is
#' `_data/ne-model-check-snks.txt`:
#'   ABUND=snks Rscript _R/ne-model-check.R
#'

library(tidyverse)

ARCHIVE_18POOLS <- TRUE
source("_R/data-dir.R")

snks <- Sys.getenv("ABUND") == "snks"
out_file <- if (snks) "_data/ne-model-check-snks.txt" else
    "_data/ne-model-check.txt"

pools18 <- read_lines("_bash/samples/time-pools-18.txt")
keep <- pools18 != "SN-1-95_S59"
pools <- pools18[keep]
J <- length(pools)



# =============================================================================*
# ---- divergence (as in _R/pool-excess.R) ----
# =============================================================================*

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp050_3.tar.gz"), exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp050")
g <- map(1:3, \(k) data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                                     header = FALSE) |> as.matrix()) |>
    do.call(what = rbind)
hap <- read_lines(file.path(d, "tany.poolsize")) |>
    str_split_1(" ") |>
    as.integer()
unlink(tmp, recursive = TRUE)
ref <- g[, seq(1, ncol(g), 2)][, keep]
dep <- (g[, seq(1, ncol(g), 2)] + g[, seq(2, ncol(g), 2)])[, keep]
hap <- hap[keep]
rm(g)

p_all <- ifelse(dep > 0, ref / pmax(dep, 1), NA_real_)
e_all <- rowMeans(p_all, na.rm = TRUE)
v_all <- e_all * (1 - e_all)
cc <- function(dp, h) 1 / pmax(dp, 1) + 1 / h - 1 / (pmax(dp, 1) * h)
delta <- matrix(NA_real_, J, J)
for (j in 1:(J - 1)) {
    for (k in (j + 1):J) {
        b <- dep[, j] > 0 & dep[, k] > 0
        delta[j, k] <- delta[k, j] <-
            sum((p_all[b, j] - p_all[b, k])^2 -
                    v_all[b] * (cc(dep[b, j], hap[j]) + cc(dep[b, k], hap[k]))) /
            sum(v_all[b])
    }
}

#' Generation index: 1977 a = 0, as in `_R/pool-excess.R`.
t_pool <- 2L * (as.integer(str_match(pools, "^SN-[12]-(\\d{2})")[, 2]) |>
                    (\(yy) ifelse(yy < 70, 2000L, 1900L) + yy)() - 1977L) +
    as.integer(str_match(pools, "^SN-([12])-")[, 2]) - 1L
abund <- if (snks) {
    read_csv("_data/tany-abundances-snks.csv", show_col_types = FALSE) |>
        filter(year <= 2015)
} else {
    read_csv("_data/tany-abundances.csv", show_col_types = FALSE)
}
abund <- abund |>
    arrange(year, gen) |>
    mutate(t = row_number() - 1L)
stopifnot(all(t_pool %in% abund$t))



# =============================================================================*
# ---- fits ----
# =============================================================================*

pr <- t(combn(J, 2))
y <- delta[pr]
t1 <- pmin(t_pool[pr[, 1]], t_pool[pr[, 2]])
t2 <- pmax(t_pool[pr[, 1]], t_pool[pr[, 2]])
E <- matrix(0, nrow(pr), J)
E[cbind(seq_len(nrow(pr)), pr[, 1])] <- 1
E[cbind(seq_len(nrow(pr)), pr[, 2])] <- 1
gens <- t2 - t1
inv_sum <- function(m) {
    w <- 1 / (abund$N + m)
    map2_dbl(t1, t2, \(a, b) sum(w[abund$t >= a & abund$t < b]))
}

fit_one <- function(model, X) {
    f <- nnls::nnls(cbind(E, X), y)
    k <- ncol(E) + sum(colSums(abs(X)) > 0)
    sse <- sum((y - cbind(E, X) %*% f$x)^2)
    n <- length(y)
    tibble(model = model, n_par = k, sse = sse,
           aic = n * log(sse / n) + 2 * k,
           drift_coefs = paste(signif(f$x[-(1:J)], 3), collapse = ", "))
}
fits <- bind_rows(
    fit_one("none (excess only)", matrix(0, length(y), 1)),
    fit_one("A: constant Ne", cbind(gens)),
    fit_one("B: Ne ∝ N + 1", cbind(inv_sum(1))),
    fit_one("B: Ne ∝ N + 10", cbind(inv_sum(10))),
    fit_one("B: Ne ∝ N + 100", cbind(inv_sum(100))),
    fit_one("A + B (N + 1)", cbind(gens, inv_sum(1))),
    fit_one("A + B (N + 10)", cbind(gens, inv_sum(10)))) |>
    mutate(delta_aic = aic - min(aic))

#' Which pairs span the 2003-2005 crash (and so carry most of B's drift)?
span <- t1 < abund$t[abund$year == 2003 & abund$gen == "a"] &
    t2 > abund$t[abund$year == 2005 & abund$gen == "b"]



# =============================================================================*
# ---- report ----
# =============================================================================*

sink(out_file, split = TRUE)
cat("== Drift between the 17 SN pools: constant Ne vs. Ne tracking trap",
    "abundance\n")
cat(nrow(pr), "pairs;", sum(span), "span the 2003-2005 crash.",
    "SD of the divergences", signif(sd(y), 3), "\n")
cat("drift_coefs: b (per generation) for A; c for B (Ne_u = (N_u + m) / (2c)).\n\n")
fits |>
    mutate(sse = signif(sse, 4), aic = round(aic, 1),
           delta_aic = round(delta_aic, 1)) |>
    as.data.frame() |>
    print(right = FALSE, row.names = FALSE)
#' Implied Ne under B (m = 1) at the crash and at the median count.
cB <- nnls::nnls(cbind(E, inv_sum(1)), y)$x[J + 1]
if (cB > 0) {
    if (snks) cat("\nN: SN + KS summed per generation (smallest:",
                  min(abund$N), ")")
    cat("\nUnder B (m = 1): Ne at N = 0", if (!snks) "(2004 b)",
        signif(1 / (2 * cB), 3),
        if (snks) paste("; at the smallest count",
                        signif((min(abund$N) + 1) / (2 * cB), 3)),
        "; at the median count", signif((median(abund$N) + 1) / (2 * cB), 3),
        "\n")
}
sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
