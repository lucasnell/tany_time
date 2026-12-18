#'
#' Lower bound on effective size during the crashes (`_R/ne-bound-design.md`,
#' owner, 2026-12-17). Pairwise divergence between the 17 SN pools fit by
#' NNLS to
#'   Δ_jk = e_j + e_k + b × (normal generations between) + d × (crash
#'          generations between),
#' with Ne_normal = 1 / (2 b) and Ne_crash = 1 / (2 d); one-sided 97.5%
#' lower bound of Ne_crash from a 1-Mb block bootstrap (1,000 resamples).
#'
#' Writes `_data/ne-bound.txt`, `_data/ne-bound.csv` (crash model), and
#' `_data/ne-bound-const.csv` (constant-Ne model).
#'

library(tidyverse)
source("_R/data-dir.R")
options(width = 120)
set.seed(20261217)

out_txt <- "_data/ne-bound.txt"
n_boot <- 1000
n_placebo <- 2000
block_bp <- 1e6

pools <- read_lines("_bash/samples/time-pools.txt")
J <- length(pools)
t_pool <- tibble(pool = pools) |>
    mutate(g = as.integer(str_match(pool, "^SN-([12])-")[, 2]),
           yy = as.integer(str_match(pool, "^SN-[12]-([0-9]{2})")[, 2]),
           year = if_else(yy < 70, 2000L + yy, 1900L + yy),
           gen = c("a", "b")[g],
           t = 2L * (year - 1977L) + g - 1L)

#' Crash definitions (design sections 1 and 4): generation index from
#' 1977 a = 0.
snks <- read_csv("_data/tany-abundances-snks.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(t = row_number() - 1L)
sn_old <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(t = row_number() - 1L)
crash_defs <- list(
    `SN + KS < 1,000 (primary)` = snks$t[snks$N < 1000],
    `SN + KS < 100` = snks$t[snks$N < 100],
    `SN alone < 100` = sn_old$t[sn_old$N < 100])

#' Per-SNP divergence terms, summed per pair and block.
pair_block_sums <- function(tag) {
    tmp <- tempfile()
    untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s_3.tar.gz", tag)),
          exdir = tmp)
    d <- file.path(tmp, paste0("baypass-inputs_", tag))
    g <- map(1:3, \(k) data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                                         header = FALSE) |> as.matrix()) |>
        do.call(what = rbind)
    det <- map(1:3, \(k) read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                                    col_names = c("contig", "pos", "ref", "alt"),
                                    col_types = "cdcc")) |>
        list_rbind()
    hap <- read_lines(file.path(d, "tany.poolsize")) |>
        str_trim() |>
        str_split_1(" +") |>
        as.integer()
    unlink(tmp, recursive = TRUE)
    stopifnot(nrow(det) == nrow(g), length(hap) == J)
    block <- paste(det$contig, det$pos %/% block_bp)
    bi <- as.integer(factor(block))
    ref <- g[, seq(1, ncol(g), 2)]
    dep <- ref + g[, seq(2, ncol(g), 2)]
    rm(g)
    p_all <- ifelse(dep > 0, ref / pmax(dep, 1), NA_real_)
    e_all <- rowMeans(p_all, na.rm = TRUE)
    v_all <- e_all * (1 - e_all)
    cc <- function(dp, h) 1 / pmax(dp, 1) + 1 / h - 1 / (pmax(dp, 1) * h)
    prs <- t(combn(J, 2))
    num <- den <- matrix(0, max(bi), nrow(prs))
    for (i in seq_len(nrow(prs))) {
        j <- prs[i, 1]; k <- prs[i, 2]
        b <- dep[, j] > 0 & dep[, k] > 0
        x <- (p_all[b, j] - p_all[b, k])^2 -
            v_all[b] * (cc(dep[b, j], hap[j]) + cc(dep[b, k], hap[k]))
        num[, i] <- tabulate_sum(bi[b], x, max(bi))
        den[, i] <- tabulate_sum(bi[b], v_all[b], max(bi))
    }
    list(prs = prs, num = num, den = den, n_snps = nrow(det),
         n_blocks = max(bi))
}
tabulate_sum <- function(idx, x, n) {
    out <- numeric(n)
    s <- rowsum(x, idx)
    out[as.integer(rownames(s))] <- s[, 1]
    out
}

#' Design matrix for one crash definition.
design <- function(prs, crash_t) {
    t1 <- pmin(t_pool$t[prs[, 1]], t_pool$t[prs[, 2]])
    t2 <- pmax(t_pool$t[prs[, 1]], t_pool$t[prs[, 2]])
    n_crash <- map2_int(t1, t2, \(a, b) sum(crash_t >= a & crash_t < b))
    E <- matrix(0, nrow(prs), J)
    E[cbind(seq_len(nrow(prs)), prs[, 1])] <- 1
    E[cbind(seq_len(nrow(prs)), prs[, 2])] <- 1
    list(E = E, normal = (t2 - t1) - n_crash, crash = n_crash)
}
fit <- function(y, X) {
    f <- nnls::nnls(X, y)
    f$x[-(1:J)]
}

run_tag <- function(tag) {
    s <- pair_block_sums(tag)
    delta <- colSums(s$num) / colSums(s$den)
    boot_idx <- replicate(n_boot, sample.int(s$n_blocks, replace = TRUE),
                          simplify = FALSE)
    boot_delta <- map(boot_idx, \(ix) {
        colSums(s$num[ix, , drop = FALSE]) / colSums(s$den[ix, , drop = FALSE])
    })
    res <- imap(crash_defs, \(ct, nm) {
        dz <- design(s$prs, ct)
        X <- cbind(dz$E, dz$normal, dz$crash)
        est <- fit(delta, X)
        bt <- map(boot_delta, \(y) fit(y, X)) |> do.call(what = rbind)
        tibble(tag = tag, crash_def = nm,
               crash_gens_1992_2015 = sum(ct >= min(t_pool$t) &
                                              ct < max(t_pool$t)),
               pairs_spanning = sum(dz$crash > 0),
               b = est[1], d = est[2],
               d_q975 = quantile(bt[, 2], 0.975),
               d_zero_share = mean(bt[, 2] == 0),
               b_q025 = quantile(bt[, 1], 0.025),
               b_q975 = quantile(bt[, 1], 0.975))
    }) |>
        list_rbind()
    #' Constant-Ne model alone (no crash term), for Ne_normal.
    dz <- design(s$prs, integer())
    X <- cbind(dz$E, dz$normal)
    est <- fit(delta, X)
    bt <- map_dbl(boot_delta, \(y) fit(y, X))
    const <- tibble(tag = tag, b = est, b_q025 = quantile(bt, 0.025),
                    b_q975 = quantile(bt, 0.975))
    #' Placebo (added after the first results, 2026-12-17): the crash
    #' term given to random sets of generations of the same size as the
    #' primary definition, drawn from the generations between the first
    #' and last pool. Does a fit this good need the real crash timing?
    ct <- crash_defs[[1]]
    span <- min(t_pool$t):(max(t_pool$t) - 1L)
    k <- sum(ct %in% span)
    sse <- \(y, X) sum((y - X %*% nnls::nnls(X, y)$x)^2)
    dz <- design(s$prs, ct)
    X <- cbind(dz$E, dz$normal, dz$crash)
    obs_sse <- sse(delta, X)
    obs_d <- fit(delta, X)[2]
    plac <- map(seq_len(n_placebo), \(i) {
        pt <- sample(span, k)
        dz <- design(s$prs, pt)
        X <- cbind(dz$E, dz$normal, dz$crash)
        c(sse = sse(delta, X), d = fit(delta, X)[2])
    }) |> do.call(what = rbind)
    placebo <- tibble(tag = tag, k = k, obs_d = obs_d,
                      placebo_d_median = median(plac[, "d"]),
                      obs_sse = obs_sse,
                      placebo_sse_median = median(plac[, "sse"]),
                      p_sse = (1 + sum(plac[, "sse"] <= obs_sse)) /
                          (1 + n_placebo),
                      p_d = (1 + sum(plac[, "d"] >= obs_d)) / (1 + n_placebo))
    list(res = res, const = const, placebo = placebo, n_snps = s$n_snps,
         n_blocks = s$n_blocks)
}

out <- map(c("mp050", "mp075"), run_tag)
res <- map(out, "res") |> list_rbind() |>
    mutate(Ne_crash_est = ifelse(d > 0, 1 / (2 * d), Inf),
           Ne_crash_lower = 1 / (2 * d_q975),
           Ne_normal_est = ifelse(b > 0, 1 / (2 * b), Inf),
           Ne_normal_lower = 1 / (2 * b_q975))
const <- map(out, "const") |> list_rbind() |>
    mutate(Ne_est = ifelse(b > 0, 1 / (2 * b), Inf),
           Ne_lower = 1 / (2 * b_q975),
           Ne_upper = ifelse(b_q025 > 0, 1 / (2 * b_q025), Inf))

#' For the figure (`_R/plot-ne-crash.R`):
write_csv(res, "_data/ne-bound.csv")
write_csv(const, "_data/ne-bound-const.csv")

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))
sink(out_txt)
cat("Lower bound on effective size during the crashes (_R/ne-bound.R;",
    "design _R/ne-bound-design.md)\n\n")
cat("Delta_jk = e_j + e_k + b x normal generations + d x crash generations",
    "(NNLS); Ne = 1 / (2 x drift\nper generation). Bootstrap:", n_boot,
    "resamples of 1-Mb blocks; lower bounds are one-sided 97.5%.\n")
walk(out, \(o) cat(o$res$tag[1], ": SNPs", o$n_snps, "; blocks",
                   o$n_blocks, "\n"))
cat("Crash generations (generation t, from 1977 a = 0) by definition:\n")
iwalk(crash_defs, \(ct, nm) {
    yrs <- snks |> filter(t %in% ct, year >= 1992, year <= 2015) |>
        mutate(lab = paste0(year, gen)) |> pull(lab)
    cat("  ", nm, ": ", paste(yrs, collapse = " "), "\n", sep = "")
})
cat("\n== Crash model\n")
res |>
    select(tag, crash_def, crash_gens_1992_2015, pairs_spanning, d,
           d_q975, d_zero_share, Ne_crash_est, Ne_crash_lower, b,
           Ne_normal_est, Ne_normal_lower) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nd_zero_share: share of bootstrap fits with d = 0 (no extra drift in",
    "crash generations).\n")
cat("\n== Placebo (added after the first results): crash term on", n_placebo,
    "random sets of the same\nnumber of generations between the first and",
    "last pool; p_sse: share fitting at least as\nwell (lower SSE); p_d:",
    "share with a crash coefficient at least as large\n")
map(out, "placebo") |> list_rbind() |> fmt() |> as.data.frame() |>
    print(row.names = FALSE)
cat("\n== Constant-Ne model (no crash term)\n")
const |> fmt() |> as.data.frame() |> print(row.names = FALSE)
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
