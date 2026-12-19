#'
#' Checks of the load-per-midge test (`_R/kraken-crash-design.md`,
#' section 8; `_R/kraken-crash.R`), added 2026-12-19 after the results.
#' Post hoc: not part of the approved design.
#'
#' The four pools with fewer than 40 males (SN-1-13, SN-1-97, SN-2-97,
#' KS-1-11) all come from low-abundance generations, so pool size and
#' DNA input are confounded with abundance. Small inputs raise the share
#' of reagent and handling contaminants. Checks:
#'   1. Signs of b across all tested genera (a shared shift points to a
#'      pool-level cause, not a taxon-specific one).
#'   2. b with log(number of males) added (Freedman–Lane permutation).
#'   3. b using only the 17 pools of 40 males.
#'   4. b with log(DNA yield) added, and with log(yield per male) added
#'      (`_data/dna-yields.csv`, from `_R/dna-yields.R`). Yield is the
#'      DNA recovered from a pool: low-yield pools are where reagent and
#'      handling contaminants make up the largest share of reads.
#'
#' Reads `_data/kraken-crash.csv` (for the tested taxa),
#' `tany_dir("kraken")` via the same per-pool table rebuilt by sourcing
#' `_R/kraken-crash.R`. Writes `_data/kraken-load-check.txt`.
#'

suppressMessages(source("_R/kraken-crash.R"))
set.seed(20261219)

out <- "_data/kraken-load-check.txt"
yld <- read_csv("_data/dna-yields.csv", show_col_types = FALSE) |>
    select(pool_id = pool, yield_ng)
qc <- bind_rows(read_csv("_data/pool-qc.csv", show_col_types = FALSE),
                read_csv("_data/pool-qc-extra.csv", show_col_types = FALSE)) |>
    select(pool, n_haps) |>
    distinct()
d2 <- d |>
    left_join(qc, by = "pool") |>
    mutate(n_males = n_haps / 2, pool_id = str_remove(pool, "_S[0-9]+$")) |>
    left_join(yld, by = "pool_id") |>
    mutate(yield_per_male = yield_ng / n_males)
stopifnot(!anyNA(d2$n_males), !anyNA(d2$yield_ng))

chk <- d2 |>
    semi_join(filter(load_res), by = c("set", "source", "taxon")) |>
    group_by(set, source, taxon) |>
    group_modify(\(g, k) {
        g <- arrange(g, match(pool, pools))
        nm <- fl_test(g$x, g$logN, log(g$n_males), perm)
        big <- g |> filter(n_males == 40)
        perm_big <- replicate(n_perm, sample.int(nrow(big)))
        bg <- fl_test(big$x, big$logN, NULL, perm_big)
        yd <- fl_test(g$x, g$logN, log(g$yield_ng), perm)
        ym <- fl_test(g$x, g$logN, log(g$yield_per_male), perm)
        tibble(b_with_nmales = nm[["c"]], p_with_nmales = nm[["p"]],
               b_with_yield = yd[["c"]], p_with_yield = yd[["p"]],
               b_with_yield_male = ym[["c"]], p_with_yield_male = ym[["p"]],
               rho_yield = cor(g$x, log(g$yield_ng), method = "spearman"),
               b_40only = bg[["c"]], p_40only = bg[["p"]],
               pools_ge_40only = sum(big$reads >= min_reads),
               rho_nmales = cor(g$x, g$n_males, method = "spearman"))
    }) |>
    ungroup() |>
    left_join(select(load_res, set, source, taxon, b, p),
              by = c("set", "source", "taxon")) |>
    arrange(set != "primary", p)

ex <- load_res |> filter(set == "exploratory")
pools_n <- d2 |> distinct(pool, n_males, yield_ng, yield_per_male, logN) |>
    arrange(logN)

sink(out)
cat("Load per midge vs. abundance: pool-size checks (_R/kraken-load-check.R;",
    "post hoc, 2026-12-19)\n\n")
cat("Pools by abundance: males, DNA yield (ng), yield per male\n")
pools_n |> mutate(across(c(logN, yield_ng, yield_per_male),
                         \(v) signif(v, 3))) |>
    as.data.frame() |> print(row.names = FALSE)
sp <- \(a, b) round(cor(a, b, method = "spearman"), 3)
cat("\nSpearman rho vs. log(1 + N)_t: males per pool",
    sp(pools_n$n_males, pools_n$logN), "; DNA yield",
    sp(pools_n$yield_ng, pools_n$logN), "; yield per male",
    sp(pools_n$yield_per_male, pools_n$logN), "\n")
cat("Spearman rho, DNA yield vs. males per pool:",
    sp(pools_n$yield_ng, pools_n$n_males), "\n")
cat("\n1. Signs of b across the", nrow(ex), "exploratory genera:",
    sum(ex$b < 0), "negative,", sum(ex$b > 0), "positive; binomial p =",
    signif(binom.test(sum(ex$b < 0), nrow(ex))$p.value, 3), "\n")
cat("   (genera share pools, so they are not independent; descriptive)\n")
cat("\n2-4. b with log(males per pool), log(DNA yield) or log(yield per",
    "male) added;\nb in the 17 pools of 40 males (x permuted within",
    "them)\n")
show <- chk |> mutate(across(where(is.double), \(v) signif(v, 3))) |>
    filter(set == "primary" | p <= 0.05)
show |> select(set, taxon, b, p, b_with_nmales, p_with_nmales, b_40only,
               p_40only, pools_ge_40only, rho_nmales) |>
    as.data.frame() |> print(row.names = FALSE)
cat("\n")
show |> select(set, taxon, b, p, b_with_yield, p_with_yield,
               b_with_yield_male, p_with_yield_male, rho_yield) |>
    as.data.frame() |> print(row.names = FALSE)
sink()
read_lines(out) |> str_remove("[[:space:]]+$") |> write_lines(out)
