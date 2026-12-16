#'
#' Abundance from the SN and KS traps combined (owner, 2026-12-16): counts
#' summed per generation, then log(1 + N). Source:
#' `_data/tany-abundances-bysite.csv` (collaborator's file, per trap and
#' generation, 1977-2023; better curated than `_data/tany-abundances.csv`,
#' owner, 2026-12-16).
#'
#' Summing weights each trap by its catch (KS's mean count is ~4x SN's),
#' unlike Einarsson et al. 2026 (Aquat. Ecol. 60:58, Methods), who
#' standardized each trap's ln(count + smallest non-zero count) by its
#' mean and averaged the two traps with equal weight; their version is
#' computed here per generation for comparison only.
#'
#' Compared with the SN-only series in use (`_data/tany-abundances.csv`):
#' correlations over generations and at the 17 SN pools' covariate values
#' (larval: generation t; adult: t - 1), and the crash generations.
#'
#' Writes `_data/tany-abundances-snks.csv` (year, gen, N_sn, N_ks, N,
#' logN = log(1 + N)) and `_data/abundance-snks-check.txt`. Nothing reads
#' the new series yet.
#'

library(tidyverse)
options(width = 120)

out_csv <- "_data/tany-abundances-snks.csv"
out_txt <- "_data/abundance-snks-check.txt"

site <- read_csv("_data/tany-abundances-bysite.csv", show_col_types = FALSE)
stopifnot(!anyDuplicated(select(site, trap, year, gen)))

snks <- site |>
    filter(trap %in% c("SN", "KS")) |>
    pivot_wider(names_from = trap, values_from = count,
                names_prefix = "N_") |>
    rename(N_sn = N_SN, N_ks = N_KS) |>
    arrange(year, gen) |>
    mutate(N = N_sn + N_ks, logN = log1p(N))
stopifnot(!anyNA(snks$N))

write_csv(snks, out_csv)

#' Einarsson et al.'s index per generation: ln(count + c) / mean, c the
#' trap's smallest non-zero count, averaged over the two traps.
eins <- \(x) { y <- log(x + min(x[x > 0])); y / mean(y) }
old <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    select(year, gen, N_old = N)
cmp <- snks |>
    mutate(einarsson = (eins(N_sn) + eins(N_ks)) / 2) |>
    left_join(old, by = c("year", "gen")) |>
    mutate(log_old = log1p(N_old), log_sn = log1p(N_sn),
           log_ks = log1p(N_ks), log_snks = logN)

pools <- read_lines("_bash/samples/time-pools.txt")
pool_gen <- tibble(pool = pools) |>
    mutate(g = as.integer(str_match(pool, "^SN-(\\d)-")[, 2]),
           yy = as.integer(str_match(pool, "^SN-\\d-(\\d{2})_")[, 2]),
           year = ifelse(yy < 70, 2000L + yy, 1900L + yy),
           gen = c("a", "b")[g]) |>
    select(pool, year, gen)
#' Generation index, to take t - 1 (the previous generation):
cmp <- cmp |> mutate(i = row_number())
at_pools <- pool_gen |>
    left_join(select(cmp, year, gen, i), by = c("year", "gen")) |>
    mutate(prev = i - 1L)
vars <- c("log_old", "log_sn", "log_ks", "log_snks", "einarsson")
larval <- at_pools |> left_join(select(cmp, i, all_of(vars)), by = "i")
adult <- at_pools |> left_join(select(cmp, i = i, all_of(vars)),
                               by = c("prev" = "i"))
stopifnot(!anyNA(larval$log_snks), !anyNA(adult$log_snks))

cor_tab <- \(d) {
    m <- cor(select(d, all_of(vars)), use = "pairwise.complete.obs")
    as_tibble(round(m, 3), rownames = "series")
}

sink(out_txt)
cat("Abundance from SN + KS summed per generation vs. the SN-only series",
    "(_R/abundance-snks.R)\n\n")
cat("Series: log_old = log(1 + N), SN, _data/tany-abundances.csv (in use);",
    "log_sn, log_ks, log_snks =\nlog(1 + N) of SN, KS, and SN + KS from",
    "_data/tany-abundances-bysite.csv; einarsson = Einarsson\net al. 2026's",
    "index (ln(count + smallest non-zero) / mean, two traps averaged).\n\n")
cat("Generations:", nrow(snks), "(", min(snks$year), "-", max(snks$year),
    "); KS share of the summed count: median",
    round(median(snks$N_ks / pmax(snks$N, 1)), 2), ", range",
    paste(round(range(snks$N_ks / pmax(snks$N, 1)), 2), collapse = "-"),
    "\n")
cat("Mean count: SN", round(mean(snks$N_sn)), "; KS", round(mean(snks$N_ks)),
    "\n\n== 1. Correlations over all generations with log_old (1977-2015)\n")
cmp |> filter(!is.na(log_old)) |> cor_tab() |> print()
cat("\n== 2. At the 17 SN pools: larval (generation t)\n")
cor_tab(larval) |> print()
cat("\nAdult (generation t - 1)\n")
cor_tab(adult) |> print()
cat("\nRank order of the 17 pools (Spearman), log_old vs. log_snks: larval",
    round(cor(larval$log_old, larval$log_snks, method = "spearman"), 3),
    "; adult", round(cor(adult$log_old, adult$log_snks, method = "spearman"),
                     3), "\n")
cat("\n== 3. Per pool: larval and adult values, SN-only (in use) vs. SN + KS\n")
larval |>
    select(pool, year, gen, larval_old = log_old, larval_snks = log_snks) |>
    left_join(adult |> select(pool, adult_old = log_old,
                              adult_snks = log_snks), by = "pool") |>
    arrange(year, gen) |>
    mutate(across(where(is.double), \(x) round(x, 2))) |>
    print(n = Inf)
cat("\n== 4. Crash generations (lowest 10 by SN + KS)\n")
cmp |>
    slice_min(N, n = 10, with_ties = FALSE) |>
    arrange(year, gen) |>
    select(year, gen, N_old, N_sn, N_ks, N, log_old, log_snks, einarsson) |>
    mutate(across(c(log_old, log_snks, einarsson), \(x) round(x, 2))) |>
    print(n = Inf)
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
