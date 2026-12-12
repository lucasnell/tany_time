#'
#' Is KS-1-77's excess noise from DNA degradation? (Owner, 2026-12-12.)
#' Degraded DNA gives short fragments, so read pairs overlap more often
#' and fastp's insert-size estimate (from the overlap of the two reads) is
#' shorter. This compares the 22 pools (17 SN in use, 5 non-SN) on:
#'
#'   - share of sampled read pairs whose insert size fastp could estimate
#'     (pairs that overlap; longer inserts are "unknown");
#'   - median insert size and share of inserts < 150 bp, among all
#'     sampled pairs (unknown counted as long);
#'
#' and relates them to each pool's divergence from the SN pools
#' (median Δ, `_data/nonsn-pool-checks.csv`), Spearman over the 17 SN
#' pools.
#'
#' Source: the fastp JSON reports of the 2025 trimming in
#' `~/_data/_tany-time/trimmed/trimmed_reports/<pool>/<pool>.json` (fastp
#' estimates insert sizes on a sample of read pairs). The raw reads are
#' the same as now, so fragment sizes are too.
#'
#' Writes `_data/nonsn-degradation-check.txt`.
#'

suppressPackageStartupMessages(library(tidyverse))

out_file <- "_data/nonsn-degradation-check.txt"
sn <- read_lines("_bash/samples/time-pools.txt")
extra <- read_lines("_bash/samples/time-pools-extra.txt")
pools <- c(sn, extra)
short <- \(x) str_remove(x, "_S[0-9]+$")
rep_dir <- "~/_data/_tany-time/trimmed/trimmed_reports"

ins <- map(pools, \(p) {
    j <- jsonlite::read_json(file.path(rep_dir, p, paste0(p, ".json")))
    h <- unlist(j$insert_size$histogram)
    sizes <- seq_along(h) - 1L
    known <- sum(h)
    unknown <- j$insert_size$unknown
    n <- known + unknown
    #' Median over all sampled pairs, unknown counted as longer than any
    #' estimated size:
    cum <- cumsum(h) / n
    med <- if (max(cum) >= 0.5) sizes[which(cum >= 0.5)[1]] else NA_integer_
    tibble(pool = p, pairs_sampled = n, share_known = known / n,
           median_insert = med,
           share_lt150 = sum(h[sizes < 150]) / n,
           share_lt100 = sum(h[sizes < 100]) / n,
           dup_rate = j$duplication$rate)
}) |>
    list_rbind()

#' Divergence from the SN pools, from `_R/nonsn-pool-checks.R`.
delta <- read_csv("_data/nonsn-pool-checks.csv", show_col_types = FALSE) |>
    select(pool, median_delta_sn)

d <- ins |>
    mutate(pool_short = short(pool),
           set = if_else(pool %in% sn, "SN", "non-SN")) |>
    left_join(delta, by = "pool")
stopifnot(!anyNA(d$median_delta_sn))

sink(out_file)
cat("== Insert sizes (fastp, sampled read pairs) and divergence from the",
    "SN pools\n")
d |>
    transmute(pool = pool_short, set, median_delta_sn,
              share_known, median_insert, share_lt150, share_lt100,
              dup_rate) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    arrange(set, median_delta_sn) |>
    as.data.frame() |>
    print()
cat("(share_known: pairs that overlap, so fastp estimated the insert;",
    "median_insert: NA if fewer than half overlap)\n")

cat("\n== Spearman correlation with median Delta, 17 SN pools\n")
dsn <- filter(d, set == "SN")
for (m in c("share_known", "share_lt150", "share_lt100", "dup_rate")) {
    ct <- suppressWarnings(cor.test(dsn[[m]], dsn$median_delta_sn,
                                    method = "spearman"))
    cat(sprintf("%-12s rho %6.3f  p %.3f\n", m, ct$estimate, ct$p.value))
}
sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)
