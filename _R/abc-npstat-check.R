#'
#' Outside check of the ABC's observed per-pool diversity statistics
#' (2026-12-15; owner's request). The ABC statistics (`_bash/bin/abc-stats.R`,
#' `tany_dir("abc", "abc-observed-stats.tsv")`) count a site as segregating
#' in a pool if its minor allele has >= 2 reads. npstat (`02-npstat`) uses
#' only SNPs called by SNAPE (`-snpfile`, the pool's `_masked.snp`), with
#' its own pool-seq corrections (Ferretti et al. 2013). Both read the same
#' partially masked sync files. This compares them in the ABC's 2,000
#' windows, for the 17 SN pools in use.
#'
#' Descriptive only: no simulated equivalent of the npstat or
#' SNAPE-restricted values exists, so none of this enters the ABC.
#'
#' 1. Per pool: π, θ_W, and π / θ_W − 1 from npstat (window values
#'    weighted by unmasked sites) vs. the ABC statistics.
#' 2. Per pool: among the ABC's segregating sites, the share that SNAPE
#'    called, and the rare-allele share (minor read frequency < 0.05) among
#'    SNAPE-called and other sites.
#'
#' Reads `tany_dir("npstat")`, `tany_dir("snape")` (only the
#' `_masked.snp.gz` member), and `tany_dir("abc", "abc-inputs")`. Writes
#' `_data/abc-npstat-check.txt`.
#'

library(tidyverse)
library(data.table)

source("_R/data-dir.R")

out_file <- "_data/abc-npstat-check.txt"
sink(out_file, split = TRUE)
options(width = 120)

W <- 10000L
B_MIN <- 2L
RARE <- 0.05

in_dir <- tany_dir("abc", "abc-inputs")
pools_all <- read_tsv(file.path(in_dir, "pools.tsv"), show_col_types = FALSE)
P <- nrow(pools_all)
windows <- read_tsv(file.path(in_dir, "windows.tsv"), show_col_types = FALSE)
L <- nrow(windows)
stopifnot(P == 18, L == 2000)
pools <- pools_all |> filter(pool != "SN-1-95_S59")
stopifnot(nrow(pools) == 17)

obs <- read_tsv(tany_dir("abc", "abc-observed-stats.tsv"),
                show_col_types = FALSE)



# =============================================================================*
# ---- 1. npstat vs. ABC statistics ----
# =============================================================================*


np <- pools$pool |>
    map(\(p) {
        fread(cmd = paste0("gzip -dc '",
                           tany_dir("npstat", paste0(p, "_npstat_10kb.stat.gz")),
                           "'")) |>
            as_tibble() |>
            mutate(pool = p)
    }) |>
    list_rbind() |>
    inner_join(windows, by = c(sequence = "contig", "window"))
stopifnot(nrow(np) == 17 * L)

#' Unmasked sites per pool and window from the ABC's depth file, to check
#' that npstat's `length` counts the same sites.
depth <- readBin(file.path(in_dir, "depth.bin"), what = "raw", n = W * P * L)
stopifnot(length(depth) == W * P * L)
dep_at <- function(locus, offset, j) {
    as.integer(depth[(locus - 1L) * W * P + (j - 1L) * W + offset + 1L])
}
callable <- map_dfr(seq_len(P), \(j) {
    idx <- rep((seq_len(L) - 1L) * W * P + (j - 1L) * W, each = W) +
        rep(seq_len(W), L)
    ok <- matrix(depth[idx] != as.raw(0), W, L)
    tibble(pool = pools_all$pool[j], locus = seq_len(L),
           n_callable = colSums(ok))
})
len_cmp <- np |>
    left_join(callable, by = c("pool", "locus")) |>
    mutate(diff = length - n_callable)
cat("== npstat `length` minus unmasked sites in the ABC depth file",
    "(depth 1-255), over pools x windows:\n")
print(summary(len_cmp$diff))
cat("Share of pool x window cells that differ:",
    round(mean(len_cmp$diff != 0), 4), "\n")

np_sum <- np |>
    group_by(pool) |>
    summarize(np_pi = sum(Pi * length) / sum(length),
              np_thw = sum(Watterson * length) / sum(length),
              np_D_mean = mean(Tajima_D, na.rm = TRUE),
              np_D_neg = mean(Tajima_D < 0, na.rm = TRUE),
              np_S = sum(S),
              .groups = "drop") |>
    mutate(np_tdr = np_pi / np_thw - 1)

abc_sum <- obs |>
    mutate(type = str_extract(stat, "^[a-z]+"),
           pool = str_remove(stat, "^[a-z]+_")) |>
    filter(type %in% c("pi", "thw", "tdr", "rare"), pool %in% pools$pool) |>
    select(pool, type, value) |>
    pivot_wider(names_from = type, values_from = value,
                names_prefix = "abc_")

cmp <- pools |>
    select(pool, gen, n_adults) |>
    left_join(np_sum, by = "pool") |>
    left_join(abc_sum, by = "pool") |>
    mutate(pi_ratio = np_pi / abc_pi, thw_ratio = np_thw / abc_thw)

cat("\n== Per pool (17 SN pools, 2,000 ABC windows): npstat (SNAPE SNPs",
    "only) vs. ABC (sites with minor allele >= 2 reads)\n")
cmp |>
    transmute(pool, n_adults,
              np_pi = signif(np_pi, 3), abc_pi = signif(abc_pi, 3),
              np_thw = signif(np_thw, 3), abc_thw = signif(abc_thw, 3),
              np_tdr = round(np_tdr, 3), abc_tdr = round(abc_tdr, 3),
              np_D_mean = round(np_D_mean, 3),
              np_D_neg = round(np_D_neg, 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nRatios npstat / ABC over pools (min, median, max):\n")
cat("  pi: ", round(quantile(cmp$pi_ratio, c(0, 0.5, 1)), 3), "\n")
cat("  thw:", round(quantile(cmp$thw_ratio, c(0, 0.5, 1)), 3), "\n")
cat("Pearson r across pools, npstat vs. ABC: pi",
    round(cor(cmp$np_pi, cmp$abc_pi), 3), "; thw",
    round(cor(cmp$np_thw, cmp$abc_thw), 3), "; pi/thw - 1",
    round(cor(cmp$np_tdr, cmp$abc_tdr), 3), "\n")
cat("Pools with pi/thw - 1 < 0: npstat", sum(cmp$np_tdr < 0), "of 17; ABC",
    sum(cmp$abc_tdr < 0), "of 17\n")



# =============================================================================*
# ---- 2. ABC segregating sites vs. SNAPE calls ----
# =============================================================================*


sites <- fread(cmd = paste0("gzip -dc '", file.path(in_dir, "obs-sites.tsv.gz"),
                            "'"))
stopifnot(identical(names(sites)[-(1:2)], pools_all$pool))

win_key <- windows |>
    transmute(key = paste(contig, window, sep = ":"), locus, start)
win_file <- tempfile(fileext = ".tsv")
write_tsv(win_key |> select(key, locus), win_file, col_names = FALSE)

#' SNAPE-called SNPs (masked) in the ABC windows for one pool, as
#' (locus, 0-based offset).
snape_snps <- function(p) {
    tar_file <- tany_dir("snape", paste0(p, "_snape.tar"))
    member <- sprintf("%s_snape/%s_snape_masked.snp.gz", p, p)
    awk <- paste0(
        "awk -v W=", W, " 'BEGIN{FS=OFS=\"\\t\"} ",
        "NR==FNR{loc[$1]=$2; next} ",
        "{w=int(($2-1)/W)+1; k=$1\":\"w; ",
        "if(k in loc) print loc[k], ($2-1)-(w-1)*W}' ", win_file, " -")
    fread(cmd = sprintf("tar -xOf '%s' '%s' | gzip -dc | %s", tar_file,
                        member, awk),
          header = FALSE, col.names = c("locus", "offset"))
}

seg_tab <- map_dfr(pools$pool, \(p) {
    j <- match(p, pools_all$pool)
    alt <- sites[[p]]
    d <- dep_at(sites$locus, sites$offset, j)
    m <- pmin(alt, d - alt)
    seg <- d > 0L & m >= B_MIN
    s <- data.table(locus = sites$locus[seg], offset = sites$offset[seg],
                    rare = m[seg] < RARE * d[seg], minor = m[seg],
                    depth = d[seg])
    sn <- snape_snps(p)
    sn[, called := TRUE]
    s <- merge(s, sn, by = c("locus", "offset"), all.x = TRUE)
    s[is.na(called), called := FALSE]
    #' SNAPE calls at sites the ABC doesn't count as segregating:
    sn_dep <- dep_at(sn$locus, sn$offset, j)
    n_sn_out <- nrow(sn) - sum(s$called)
    tibble(pool = p,
           abc_seg = nrow(s),
           rare_share_all = mean(s$rare),
           snape_called = sum(s$called),
           share_called = mean(s$called),
           rare_share_called = mean(s$rare[s$called]),
           rare_share_not = mean(s$rare[!s$called]),
           share_not_minor2 = mean(s$minor[!s$called] == 2L),
           snape_total = nrow(sn),
           snape_not_abc_seg = n_sn_out,
           snape_masked_depth = sum(sn_dep == 0L))
})

cat("\n== ABC segregating sites (minor allele >= 2 reads) vs. SNAPE calls",
    "(masked .snp), per pool\n")
cat("rare = minor read frequency < 0.05; share_not_minor2 = share of",
    "not-called sites with exactly 2 minor reads\n")
seg_tab |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nCheck: ABC rare share recomputed here equals the observed",
    "statistic (max abs difference):",
    signif(max(abs(seg_tab$rare_share_all -
                   cmp$abc_rare[match(seg_tab$pool, cmp$pool)])), 3), "\n")

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
