#'
#' Do sequencing errors cluster at sites more than the ABC's error model
#' allows? (2026-12-15; follows `_R/abc-npstat-check.R`, which found that
#' 14-24% of the ABC's segregating sites per pool aren't SNAPE calls and
#' that most of those are rare.)
#'
#' The ABC simulations add errors independently per read, at rate
#' e = 0.00023 spread evenly over the 3 other bases (`abc-stats.R`). A
#' site then shows >= 2 reads of one error base with probability
#' 1 - exp(-λ)(1 + λ), λ = depth × e / 3. Reads of the third and fourth
#' bases (neither of the two alleles, chosen by reads summed over pools,
#' as in `_R/abc-inputs.R`) are errors, or rarely a third allele, so their
#' count at >= 2 reads, compared with that expectation, measures
#' clustering of errors at sites. If errors cluster, the second allele
#' gets error-only ">= 2 read" sites too, which the simulations don't
#' produce, adding rare "segregating" sites to the observed data alone.
#'
#' Per pool: e from that pool's own third- and fourth-base share (as in
#' `_data/abc-inputs.txt`); observed vs. expected (pool x site) cells with
#' >= 2 reads of the third or of the fourth base; how often such sites
#' recur in other pools; and the SNAPE call share at them.
#'
#' Reads the partially masked syncs in `tany_dir("snape")` (one pass per
#' pool, the ABC windows only) and `tany_dir("abc", "abc-inputs")`. Writes
#' `_data/abc-error-cluster-check.txt`.
#'

library(tidyverse)
library(data.table)

source("_R/data-dir.R")

out_file <- "_data/abc-error-cluster-check.txt"
sink(out_file, split = TRUE)
options(width = 120)

W <- 10000L
MAX_DEP <- 255L

in_dir <- tany_dir("abc", "abc-inputs")
pools_all <- read_tsv(file.path(in_dir, "pools.tsv"), show_col_types = FALSE)
P <- nrow(pools_all)
windows <- read_tsv(file.path(in_dir, "windows.tsv"), show_col_types = FALSE)
L <- nrow(windows)
stopifnot(P == 18, L == 2000)
n_sites <- W * L

win_file <- tempfile(fileext = ".tsv")
windows |>
    transmute(key = paste(contig, window, sep = ":"), locus) |>
    write_tsv(win_file, col_names = FALSE)

#' As `pool_counts` in `_R/abc-inputs.R`: A, T, C, G counts at unmasked
#' sites of the ABC windows, idx = 0-based site index.
pool_counts <- function(p) {
    tar_file <- tany_dir("snape", paste0(p, "_snape.tar"))
    member <- sprintf("%s_snape/%s_snape_part_masked.sync.gz", p, p)
    awk <- paste0(
        "awk -v W=", W, " 'BEGIN{FS=OFS=\"\\t\"} ",
        "NR==FNR{loc[$1]=$2; next} ",
        "$4!=\".:.:.:.:.:.\"{w=int(($2-1)/W)+1; k=$1\":\"w; ",
        "if(k in loc){split($4,a,\":\"); ",
        "print (loc[k]-1)*W+($2-1)-(w-1)*W, a[1], a[2], a[3], a[4]}}' ",
        win_file, " -")
    fread(cmd = sprintf("tar -xOf '%s' '%s' | gzip -dc | %s", tar_file,
                        member, awk),
          header = FALSE, col.names = c("idx", "A", "T", "C", "G"))
}

#' Pass 1: totals over all 18 pools (to define the two alleles, as the
#' ABC inputs did), keeping per pool only sites with any read off its own
#' most common base.
tot <- matrix(0L, n_sites, 4)
keep_list <- vector("list", P)
for (j in seq_len(P)) {
    x <- pool_counts(pools_all$pool[j])
    m <- as.matrix(x[, c("A", "T", "C", "G")])
    i <- x$idx + 1L
    tot[i, ] <- tot[i, ] + m
    off <- rowSums(m) - do.call(pmax, as.data.frame(m))
    keep_list[[j]] <- x[off > 0L]
    cat(pools_all$pool[j], ": ", nrow(x), " sites, ", sum(off > 0L),
        " with reads off the pool's main base\n", sep = "")
    rm(x, m)
}
major <- max.col(tot, ties.method = "first")
tot[cbind(seq_len(n_sites), major)] <- -1L
second <- max.col(tot, ties.method = "first")
rm(tot)

depth <- readBin(file.path(in_dir, "depth.bin"), what = "raw", n = W * P * L)
pool_depth <- function(j) {
    idx <- rep((seq_len(L) - 1L) * W * P + (j - 1L) * W, each = W) +
        rep(seq_len(W), L)
    as.integer(depth[idx])
}

snp_win_file <- tempfile(fileext = ".tsv")
windows |>
    transmute(key = paste(contig, window, sep = ":"), locus) |>
    write_tsv(snp_win_file, col_names = FALSE)
snape_idx <- function(p) {
    tar_file <- tany_dir("snape", paste0(p, "_snape.tar"))
    member <- sprintf("%s_snape/%s_snape_masked.snp.gz", p, p)
    awk <- paste0(
        "awk -v W=", W, " 'BEGIN{FS=OFS=\"\\t\"} ",
        "NR==FNR{loc[$1]=$2; next} ",
        "{w=int(($2-1)/W)+1; k=$1\":\"w; ",
        "if(k in loc) print (loc[k]-1)*W+($2-1)-(w-1)*W}' ", snp_win_file,
        " -")
    fread(cmd = sprintf("tar -xOf '%s' '%s' | gzip -dc | %s", tar_file,
                        member, awk),
          header = FALSE, col.names = "idx")$idx
}

#' Pass 2, per pool.
res <- list()
cells <- list()
for (j in seq_len(P)) {
    p <- pools_all$pool[j]
    d_all <- pool_depth(j)
    x <- keep_list[[j]]
    m <- as.matrix(x[, c("A", "T", "C", "G")])
    i <- x$idx + 1L
    a1 <- m[cbind(seq_along(i), major[i])]
    a2 <- m[cbind(seq_along(i), second[i])]
    #' Third and fourth bases, each:
    oth <- m
    oth[cbind(seq_along(i), major[i])] <- 0L
    oth[cbind(seq_along(i), second[i])] <- 0L
    d <- a1 + a2
    ok <- d > 0L & d <= MAX_DEP
    #' e from this pool, all unmasked window sites (as `abc-inputs.R`):
    all_reads <- sum(as.numeric(d_all)) + sum(as.numeric(oth[ok, ]))
    e <- 1.5 * sum(as.numeric(oth[ok, ])) / all_reads
    #' Expected cells with >= 2 reads of a given error base, summed over
    #' the 2 non-allele bases and all unmasked sites:
    lam <- d_all[d_all > 0L] * e / 3
    exp2 <- 2 * sum(1 - exp(-lam) * (1 + lam))
    exp1 <- 2 * sum(lam * exp(-lam))
    n2 <- rowSums(oth >= 2L)
    n1 <- rowSums(oth == 1L)
    obs2 <- sum(n2[ok])
    obs1 <- sum(n1[ok])
    #' Second allele: sites with >= 2 reads in this pool where the pool's
    #' minor allele is the second allele
    seg2 <- ok & a2 >= 2L & a2 <= a1
    sn <- snape_idx(p)
    cl_idx <- x$idx[ok & n2 > 0L]
    cells[[j]] <- data.table(idx = cl_idx, j = j)
    res[[j]] <- tibble(pool = p, e = e, sites = sum(d_all > 0L),
                       third_eq1_obs = obs1, third_eq1_exp = exp1,
                       third_ge2_obs = obs2, third_ge2_exp = exp2,
                       ratio_ge2 = obs2 / exp2,
                       share_third_ge2_snape = mean(cl_idx %in% sn),
                       second_ge2_sites = sum(seg2))
    rm(x, m, oth, d_all)
}
res <- list_rbind(res)
cells <- rbindlist(cells)

cat("\n== Third/fourth-base reads per pool: observed vs. expected under",
    "independent errors at the pool's own e\n")
cat("third_eq1 / third_ge2 = (site x base) cells with exactly 1 / >= 2",
    "reads of a non-allele base\n")
res |>
    mutate(e = signif(e, 3),
           across(c(third_eq1_exp, third_ge2_exp), \(x) round(x, 1)),
           ratio_ge2 = round(ratio_ge2, 1),
           share_third_ge2_snape = round(share_third_ge2_snape, 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nObserved / expected for exactly 1 read (min, median, max):",
    round(quantile(res$third_eq1_obs / res$third_eq1_exp, c(0, 0.5, 1)), 2),
    "\n")
cat("Observed / expected for >= 2 reads (min, median, max):",
    round(quantile(res$ratio_ge2, c(0, 0.5, 1)), 1), "\n")

#' Recurrence: in how many pools does a site show >= 2 third/fourth-base
#' reads?
rec <- cells[, .(n_pools = uniqueN(j)), by = idx]
cat("\n== Sites with >= 2 reads of a non-allele base: number of pools",
    "(of 18) in which each shows it\n")
print(table(pmin(rec$n_pools, 6L), dnn = "n_pools (6 = 6+)"))
cat("Sites:", nrow(rec), "; in >= 2 pools:", sum(rec$n_pools >= 2), "\n")

#' Under independent errors, the expected number of sites showing it in
#' >= 2 pools, from each pool's per-site probability (Poisson-binomial,
#' approximated by summing pairwise products over sites):
s1 <- s2 <- numeric(n_sites)
for (j in seq_len(P)) {
    d <- pool_depth(j)
    lam <- d * res$e[j] / 3
    q <- ifelse(d > 0L, 2 * (1 - exp(-lam) * (1 + lam)), 0)
    s1 <- s1 + q
    s2 <- s2 + q^2
}
exp_pairs <- sum((s1^2 - s2) / 2)
rm(d, lam, q, s1, s2)
cat("Expected sites in >= 2 pools under independent errors (upper bound,",
    "sum of pairwise products):", signif(exp_pairs, 3), "\n")

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
