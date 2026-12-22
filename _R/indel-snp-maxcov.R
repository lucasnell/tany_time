#'
#' Per-pool, per-contig coverage ceiling of the SNP mask, for masking indel
#' pools the same way (owner, 2026-12-09: use the SNP coverage). The SNP
#' mask (`02-allele-freqs/01-snape`, `bin/MaskSYNC_snape.py`) masks a site
#' in a pool when its coverage (A+T+C+G reads at base quality >= 25) is
#' below 10 or above that contig's 95th percentile (`MAX_COV=0.95`), taken
#' from a coverage histogram (`.cov`) that was not kept.
#'
#' The ceiling is recovered on the cluster (`02-allele-freqs/06-snp-maxcov`,
#' one job per SN pool) from the pool's `01-snape` archive: the largest
#' coverage at a site left unmasked in the partly masked sync (coverage and
#' indel masks only). Unmasked sites all have coverage <= the ceiling, and
#' with ~10^5-10^7 sites per contig the largest equals it in practice.
#' Check: the mask's percentile rule (`MaskSYNC_snape.py`, lines 79-94)
#' applied to the coverage histogram of the unmasked sync (sites with
#' coverage > 0; the original histogram counted mpileup lines, which may
#' differ slightly).
#'
#' Input: `tany_dir("snp-maxcov")/<pool>_{maxcov,covhist}.tsv` (copied from
#' `/staging/l/lnell/dna/snape/maxcov/`).
#' Output: `_data/indel-snp-maxcov.csv` (pool, contig, n_unmasked, max_cov,
#' pct95_check) and `_data/indel-snp-maxcov.txt` (summary).
#' With `pool_set <- "n21"` set before sourcing: the 21 pools of
#' `_bash/samples/trajectory-pools.txt` → `_data/indel-snp-maxcov-n21.{csv,txt}`.
#'

library(tidyverse)

source("_R/data-dir.R")

if (!exists("pool_set")) pool_set <- "sn17"
stopifnot(pool_set %in% c("sn17", "n21"))
pools <- read_lines(if (pool_set == "sn17") "_bash/samples/time-pools.txt" else
                        "_bash/samples/trajectory-pools.txt")
sfx <- if (pool_set == "sn17") "" else "-n21"
max_cov_frac <- 0.95
in_dir <- tany_dir("snp-maxcov")

res <- map_dfr(pools, \(p) {
    mx <- read_tsv(file.path(in_dir, paste0(p, "_maxcov.tsv")),
                   col_names = c("contig", "n_unmasked", "max_cov"),
                   col_types = "cdd")
    h <- read_tsv(file.path(in_dir, paste0(p, "_covhist.tsv")),
                  col_names = c("contig", "cov", "n"), col_types = "cdd")
    stopifnot(nrow(mx) > 0, nrow(h) > 0)
    #' The rule of `MaskSYNC_snape.py`: walk coverage values in order; the
    #' ceiling is the first value at which the share of sites below it
    #' exceeds 0.95.
    chk <- h |>
        arrange(contig, cov) |>
        group_by(contig) |>
        mutate(below = (cumsum(n) - n) / sum(n)) |>
        summarize(pct95_check = if (any(below > max_cov_frac))
                      cov[which(below > max_cov_frac)[1]] else max(cov),
                  .groups = "drop")
    mx |>
        left_join(chk, by = "contig") |>
        mutate(pool = p, .before = 1)
}) |>
    mutate(contig = factor(contig, levels = paste0("CONTIG", 1:45))) |>
    arrange(pool, contig)

write_csv(res, sprintf("_data/indel-snp-maxcov%s.csv", sfx))

sink(sprintf("_data/indel-snp-maxcov%s.txt", sfx))
cat("SNP-mask coverage ceiling per SN pool and contig (_R/indel-snp-maxcov.R)\n\n")
cat("max_cov: largest coverage at an unmasked site (part-masked sync).\n")
cat("pct95_check: the mask's percentile rule on the unmasked sync's",
    "histogram.\n\n")
cat("Pool x contig rows:", nrow(res), "; max_cov == pct95_check:",
    sum(res$max_cov == res$pct95_check, na.rm = TRUE), "; max_cov <",
    "pct95_check:", sum(res$max_cov < res$pct95_check, na.rm = TRUE),
    "; max_cov > pct95_check:", sum(res$max_cov > res$pct95_check,
                                    na.rm = TRUE), "\n\n")
cat("Per pool: median over contigs of max_cov, and largest |difference|",
    "from the check:\n")
res |>
    group_by(pool) |>
    summarize(contigs = n(), median_max_cov = median(max_cov),
              max_abs_diff = max(abs(max_cov - pct95_check), na.rm = TRUE),
              .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)
sink()
