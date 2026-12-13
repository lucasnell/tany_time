#'
#' Why is KS-1-77 noisy? (Owner, 2026-12-12.) Its divergence from the SN
#' pools beyond sampling noise (Δ 0.14, `_data/nonsn-pool-checks.txt`)
#' is larger than any SN pool's in use, and not from short DNA fragments
#' (`_data/nonsn-degradation-check.txt`). Two causes predict opposite
#' within-pool frequency spectra:
#'
#'   - few individuals' DNA dominating (e.g., uneven degradation): the
#'     pool behaves as fewer haplotypes than recorded, so variants rarer
#'     than ~1 / (effective haplotypes) are missing: fewer sites with few
#'     minor-allele reads;
#'   - damage or other read errors: false rare alleles, so more sites with
#'     few minor-allele reads.
#'
#' Statistic (as in `_R/myks-19-b-check.R`, at lower depth because
#' KS-1-77's is low): at sites with depth d = 30-60 (major + second
#' allele reads), among those with 3 to floor(0.3 d) second-allele reads,
#' the share with 3-4 (frequency ~0.05-0.13), computed for each d and
#' averaged over d with equal weights, so pools are compared at the same
#' depths. Counts from the partially masked sync in each pool's `01-snape`
#' archive (no SNAPE filter, whose prior uses the recorded pool size),
#' first N_LINES positions. Compared with simulated pools of n = 7-80
#' haplotypes (neutral-like spectrum, per-read error rate ERR) and, among
#' the 17 SN pools, with Δ (Spearman).
#'
#' Caches per-pool tables in `tany_dir("nonsn-checks", "spectra")`
#' (delete to rebuild). Writes `_data/pool-spectrum-check.txt`.
#'

suppressPackageStartupMessages({
    library(tidyverse)
    library(parallel)
})

source("_R/data-dir.R")

out_file <- "_data/pool-spectrum-check.txt"
sn <- read_lines("_bash/samples/time-pools.txt")
extra <- read_lines("_bash/samples/time-pools-extra.txt")
pools <- c(sn, extra)
short <- \(x) str_remove(x, "_S[0-9]+$")
n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
n_hap <- set_names(2L * n_adults$n_adults, n_adults$pool)
DMIN <- 30L
DMAX <- 60L
N_LINES <- 30e6
ERR <- 0.00023  # per-read error rate, `_data/abc-inputs.txt`
SIM_SEED <- 1374006421



# =============================================================================*
# ---- counts by depth and second-allele reads ----
# =============================================================================*

spec_dir <- tany_dir("nonsn-checks", "spectra")
dir.create(spec_dir, showWarnings = FALSE, recursive = TRUE)
get_spec <- function(p) {
    f <- file.path(spec_dir, sprintf("%s_d%d-%d.tsv", p, DMIN, DMAX))
    if (!file.exists(f)) {
        tar <- tany_dir("snape", paste0(p, "_snape.tar"))
        awk <- paste0(
            "awk -v dmin=", DMIN, " -v dmax=", DMAX, " ",
            "'BEGIN{FS=\"\\t\"} substr($4, 1, 1) != \".\" {",
            "split($4, a, \":\"); m1 = 0; m2 = 0; ",
            "for (b = 1; b <= 4; b++) { x = a[b] + 0; ",
            "if (x > m1) { m2 = m1; m1 = x } else if (x > m2) m2 = x } ",
            "d = m1 + m2; if (d >= dmin && d <= dmax) n[d \"\\t\" m2]++ } ",
            "END { for (k in n) print k \"\\t\" n[k] }'")
        #' `head` ends the stream early, so tar and gzip get SIGPIPE; the
        #' line count is checked instead of their exit status.
        cmd <- sprintf(paste("tar -xOf '%s'",
                             "'%s_snape/%s_snape_part_masked.sync.gz'",
                             "| gzip -dc | head -n %d | tee >(wc -l > '%s.nlines')",
                             "| %s > '%s.tmp'"),
                       tar, p, p, as.integer(N_LINES), f, awk, f)
        status <- system2("bash", c("-c", shQuote(cmd)), stderr = FALSE)
        Sys.sleep(1)
        nl <- as.numeric(read_lines(paste0(f, ".nlines")))
        stopifnot(status == 0, nl == N_LINES,
                  file.rename(paste0(f, ".tmp"), f))
    }
    read_tsv(f, col_names = c("depth", "minor", "n"), col_types = "iid") |>
        mutate(pool = p)
}
spectra <- mclapply(pools, get_spec, mc.cores = 6) |>
    list_rbind()
stopifnot(setequal(unique(spectra$pool), pools))



# =============================================================================*
# ---- statistic ----
# =============================================================================*

#' Per depth: share of sites with 3-4 second-allele reads among those with
#' 3 to floor(0.3 d); then the mean over depths (equal weights).
rare_share <- function(s) {
    s |>
        filter(minor >= 3, minor <= floor(0.3 * depth)) |>
        group_by(pool, depth) |>
        summarize(sites = sum(n), rare = sum(n[minor <= 4]) / sum(n),
                  .groups = "drop") |>
        group_by(pool) |>
        summarize(sites = sum(sites), rare_share = mean(rare),
                  .groups = "drop")
}

#' Simulated pools: minor-allele population frequency with density
#' proportional to 1/p on [1e-4, 0.5]; k ~ Binomial(nh, p) haplotypes;
#' reads ~ Binomial(d, k/nh (1 - ERR) + (1 - k/nh) ERR / 3), with an
#' equal number of sites at each depth d = DMIN-DMAX. The second-allele
#' count is the smaller of the two alleles' counts.
set.seed(SIM_SEED)
sim_spec <- function(nh, sites_per_depth = 2e5) {
    map(DMIN:DMAX, \(d) {
        u <- runif(sites_per_depth)
        p <- 1e-4 * (0.5 / 1e-4)^u
        k <- rbinom(sites_per_depth, nh, p)
        q <- k / nh * (1 - ERR) + (1 - k / nh) * ERR / 3
        r <- rbinom(sites_per_depth, d, q)
        tibble(depth = d, minor = pmin(r, d - r)) |>
            count(depth, minor, name = "n")
    }) |>
        list_rbind() |>
        mutate(pool = sprintf("simulated, n = %d", nh), n = as.double(n))
}
sims <- map(c(7L, 10L, 20L, 40L, 80L), sim_spec) |> list_rbind()

delta <- read_csv("_data/nonsn-pool-checks.csv", show_col_types = FALSE) |>
    select(pool, median_delta_sn)

res <- rare_share(bind_rows(spectra, sims)) |>
    left_join(delta, by = "pool") |>
    mutate(set = case_when(pool %in% sn ~ "SN",
                           pool %in% extra ~ "non-SN",
                           TRUE ~ "simulated"),
           n_hap = ifelse(pool %in% names(n_hap), n_hap[pool],
                          as.integer(str_extract(pool, "[0-9]+$"))),
           pool = short(pool)) |>
    arrange(factor(set, c("SN", "non-SN", "simulated")), rare_share)



# =============================================================================*
# ---- output ----
# =============================================================================*

sink(out_file)
cat("== Within-pool spectrum at depth ", DMIN, "-", DMAX,
    " (first ", N_LINES / 1e6, " million positions)\n", sep = "")
cat("rare_share: among sites with 3 to floor(0.3 d) second-allele reads,",
    "the share with 3-4, mean over depths d.\n")
cat("Fewer effective haplotypes -> lower; read errors -> higher.\n\n")
res |>
    select(pool, set, n_hap, median_delta_sn, sites, rare_share) |>
    mutate(across(c(median_delta_sn, rare_share), \(x) signif(x, 3))) |>
    as.data.frame() |>
    print()
rsn <- filter(res, set == "SN")
ct <- suppressWarnings(cor.test(rsn$rare_share, rsn$median_delta_sn,
                                method = "spearman"))
cat(sprintf("\nSpearman, 17 SN pools: rare_share vs. median Delta rho %.3f, p %.3f\n",
            ct$estimate, ct$p.value))
ct2 <- suppressWarnings(cor.test(rsn$rare_share, rsn$n_hap,
                                 method = "spearman"))
cat(sprintf("Spearman, 17 SN pools: rare_share vs. recorded haplotypes rho %.3f, p %.3f\n",
            ct2$estimate, ct2$p.value))
sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)
