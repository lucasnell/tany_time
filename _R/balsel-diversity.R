#'
#' Diversity around every BayPass SNP, for the balancing-selection test
#' (`_R/balsel-design.md`, section 2). Step 1 of 2: diversity only; it
#' reads SNP positions but no BayPass results. Step 2 (`_R/balsel-test.R`)
#' compares top SNPs with matched controls.
#'
#' Per pool, from the partially masked SNAPE counts
#' (`tany_dir("snape", "<pool>_snape.tar")`, masked sites dropped), with
#' the estimators of `_bash/bin/abc-stats.R` (as `_R/contig18-finescale.R`):
#' a site is callable if the depth of its two most common bases, c, is
#' 2 * B_MIN to MAX_DEP (4-255); it is segregating if the second base has
#' >= B_MIN (2) reads, and then contributes h = 2 m (c - m) / (c (c - 1)).
#' θ_π = Σ h / Σ d_π(c) and θ_W = (# segregating) / Σ d_W(c), with the
#' depth- and pool-size-dependent denominators of `theta_denoms()`.
#'
#' Window: the 1-kb window centred on each SNP (± 500 bp; owner,
#' 2026-12-17), built from 100-bp bins: the 10 bins whose midpoints lie
#' within 500 bp of the SNP (edges within 50 bp of ± 500). The SNP's own
#' site is subtracted. A pool counts for a window if it has >= 500
#' callable sites there.
#'
#' SNPs: every SNP of any BayPass setting (mp050, mp075, mp100;
#' `_data/baypass-snp-depth.rds`). Pools: the 17 SN pools
#' (`time-pools.txt`) and the 18 spatial pools of 2019 (`space-pools.txt`).
#'
#' Per-pool bin sums are cached in `tany_dir("balsel")` (one awk pass over
#' each pool's sync file, ~92 million sites). Writes
#' `_data/balsel-diversity.rds` (per SNP and pool set: pools counted,
#' median over pools of θ_π, θ_W, and θ_π / θ_W - 1, median callable
#' sites; git-ignored) and `_data/balsel-diversity.txt` (summary).
#'
#' `BALSEL_TEST=<contig>` (e.g. CONTIG18): one pool per set and that
#' contig only, writes `_data/balsel-diversity-test.{rds,txt}`; the
#' per-pool bin cache is neither read nor written.
#'

library(tidyverse)
source("_R/data-dir.R")
source("_bash/bin/abc-stats.R")  # theta_denoms(), B_MIN, MAX_DEP

test_ctg <- Sys.getenv("BALSEL_TEST")
test <- nzchar(test_ctg)
bin_w <- 100L
half <- 500L
min_callable <- 500L
out_rds <- if (test) "_data/balsel-diversity-test.rds" else
    "_data/balsel-diversity.rds"
out_txt <- if (test) "_data/balsel-diversity-test.txt" else
    "_data/balsel-diversity.txt"
cache_dir <- tany_dir("balsel")
dir.create(cache_dir, showWarnings = FALSE)
tmp_dir <- tempfile("balsel")
dir.create(tmp_dir)

sets <- list(time = read_lines("_bash/samples/time-pools.txt"),
             space = read_lines("_bash/samples/space-pools.txt"))
if (test) sets <- map(sets, \(x) x[1])
n_adults <- read_csv("_data/full-sample-info.csv", show_col_types = FALSE) |>
    distinct(biotech_id, n_adults) |>
    (\(x) setNames(x$n_adults, x$biotech_id))()
stopifnot(all(unlist(sets) %in% names(n_adults)))

snps <- read_rds("_data/baypass-snp-depth.rds") |>
    distinct(contig, pos) |>
    mutate(pos = as.integer(pos))
if (test) snps <- filter(snps, contig == test_ctg)
snp_file <- file.path(tmp_dir, "snps.tsv")
write_tsv(snps, snp_file, col_names = FALSE)



# =============================================================================*
# ---- per-pool bin sums (awk) ----
# =============================================================================*

#' awk pass over one pool: per 100-bp bin, callable sites, Σ h, Σ d_π,
#' Σ d_W, and segregating sites; and the same per-site values at each SNP
#' (to subtract the centre). Denominators by depth come from a file.
awk_prog <- r"(
BEGIN { FS = OFS = "\t" }
FNR == NR && FILENAME == DENS { dpi[$1] = $2; dw[$1] = $3; next }
FILENAME == SNPS { snp[$1 SUBSEP $2] = 1; next }
{
    if (TESTCTG != "") { if ($1 == TESTCTG) seen = 1; else if (seen) exit; else next }
    if ($4 == ".:.:.:.:.:.") next
    split($4, x, ":")
    a = x[1] + 0; b = x[2] + 0; c = x[3] + 0; d = x[4] + 0
    # two largest of a, b, c, d
    s1 = a; s2 = -1
    if (b > s1) { s2 = s1; s1 = b } else s2 = b
    if (c > s1) { s2 = s1; s1 = c } else if (c > s2) s2 = c
    if (d > s1) { s2 = s1; s1 = d } else if (d > s2) s2 = d
    cc = s1 + s2; m = s2
    if (cc < 2 * BMIN || cc > MAXDEP) next
    seg = (m >= BMIN) ? 1 : 0
    h = seg ? 2 * m * (cc - m) / (cc * (cc - 1)) : 0
    k = $1 SUBSEP int(($2 - 1) / BINW)
    n[k]++; H[k] += h; P[k] += dpi[cc]; W[k] += dw[cc]; S[k] += seg
    if (($1 SUBSEP $2) in snp)
        print $1, $2, 1, h, dpi[cc], dw[cc], seg > CENTRES
}
END {
    for (k in n) { split(k, y, SUBSEP); print y[1], y[2], n[k], H[k], P[k], W[k], S[k] }
}
)"
awk_file <- file.path(tmp_dir, "bins.awk")
write_lines(awk_prog, awk_file)

pool_bins <- function(p) {
    f <- file.path(cache_dir, paste0(p, "_bins.rds"))
    if (!test && file.exists(f)) return(read_rds(f))
    dens <- theta_denoms(2L * n_adults[[p]])
    dens_file <- file.path(tmp_dir, paste0(p, "_dens.tsv"))
    write_tsv(tibble(c = seq_along(dens$pi), pi = dens$pi, w = dens$w),
              dens_file, col_names = FALSE)
    centres_file <- file.path(tmp_dir, paste0(p, "_centres.tsv"))
    bins_file <- file.path(tmp_dir, paste0(p, "_bins.tsv"))
    tar <- tany_dir("snape", paste0(p, "_snape.tar"))
    member <- sprintf("%s_snape/%s_snape_part_masked.sync.gz", p, p)
    cmd <- sprintf(paste("tar -xOf '%s' '%s' | gzip -dc |",
                         "awk -v DENS='%s' -v SNPS='%s' -v CENTRES='%s'",
                         "-v BMIN=%d -v MAXDEP=%d -v BINW=%d -v TESTCTG='%s'",
                         "-f '%s' '%s' '%s' - > '%s'"),
                   tar, member, dens_file, snp_file, centres_file, B_MIN,
                   MAX_DEP, bin_w, test_ctg, awk_file, dens_file,
                   snp_file, bins_file)
    t0 <- Sys.time()
    st <- system(cmd)
    #' With TEST, awk exits early and tar/gzip get SIGPIPE; only awk's
    #' output matters then.
    if (st != 0 && !test) stop("awk pass failed: ", p)
    bins <- data.table::fread(bins_file, header = FALSE,
                              col.names = c("contig", "bin", "n", "H", "P",
                                            "W", "S")) |>
        as_tibble()
    centres <- if (file.size(centres_file) > 0) {
        data.table::fread(centres_file, header = FALSE,
                          col.names = c("contig", "pos", "n", "H", "P", "W",
                                        "S")) |>
            as_tibble()
    } else {
        tibble(contig = character(), pos = integer(), n = integer(),
               H = double(), P = double(), W = double(), S = integer())
    }
    out <- list(bins = bins, centres = centres)
    if (!test) write_rds(out, f, compress = "gz")
    message(sprintf("%s: %d bins, %d SNP sites callable, %.1f min", p,
                    nrow(bins), nrow(centres),
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    out
}



# =============================================================================*
# ---- windows around SNPs ----
# =============================================================================*

#' Bins whose midpoints lie within 500 bp of the SNP: bin b covers
#' [b * 100 + 1, (b + 1) * 100], midpoint b * 100 + 50.5.
snp_windows <- function(pb) {
    vars <- c("n", "H", "P", "W", "S")
    offs <- -6:6
    win <- map(offs, \(o) {
        snps |>
            mutate(bin = (pos - 1L) %/% bin_w + o,
                   mid = bin * bin_w + 50.5) |>
            filter(abs(mid - pos) <= half)
    }) |>
        list_rbind() |>
        inner_join(pb$bins, by = c("contig", "bin")) |>
        group_by(contig, pos) |>
        summarize(across(all_of(vars), sum), .groups = "drop")
    #' Subtract the centre site where it was callable.
    win |>
        left_join(pb$centres, by = c("contig", "pos"),
                  suffix = c("", "_c")) |>
        mutate(across(all_of(paste0(vars, "_c")), \(x) replace_na(x, 0))) |>
        transmute(contig, pos, callable = n - n_c,
                  theta_pi = (H - H_c) / (P - P_c),
                  theta_w = (S - S_c) / (W - W_c)) |>
        filter(callable >= min_callable)
}

#' Run the pools 4 at a time (each pass reads one ~0.7-GB gzip file).
all_pools <- unlist(sets)
pb_list <- parallel::mclapply(all_pools, \(p) {
    tryCatch(pool_bins(p), error = \(e) conditionMessage(e))
}, mc.cores = if (test) 2 else 4)
names(pb_list) <- all_pools
bad <- keep(pb_list, is.character)
if (length(bad) > 0) stop("failed pools: ", paste(names(bad), collapse = ", "),
                          ": ", paste(unlist(bad), collapse = "; "))

per_pool <- imap(sets, \(pools, set) {
    map(pools, \(p) snp_windows(pb_list[[p]]) |> mutate(pool = p)) |>
        list_rbind() |>
        mutate(set = set)
}) |>
    list_rbind()

div <- per_pool |>
    mutate(tdr = theta_pi / theta_w - 1) |>
    group_by(set, contig, pos) |>
    summarize(pools = n(), callable = median(callable),
              theta_pi = median(theta_pi), theta_w = median(theta_w),
              tdr = median(tdr[is.finite(tdr)]), .groups = "drop")
write_rds(div, out_rds, compress = "gz")



# =============================================================================*
# ---- summary ----
# =============================================================================*

sink(out_txt)
cat("Diversity in 1-kb windows centred on each BayPass SNP ",
    "(_R/balsel-diversity.R", if (test) paste0(", TEST: ", test_ctg),
    ")\n\n", sep = "")
cat("SNPs (any setting):", nrow(snps), "\n")
cat("Pools:", paste(names(sets), lengths(sets), collapse = "; "), "\n\n")
cat("Per pool: SNP windows with >= ", min_callable, " callable sites, and",
    " median theta_pi and theta_W over them\n", sep = "")
per_pool |>
    group_by(set, pool) |>
    summarize(windows = n(), callable = median(callable),
              theta_pi = signif(median(theta_pi), 3),
              theta_w = signif(median(theta_w), 3), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nPer set: SNPs with >= 1 pool, pools per SNP, and medians over SNPs\n")
div |>
    group_by(set) |>
    summarize(snps = n(), pools_min = min(pools),
              pools_median = median(pools),
              theta_pi = signif(median(theta_pi), 3),
              theta_w = signif(median(theta_w), 3),
              tdr = round(median(tdr, na.rm = TRUE), 3), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nCorrelation of SNP-window theta_pi between the two pool sets",
    "(Spearman):",
    div |>
        select(set, contig, pos, theta_pi) |>
        pivot_wider(names_from = set, values_from = theta_pi) |>
        filter(!is.na(time), !is.na(space)) |>
        (\(d) round(cor(d$time, d$space, method = "spearman"), 3))(), "\n")
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
