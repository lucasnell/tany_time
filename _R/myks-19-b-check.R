#'
#' Is MyKS-19-B a 7-male pool? (Owner, 2026-12-11.) Its pairwise F_ST with
#' MySN-19 and MyBR-19 is -0.030 when its pool size is 14 haplotypes,
#' which an 80-haplotype pool given as 14 reproduces
#' (`_data/myvatn-site-fst.txt`). Records (`tany-other-lakes.csv`): 7
#' T. gracilentus left in the KS 2019-06-21 sample, separated 2021-08-08;
#' an earlier 40 from that sample went into the contaminated pilot.
#'
#' 1. Allele frequencies within the pool (doesn't assume panmixia). In a
#'    pool of n haplotypes, a variant's true frequency is at least 1/n
#'    (0.071 for 14; 0.0125 for 80). Minor-allele read counts at sites
#'    with depth 110-150 (the same window for every pool, so read
#'    sampling noise is comparable), from each pool's partially masked
#'    sync (no SNAPE filter, whose prior uses the recorded pool size).
#'    Compared with pools of 20-80 haplotypes and with simulations of
#'    n = 14, 20, 40, and 80 haplotypes. Statistic: among sites with 3-32
#'    minor reads (frequency up to ~0.25), the share with 3-5 reads
#'    (frequency below ~0.04), where a 14-haplotype pool has few.
#' 2. Mixture fit, as in `_R/sn-1-95-check.R`: each 2019 Mývatn pool's
#'    frequencies regressed on all 35 other pools (non-negative least
#'    squares) in the 36-pool count file of the first 2026-11 rerun (the
#'    18 SN pools of `time-pools-18.txt` and all 18 spatial pools);
#'    residual variance beyond sampling noise, with
#'    MyKS-19-B as 14 and as 80 haplotypes. Contamination by one other
#'    sequenced pool would put a large weight on it.
#' 3. Sampling-corrected divergence (Δ) from MyKS-19-B to every other pool,
#'    as 14 and 80 haplotypes, next to MySN-19's and MyBR-19's.
#'
#' 4. DNA yield per male of the 2019 pools, from the extraction records
#'    (`library_preps-Full Ives Manifest_20210902.xlsx` in the Box
#'    folder `~/Library/CloudStorage/Box-Box/tany_time/extraction_sequencing/
#'    DNA/input-samples/`; read with `readxl`). Per the yields sheet, the
#'    first MyKS-19 extraction (40 males) gave 5.5 ng and only the
#'    re-extraction (MyKS-19-B, 7 males) was sequenced ("last only").
#'
#' Writes `_data/myks-19-b-check.txt`. Caches the per-pool depth and
#' minor-read tables in `tany_dir("myvatn-fst", "spectra")` (slow; delete
#' to rebuild).
#'

library(tidyverse)

source("_R/data-dir.R")

out_file <- "_data/myks-19-b-check.txt"

set.seed(1789946171)
focal <- "MyKS-19-B_S18"
spec_pools <- c(focal, "Tjornin_S40", "Pernuvatn_S21", "Ellid-19_S8",
                "MySN-19_S19", "MyBR-19_S17")
DMIN <- 110L
DMAX <- 150L
ERR <- 0.00023  # per-read error rate, `_data/abc-inputs.txt`

n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
n_hap <- set_names(2L * n_adults$n_adults, n_adults$pool)



# =============================================================================*
# ---- 1. spectra ----
# =============================================================================*

#' Counts of sites by depth (major + second allele) and second-allele read
#' count, for depths DMIN-DMAX.
spec_dir <- tany_dir("myvatn-fst", "spectra")
dir.create(spec_dir, showWarnings = FALSE, recursive = TRUE)
spectra <- map(spec_pools, \(p) {
    f <- file.path(spec_dir, paste0(p, "_depth-minor.tsv"))
    if (!file.exists(f)) {
        tar <- tany_dir("snape", paste0(p, "_snape.tar"))
        awk <- paste0(
            "awk -v dmin=", DMIN, " -v dmax=", DMAX, " ",
            "'BEGIN{FS=\"\\t\"} $4 != \".:.:.:.:.:.\" {",
            "split($4, a, \":\"); m1 = 0; m2 = 0; ",
            "for (b = 1; b <= 4; b++) { x = a[b] + 0; ",
            "if (x > m1) { m2 = m1; m1 = x } else if (x > m2) m2 = x } ",
            "d = m1 + m2; if (d >= dmin && d <= dmax) n[d \"\\t\" m2]++ } ",
            "END { for (k in n) print k \"\\t\" n[k] }'")
        cmd <- sprintf(paste("set -o pipefail; tar -xOf '%s'",
                             "'%s_snape/%s_snape_part_masked.sync.gz'",
                             "| gzip -dc | %s > '%s.tmp'"),
                       tar, p, p, awk, f)
        status <- system2("bash", c("-c", shQuote(cmd)))
        stopifnot(status == 0, file.rename(paste0(f, ".tmp"), f))
    }
    read_tsv(f, col_names = c("depth", "minor", "n"), col_types = "iid") |>
        mutate(pool = p)
}) |>
    list_rbind()

#' Simulated pools: population frequency p with density proportional to
#' 1/p on [1e-4, 0.5] for the minor allele (neutral-like spectrum); k ~
#' Binomial(n, p) haplotypes carry it; reads ~ Binomial(depth, k/n (1 -
#' ERR) + (1 - k/n) ERR / 3), depth drawn from MyKS-19-B's depths in the
#' window. The minor read count is the smaller of the two alleles' counts.
sim_spec <- function(nh, n_sites = 2e6) {
    u <- runif(n_sites)
    p <- 1e-4 * (0.5 / 1e-4)^u
    k <- rbinom(n_sites, nh, p)
    dd <- spectra |> filter(pool == focal) |> count(depth, wt = n)
    d <- sample(dd$depth, n_sites, replace = TRUE, prob = dd$n)
    q <- k / nh * (1 - ERR) + (1 - k / nh) * ERR / 3
    r <- rbinom(n_sites, d, q)
    tibble(depth = d, minor = pmin(r, d - r)) |>
        count(depth, minor, name = "n") |>
        mutate(pool = sprintf("simulated, n = %d", nh), n = as.double(n))
}
sims <- map(c(14L, 20L, 40L, 80L), sim_spec) |> list_rbind()

spec_stat <- bind_rows(spectra, sims) |>
    filter(minor >= 3, minor <= 32) |>
    group_by(pool) |>
    summarize(sites = sum(n),
              share_3_5 = sum(n[minor <= 5]) / sum(n),
              share_6_12 = sum(n[minor >= 6 & minor <= 12]) / sum(n),
              .groups = "drop") |>
    mutate(n_hap = ifelse(pool %in% names(n_hap), n_hap[pool],
                          as.integer(str_extract(pool, "[0-9]+$")))) |>
    arrange(grepl("simulated", pool), n_hap)

#' Spectrum by minor read count (3-20), as shares of sites with 3-32.
spec_tab <- bind_rows(spectra, sims) |>
    filter(minor >= 3, minor <= 32) |>
    group_by(pool) |>
    mutate(share = n / sum(n)) |>
    group_by(pool, minor) |>
    summarize(share = sum(share), .groups = "drop") |>
    filter(minor <= 20) |>
    pivot_wider(names_from = pool, values_from = share)



# =============================================================================*
# ---- 2-3. counts across 36 pools ----
# =============================================================================*

#' Major-allele read count and depth per pool at SNPs with data in all 36
#' pools and pooled minor-allele read frequency >= 0.05 (as in
#' `_R/pool-admixture.R`).
cache <- tany_dir("myvatn-fst", "myks-check-counts.rds")
if (!file.exists(cache)) {
    tar <- tany_dir("archive-18pools", "snape", "count_masked_all.tar")
    nm <- system(sprintf("tar -xOf '%s' count_masked_all/count_masked_all.names.gz | gzip -dc",
                         tar), intern = TRUE)
    cols <- seq_along(nm) + 3
    awk <- paste0(
        "awk -v cols='", paste(cols, collapse = ","), "' -v minf=0.05 '",
        "BEGIN{n=split(cols,C,\",\")} {",
        "for(b=1;b<=4;b++)T[b]=0;",
        "for(i=1;i<=n;i++){split($C[i],a,\":\");for(b=1;b<=4;b++){X[i,b]=a[b];T[b]+=a[b]}}",
        "m1=1;for(b=2;b<=4;b++)if(T[b]>T[m1])m1=b;",
        "m2=(m1==1)?2:1;for(b=1;b<=4;b++)if(b!=m1&&T[b]>T[m2])m2=b;",
        "if(T[m1]+T[m2]==0||T[m2]/(T[m1]+T[m2])<minf)next;",
        "printf \"%s\\t%s\",$1,$2;",
        "for(i=1;i<=n;i++)printf \"\\t%d\\t%d\",X[i,m1],X[i,m1]+X[i,m2];",
        "printf \"\\n\"}'")
    cmd <- sprintf("tar -xOf '%s' count_masked_all/count_masked_all_noblanks.sync.gz | gzip -dc | %s",
                   tar, awk)
    x <- data.table::fread(cmd = cmd, header = FALSE)
    ref <- as.matrix(x[, seq(3, ncol(x), 2), with = FALSE])
    dep <- as.matrix(x[, seq(4, ncol(x), 2), with = FALSE])
    colnames(ref) <- colnames(dep) <- nm
    write_rds(list(ref = ref, dep = dep), cache, compress = "gz")
}
cts <- read_rds(cache)
pools36 <- colnames(cts$ref)
stopifnot(all(pools36 %in% names(n_hap)))
P_all <- cts$ref / cts$dep
ok <- rowSums(cts$dep >= 10) == ncol(cts$dep)
P <- P_all[ok, ]
D <- cts$dep[ok, ]
e <- rowMeans(P)
v <- e * (1 - e)
cc <- function(dp, h) 1 / dp + 1 / h - 1 / (dp * h)

mix_fit <- function(t, h_t) {
    X <- P[, -t]
    f <- nnls::nnls(X, P[, t])
    w <- sort(setNames(f$x, pools36[-t]), decreasing = TRUE)
    fit <- as.vector(X %*% f$x)
    samp <- mean(v * cc(D[, t], h_t))
    tibble(pool = pools36[t], n_hap = h_t, sum_w = sum(w),
           excess_resid = (mean((P[, t] - fit)^2) - samp) / mean(v),
           top_weights = paste(str_remove(names(w)[1:4], "_S[0-9]+$"),
                               round(w[1:4], 2), collapse = "; "))
}
my19 <- c(focal, "MySN-19_S19", "MyBR-19_S17")
mix <- bind_rows(
    map(match(my19, pools36), \(t) mix_fit(t, n_hap[[pools36[t]]])),
    mix_fit(match(focal, pools36), 80L),
    #' All other pools, for the range of excess_resid:
    map(setdiff(seq_along(pools36), match(my19, pools36)),
        \(t) mix_fit(t, n_hap[[pools36[t]]])))

delta <- function(a, b, ha, hb) {
    sum((P[, a] - P[, b])^2 - v * (cc(D[, a], ha) + cc(D[, b], hb))) / sum(v)
}
div <- map(setdiff(pools36, my19), \(b) {
    jb <- match(b, pools36)
    tibble(partner = str_remove(b, "_S[0-9]+$"),
           MyKS_14 = delta(match(focal, pools36), jb, 14, n_hap[[b]]),
           MyKS_80 = delta(match(focal, pools36), jb, 80, n_hap[[b]]),
           MySN = delta(match("MySN-19_S19", pools36), jb, 80, n_hap[[b]]),
           MyBR = delta(match("MyBR-19_S17", pools36), jb, 80, n_hap[[b]]))
}) |>
    list_rbind() |>
    arrange(MyKS_80)



# =============================================================================*
# ---- 4. yields ----
# =============================================================================*

box <- file.path(Sys.getenv("HOME"), "Library/CloudStorage/Box-Box/tany_time",
                 "extraction_sequencing/DNA/input-samples",
                 "library_preps-Full Ives Manifest_20210902.xlsx")
yields <- readxl::read_excel(box, col_types = "text") |>
    select(sample = `Sample ID`, yield_ng = `Yield (ng)`,
           extracted = `Extraction date`) |>
    mutate(yield_ng = as.numeric(yield_ng)) |>
    filter(grepl("-19|Tjornin|Pernuvatn|Hrisatjorn", sample)) |>
    mutate(pool = map_chr(sample, \(s) {
        hit <- names(n_hap)[str_remove(names(n_hap), "_S[0-9]+$") == s]
        if (length(hit) == 1) hit else NA_character_
    }),
    males = n_hap[pool] / 2,
    ng_per_male = yield_ng / males) |>
    filter(!is.na(pool)) |>
    arrange(ng_per_male)



# =============================================================================*
# ---- report ----
# =============================================================================*

print_tbl <- function(d) {
    out <- capture.output(print(as.data.frame(d), right = FALSE,
                                row.names = FALSE))
    cat(sub("[[:space:]]+$", "", out), sep = "\n")
}
op <- options(width = 250)
sink(out_file, split = TRUE)
cat("== Is MyKS-19-B a 7-male (14-haplotype) pool? From _R/myks-19-b-check.R\n")

cat(sprintf(paste0("\n== 1. Minor-allele read counts at sites with depth %d-%d",
                   " (sites with 3-32 minor reads)\n"), DMIN, DMAX))
cat("share_3_5: share with 3-5 minor reads (frequency < ~0.04); a",
    "14-haplotype pool has few.\nshare_6_12: 6-12 reads (~0.04-0.10),",
    "where a 14-haplotype pool's singletons fall.\n")
spec_stat |>
    mutate(across(starts_with("share"), \(z) sprintf("%.3f", z))) |>
    print_tbl()
cat("\nShare of sites (3-32 minor reads) by minor read count, 3-20:\n")
spec_tab |>
    rename_with(\(z) str_remove(z, "_S[0-9]+$")) |>
    rename_with(\(z) str_replace(z, "simulated, n = ", "sim")) |>
    mutate(across(-minor, \(z) sprintf("%.3f", z))) |>
    print_tbl()

cat(sprintf(paste0("\n== 2. Mixture fit on the other 35 pools (%d SNPs with",
                   " depth >= 10 in all 36)\n"), sum(ok)))
cat("excess_resid: residual variance beyond sampling noise (given n_hap),",
    "over mean e(1 - e).\n")
mix |>
    slice(1:4) |>
    mutate(pool = str_remove(pool, "_S[0-9]+$"),
           across(c(sum_w, excess_resid), \(z) sprintf("%.4f", z))) |>
    print_tbl()
cat("Other 33 pools: excess_resid",
    paste(sprintf("%.4f", range(mix$excess_resid[-(1:4)])), collapse = " to "),
    "; largest single weight",
    sprintf("%.2f", max(as.numeric(str_extract(mix$top_weights[-(1:4)],
                                                 "[0-9.]+(?=;)")))), "\n")

cat("\n== 3. Δ from reads (sampling-corrected), the 2019 Mývatn pools vs.",
    "each other pool\n")
cat("MyKS_14 / MyKS_80: MyKS-19-B as 14 or 80 haplotypes.\n")
div |>
    mutate(across(-partner, \(z) sprintf("%.4f", z))) |>
    print_tbl()
cat("Correlation over partners: MyKS_80 vs. MySN", sprintf("%.3f",
    cor(div$MyKS_80, div$MySN)), "; MyKS_80 vs. MyBR",
    sprintf("%.3f", cor(div$MyKS_80, div$MyBR)), "; MySN vs. MyBR",
    sprintf("%.3f", cor(div$MySN, div$MyBR)), "\n")

cat("\n== 4. DNA yield per male, 2019 pools (library manifest)\n")
yields |>
    transmute(sample, extracted, males,
              yield_ng = sprintf("%.0f", yield_ng),
              ng_per_male = sprintf("%.0f", ng_per_male)) |>
    print_tbl()
cat("Yield of the 1,520 ng at the median of the other pools' ng per male:",
    sprintf("%.1f",
            yields$yield_ng[yields$pool == focal] /
                median(yields$ng_per_male[yields$pool != focal])),
    "males\n")
sink()
options(op)
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
