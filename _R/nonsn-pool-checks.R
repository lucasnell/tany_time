#'
#' Contamination and pool-size checks of the 5 non-SN Mývatn pools
#' (`_bash/samples/time-pools-extra.txt`), which passed pool QC
#' (`_R/pool-qc-extra.R`; owner, 2026-12-12). Each is compared with the 17
#' SN pools in use (`time-pools.txt`).
#'
#' 1. Non-midge reads (Kraken2, `_R/kraken-summary.R` outputs): bacterial
#'    reads and the most common genus, as shares of all reads (Kraken
#'    classified a sample of unmapped reads; share of all reads = share of
#'    unmapped x (1 - map_rate)).
#' 2. Other trap taxa (`_R/mito-contam.R`'s index): reads on each COI
#'    barcode per bp, over reads on the T. gracilentus mitogenome per bp,
#'    from the `species-counts/` of `pool-qc.tar` and `pool-qc-extra.tar`.
#' 3. Mixture fit (as in `_R/sn-1-95-check.R`): each pool's allele
#'    frequencies regressed on the other 21 pools' (non-negative least
#'    squares); residual variance beyond sampling noise, over the mean
#'    e(1 - e). A pool that is partly other sequenced pools' DNA is
#'    unusually well predicted, with large weights on those pools.
#' 4. Pool size (as in `_R/myks-19-b-check.R`): sampling-corrected
#'    divergence Δ between pools, with each pool's recorded size. If a
#'    pool holds more haplotypes than recorded, its sampling noise is
#'    overcorrected and its Δ to every pool is too low (MyKS-19-B's was
#'    negative). Also with the non-SN pool set to 400 haplotypes (about
#'    no pool-sampling correction), to show how much the size matters.
#'
#' Counts (3-4) come from each pool's partially masked sync in its `01-snape`
#' archive (`tany_dir("snape")`), at sites in the first N_LINES positions of
#' the genome (contigs in file order) with data and depth >= 10 in all 22
#' pools and pooled minor-allele read frequency >= 0.05. Cached in
#' `tany_dir("nonsn-checks", "counts.rds")` (slow; delete to rebuild).
#'
#' Writes `_data/nonsn-pool-checks.txt` and, per pool, Δ and the mixture
#' excess in `_data/nonsn-pool-checks.csv`.
#'

suppressPackageStartupMessages(library(tidyverse))

source("_R/data-dir.R")

out_file <- "_data/nonsn-pool-checks.txt"
sink(out_file)

sn <- read_lines("_bash/samples/time-pools.txt")
extra <- read_lines("_bash/samples/time-pools-extra.txt")
pools <- c(sn, extra)
short <- \(x) str_remove(x, "_S[0-9]+$")
n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
hap <- set_names(2L * n_adults$n_adults, n_adults$pool)[pools]
stopifnot(!anyNA(hap))
N_LINES <- 15e6

cat("Pools:", length(sn), "SN (time-pools.txt) and", length(extra),
    "non-SN (time-pools-extra.txt)\n")
cat("Recorded haplotypes of the non-SN pools:",
    paste(short(extra), hap[extra], collapse = ", "), "\n")

#' SN range of a per-pool value, for the comparison column.
sn_range <- function(x, nm) {
    r <- range(x[nm %in% sn])
    sprintf("%.3g-%.3g", r[1], r[2])
}



# =============================================================================*
# ---- 1. non-midge reads ----
# =============================================================================*

files_df <- bind_rows(
    read_tsv(tany_dir("pool-qc", "pool-qc-files.tsv"),
             col_types = "cdddddddd", na = "NA"),
    read_tsv(tany_dir("pool-qc-extra", "pool-qc-files.tsv"),
             col_types = "cdddddddd", na = "NA")) |>
    filter(pool %in% pools)
stopifnot(setequal(files_df$pool, pools))

kr <- read_csv("_data/kraken-groups.csv", show_col_types = FALSE) |>
    filter(pool %in% pools, label == "Bacteria") |>
    select(pool, bacteria_unmapped = percent)
top <- read_csv("_data/kraken-top-genera.csv", show_col_types = FALSE) |>
    filter(pool %in% pools) |>
    group_by(pool) |>
    slice_max(percent, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(pool, top_genus = genus, top_unmapped = percent)
nonmidge <- files_df |>
    select(pool, map_rate, fastp_gc) |>
    left_join(kr, by = "pool") |>
    left_join(top, by = "pool") |>
    mutate(unmapped_pct = 100 * (1 - map_rate),
           bacteria_pct = bacteria_unmapped * (1 - map_rate),
           top_genus_pct = top_unmapped * (1 - map_rate))
stopifnot(!anyNA(nonmidge$bacteria_pct))

cat("\n== 1. Non-midge reads (% of all reads; Kraken2 on unmapped reads)\n")
nonmidge |>
    filter(pool %in% extra) |>
    transmute(pool = short(pool), unmapped_pct, bacteria_pct, top_genus,
              top_genus_pct, gc = fastp_gc) |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()
cat(sprintf("SN pools: unmapped %s; bacteria %s; GC %s\n",
            sn_range(nonmidge$unmapped_pct, nonmidge$pool),
            sn_range(nonmidge$bacteria_pct, nonmidge$pool),
            sn_range(nonmidge$fastp_gc, nonmidge$pool)))



# =============================================================================*
# ---- 2. other trap taxa (mitochondrial index) ----
# =============================================================================*

counts_df <- c(tany_dir("pool-qc", "species-counts"),
               tany_dir("pool-qc-extra", "species-counts")) |>
    map(\(d) list.files(d, "_species-counts.tsv$", full.names = TRUE)) |>
    unlist() |>
    set_names(\(x) str_remove(basename(x), "_species-counts.tsv$")) |>
    (\(x) x[names(x) %in% pools])() |>
    map(read_tsv, col_types = "cdd") |>
    list_rbind(names_to = "pool")
stopifnot(setequal(unique(counts_df$pool), pools))
mt_df <- counts_df |>
    filter(group == "mt_Tgraci") |>
    transmute(pool, mt_density = n_reads / length)
contam <- counts_df |>
    filter(str_starts(group, "bc_")) |>
    mutate(taxon = str_remove(group, "^bc_")) |>
    left_join(mt_df, by = "pool") |>
    mutate(index = (n_reads / length) / mt_density)

cat("\n== 2. Other trap taxa: mitochondrial index (reads per bp on the",
    "taxon's COI / on the T. gracilentus mitogenome)\n")
contam |>
    group_by(taxon) |>
    summarize(sn_max = max(index[pool %in% sn]), .groups = "drop") |>
    left_join(contam |>
                  filter(pool %in% extra) |>
                  mutate(pool = short(pool)) |>
                  select(taxon, pool, index) |>
                  pivot_wider(names_from = pool, values_from = index),
              by = "taxon") |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame() |>
    print()
cat("(sn_max: largest index among the 17 SN pools)\n")



# =============================================================================*
# ---- counts across the 22 pools ----
# =============================================================================*

cache <- tany_dir("nonsn-checks", "counts.rds")
if (!file.exists(cache)) {
    dir.create(dirname(cache), showWarnings = FALSE)
    srcs <- map_chr(pools, \(p) {
        sprintf("<(tar -xOf '%s' '%s_snape/%s_snape_part_masked.sync.gz' | gzip -dc | head -n %d | cut -f1,2,4)",
                tany_dir("snape", paste0(p, "_snape.tar")), p, p,
                as.integer(N_LINES))
    })
    #' Columns after `paste`: contig, pos, counts for pool 1, then
    #' contig, pos, counts for each later pool (checked to match).
    n <- length(pools)
    awk <- paste0(
        "awk -v n=", n, " -v minf=0.05 -v mind=10 'BEGIN{FS=\"\\t\"} {",
        "for(i=2;i<=n;i++){ if($(3*i-2)!=$1||$(3*i-1)!=$2){print \"MISMATCH \" NR > \"/dev/stderr\"; exit 1} }",
        "for(b=1;b<=4;b++)T[b]=0;",
        "for(i=1;i<=n;i++){ c=$(3*i); if(substr(c,1,1)==\".\")next;",
        "split(c,a,\":\"); for(b=1;b<=4;b++){X[i,b]=a[b]+0;T[b]+=a[b]} }",
        "m1=1;for(b=2;b<=4;b++)if(T[b]>T[m1])m1=b;",
        "m2=(m1==1)?2:1;for(b=1;b<=4;b++)if(b!=m1&&T[b]>T[m2])m2=b;",
        "if(T[m1]+T[m2]==0||T[m2]/(T[m1]+T[m2])<minf)next;",
        "for(i=1;i<=n;i++)if(X[i,m1]+X[i,m2]<mind)next;",
        "printf \"%s\\t%s\",$1,$2;",
        "for(i=1;i<=n;i++)printf \"\\t%d\\t%d\",X[i,m1],X[i,m1]+X[i,m2];",
        "printf \"\\n\"}'")
    cmd <- paste("set -o pipefail; paste", paste(srcs, collapse = " "), "|",
                 awk)
    x <- data.table::fread(cmd = paste("bash -c", shQuote(cmd)),
                           header = FALSE)
    ref <- as.matrix(x[, seq(3, ncol(x), 2), with = FALSE])
    dep <- as.matrix(x[, seq(4, ncol(x), 2), with = FALSE])
    colnames(ref) <- colnames(dep) <- pools
    write_rds(list(ref = ref, dep = dep, contig = x[[1]], pos = x[[2]],
                   n_lines = N_LINES), cache, compress = "gz")
}
cts <- read_rds(cache)
stopifnot(identical(colnames(cts$ref), pools))
P <- cts$ref / cts$dep
D <- cts$dep
e <- rowMeans(P)
v <- e * (1 - e)
cc <- function(dp, h) 1 / dp + 1 / h - 1 / (dp * h)
cat(sprintf("\nCounts: %d SNPs (first %.0f million positions; contigs %s; depth >= 10 in all 22 pools; pooled minor frequency >= 0.05)\n",
            nrow(P), cts$n_lines / 1e6,
            paste(unique(cts$contig), collapse = ", ")))
cat("Median depth at these SNPs:",
    paste(short(pools), apply(D, 2, median), collapse = ", "), "\n")



# =============================================================================*
# ---- 3. mixture fit ----
# =============================================================================*

mix <- map(seq_along(pools), \(t) {
    X <- P[, -t]
    f <- nnls::nnls(X, P[, t])
    w <- sort(setNames(f$x, short(pools[-t])), decreasing = TRUE)
    fit <- as.vector(X %*% f$x)
    samp <- mean(v * cc(D[, t], hap[[t]]))
    tibble(pool = pools[t], sum_w = sum(w),
           excess_resid = (mean((P[, t] - fit)^2) - samp) / mean(v),
           top_weights = paste(names(w)[1:3], round(w[1:3], 2),
                               collapse = "; "))
}) |>
    list_rbind()
cat("\n== 3. Mixture fit: each pool on the other 21\n")
cat("(excess_resid: residual variance beyond sampling noise over mean",
    "e(1 - e); low = well predicted by the other pools)\n")
mix |>
    mutate(set = if_else(pool %in% sn, "SN", "non-SN"), pool = short(pool),
           across(c(sum_w, excess_resid), \(x) round(x, 4))) |>
    arrange(excess_resid) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 4. pool size: sampling-corrected divergence ----
# =============================================================================*

delta <- function(a, b, ha, hb) {
    sum((P[, a] - P[, b])^2 - v * (cc(D[, a], ha) + cc(D[, b], hb))) / sum(v)
}
J <- length(pools)
dm <- matrix(NA_real_, J, J, dimnames = list(pools, pools))
for (a in 1:(J - 1)) for (b in (a + 1):J) {
    dm[a, b] <- dm[b, a] <- delta(a, b, hap[[a]], hap[[b]])
}
med_sn <- map_dbl(pools, \(p) median(dm[p, setdiff(sn, p)]))
min_sn <- map_dbl(pools, \(p) min(dm[p, setdiff(sn, p)]))
big <- map_dbl(pools, \(p) {
    if (p %in% sn) return(NA_real_)
    j <- match(p, pools)
    median(map_dbl(match(sn, pools), \(k) delta(j, k, 400, hap[[k]])))
})
cat("\n== 4. Divergence (Delta) from the 17 SN pools, recorded pool sizes\n")
div_df <- tibble(pool = pools, set = if_else(pools %in% sn, "SN", "non-SN"),
                 n_hap = hap, median_delta_sn = med_sn,
                 min_delta_sn = min_sn, median_delta_sn_as_400 = big)
div_df |>
    left_join(select(mix, pool, excess_resid), by = "pool") |>
    write_csv("_data/nonsn-pool-checks.csv")
div_df |>
    mutate(pool = short(pool)) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    arrange(set, median_delta_sn) |>
    as.data.frame() |>
    print()
cat("(median_delta_sn_as_400: the non-SN pool given 400 haplotypes)\n")
cat(sprintf("Delta H-1-11 vs. KS-1-11 (same generation, 2011 a): %.4f\n",
            dm["H-1-11_S9", "KS-1-11_S45"]))

#' Where does a pool's divergence come from: many SNPs a little, or some
#' SNPs a lot? Per SNP, |pool frequency - mean of the 17 SN pools|.
cat("\n== 5. |Pool frequency - SN mean| per SNP: quantiles, and share of",
    "SNPs above 0.25 and 0.5\n")
sn_mean <- rowMeans(P[, sn])
tibble(pool = pools) |>
    mutate(d = map(pool, \(p) abs(P[, p] - if (p %in% sn) {
        rowMeans(P[, setdiff(sn, p)])
    } else sn_mean))) |>
    mutate(set = if_else(pool %in% sn, "SN", "non-SN"),
           q50 = map_dbl(d, median),
           q90 = map_dbl(d, \(x) quantile(x, 0.9)),
           q99 = map_dbl(d, \(x) quantile(x, 0.99)),
           above_0.25 = map_dbl(d, \(x) mean(x > 0.25)),
           above_0.5 = map_dbl(d, \(x) mean(x > 0.5)),
           pool = short(pool)) |>
    select(-d) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    arrange(set, q90) |>
    as.data.frame() |>
    print()
cat("(For an SN pool, the mean of the other 16 SN pools.)\n")

sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)
