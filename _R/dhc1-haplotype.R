#'
#' The haplotype carrying the Dhc1 SNP (CONTIG39:4,267,464): which SNPs
#' move with it across pools, how far it extends, and where it lies
#' relative to genes. Owner's request 2026-12-19; post hoc, after
#' `_data/dhc1-region.txt` showed neighbouring SNPs sharing the signal.
#'
#' Pool data have no read-level phase, so membership comes from
#' correlation of pool frequencies with the focal SNP's (mp075 BayPass
#' inputs, all three subsamples; 17 SN pools; SNPs with < 14 pools of
#' data skipped). Rules, fixed before running:
#'   - Member: |r| with the focal SNP >= r99, the 99th percentile of |r|
#'     between 20,000 random pairs of SNPs 1-20 kb apart on the same
#'     contig, genome-wide. About 1% of unlinked SNPs pass by chance.
#'   - Span: SNPs within 100 kb in 1-kb bins; a bin is enriched when its
#'     member count has binomial P(X >= k | n, 0.01) < 0.001. The span is
#'     the run of bins around the focal SNP's bin in which every gap
#'     between enriched bins is at most one bin, and is reported as the
#'     outermost members in those bins.
#'   - Frequencies of members are oriented to rise with the focal SNP
#'     (sign of r); the haplotype frequency per pool is their mean.
#' Edges are approximate: chance members (1%) blur them, and a weak
#' haplotype tail is indistinguishable from noise with 17 pools.
#'
#' Writes `_data/dhc1-haplotype.txt`, `_data/dhc1-haplotype-snps.csv`
#' (SNPs within
#' 20 kb: position, r, member, BF) and `_data/dhc1-haplotype-pools.csv`
#' (haplotype frequency per pool).
#'

#' Locus: `_R/locus-settings.R` (default the Dhc1 SNP; set `locus_name`
#' before sourcing for another; outputs then `_data/<name>-...`).
library(tidyverse)
source("_R/data-dir.R")
source("_R/locus-settings.R")
set.seed(20261219)

out <- L$out("haplotype")
ctg <- L$ctg
snp_pos <- L$pos
win <- 100e3
min_pools <- 14L
n_ref <- 20000
pools <- read_lines("_bash/samples/time-pools.txt")

# ============================================================================*
# ---- Frequencies, all SNPs ----
# ============================================================================*

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
fr <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    g <- as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE))
    a <- g[, seq(2, ncol(g), 2)]
    f <- a / (a + g[, seq(1, ncol(g), 2)])
    list(det = det |> mutate(sub = k, pos = as.integer(pos)), f = f)
})
unlink(tmp, recursive = TRUE)
snps <- map(fr, "det") |> list_rbind()
fmat <- do.call(rbind, map(fr, "f"))
rm(fr)
ord <- order(snps$contig, snps$pos)
snps <- snps[ord, ]
fmat <- fmat[ord, ]
stopifnot(ncol(fmat) == length(pools))
ok_pools <- rowSums(is.finite(fmat))

pair_r <- function(i, j) {
    x <- fmat[i, ]; y <- fmat[j, ]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < min_pools) return(NA_real_)
    if (sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
    cor(x[ok], y[ok])
}

# ============================================================================*
# ---- Reference |r|: random same-contig pairs 1-20 kb apart ----
# ============================================================================*

#' snps is sorted by contig then position, so each contig is a block.
blk <- split(seq_len(nrow(snps)), snps$contig)
starts <- sample(which(ok_pools >= min_pools), n_ref * 2)
ref_r <- map_dbl(starts, \(i) {
    b <- blk[[snps$contig[i]]]
    lo <- b[findInterval(snps$pos[i] - 20e3 - 0.5, snps$pos[b]) + 1]
    hi <- b[findInterval(snps$pos[i] + 20e3, snps$pos[b])]
    j <- lo:hi
    j <- j[abs(snps$pos[j] - snps$pos[i]) >= 1e3 & ok_pools[j] >= min_pools]
    if (length(j) == 0) return(NA_real_)
    abs(pair_r(i, j[sample.int(length(j), 1)]))
})
ref_r <- ref_r[!is.na(ref_r)][seq_len(n_ref)]
stopifnot(!anyNA(ref_r))
r99 <- unname(quantile(ref_r, 0.99))

# ============================================================================*
# ---- Correlation with the focal SNP ----
# ============================================================================*

i0 <- which(snps$contig == ctg & snps$pos == snp_pos)
stopifnot(length(i0) == 1)
near_i <- which(snps$contig == ctg & abs(snps$pos - snp_pos) <= win &
                    seq_len(nrow(snps)) != i0)
q_df <- read_rds("_data/baypass-qvalues.rds") |>
    filter(tag == "mp075", covariate == L$cov, contig == ctg) |>
    transmute(sub, pos = as.integer(pos), bf_db, rel_depth)
near <- snps[near_i, ] |>
    mutate(idx = near_i, dist = pos - snp_pos,
           r = map_dbl(near_i, \(j) pair_r(i0, j)),
           member = !is.na(r) & abs(r) >= r99) |>
    filter(!is.na(r)) |>
    left_join(q_df, by = c("sub", "pos"))

bins <- near |>
    mutate(bin = floor(dist / 1e3)) |>
    group_by(bin) |>
    summarize(snps = n(), members = sum(member), .groups = "drop") |>
    mutate(p = pbinom(members - 1, snps, 0.01, lower.tail = FALSE),
           enriched = p < 0.001)
#' Span: walk out from the focal bin, allowing one-bin gaps.
walk <- function(dir) {
    b <- 0; last <- 0
    repeat {
        nxt <- b + dir
        e1 <- bins$enriched[bins$bin == nxt]
        e2 <- bins$enriched[bins$bin == nxt + dir]
        e1 <- length(e1) == 1 && e1
        e2 <- length(e2) == 1 && e2
        if (e1) { b <- nxt; last <- nxt }
        else if (e2) { b <- nxt + dir; last <- nxt + dir }
        else break
    }
    last
}
#' The focal SNP's own bin is 0 (or -1 if dist < 0; the focal is at 0).
span_bins <- c(walk(-1), walk(1))
span <- near |>
    filter(member, floor(dist / 1e3) >= span_bins[1],
           floor(dist / 1e3) <= span_bins[2])
span_lim <- range(c(span$pos, snp_pos))

# ============================================================================*
# ---- Haplotype frequency, coherence, genes ----
# ============================================================================*

hap_i <- c(i0, span$idx)
sgn <- c(1, sign(span$r))
fo <- fmat[hap_i, , drop = FALSE]
fo[sgn < 0, ] <- 1 - fo[sgn < 0, ]
hf <- colMeans(fo, na.rm = TRUE)
cov <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    select(pool, year, gen, logN = all_of(L$cov))
hap_pools <- tibble(pool = pools, hap_freq = hf,
                    focal_freq = fmat[i0, ]) |>
    left_join(cov, by = "pool")
pw <- combn(hap_i, 2)
pw_r <- map2_dbl(pw[1, ], pw[2, ], pair_r)

feat <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz",
                 comment = "#", col_names = FALSE, col_types = "ccciicccc") |>
    set_names(c("contig", "src", "type", "start", "end", "score", "strand",
                "phase", "attr")) |>
    filter(contig == ctg, end >= snp_pos - win, start <= snp_pos + win)
tx <- feat |>
    filter(type %in% c("transcript", "mRNA")) |>
    mutate(tx = str_extract(attr, "(?<=ID=)[^;]+"),
           gene_id = str_extract(attr, "CONTIG39[+-]_g_[0-9]+"))
cds <- feat |> filter(type == "CDS")
orth <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE) |>
    distinct(tg_gene, dmel_gene)
where_is <- function(p) {
    in_cds <- any(cds$start <= p & cds$end >= p)
    in_tx <- any(tx$start <= p & tx$end >= p)
    if (in_cds) "CDS" else if (in_tx) "intron/UTR" else "intergenic"
}
span <- span |> mutate(where = map_chr(pos, where_is))
genes_in_span <- tx |>
    filter(end >= span_lim[1], start <= span_lim[2]) |>
    distinct(gene_id, start, end, strand) |>
    left_join(orth, by = c("gene_id" = "tg_gene"))

# ============================================================================*
# ---- Write ----
# ============================================================================*

near |>
    filter(abs(dist) <= 20e3) |>
    transmute(pos, dist, r = round(r, 3), member,
              in_span = member & pos >= span_lim[1] & pos <= span_lim[2],
              bf_db = round(bf_db, 2)) |>
    write_csv(L$out("haplotype-snps", "csv"))
hap_pools |>
    mutate(across(c(hap_freq, focal_freq), \(v) round(v, 4))) |>
    write_csv(L$out("haplotype-pools", "csv"))

sink(out)
cat("Haplotype around ", L$label, ", focal SNP ", ctg, ":",
    format(snp_pos, big.mark = ","), " (`_R/dhc1-haplotype.R`, locus ",
    L$name, ").\nCovariate: ", L$cov, " (shown as logN below). Post hoc. ",
    "mp075 inputs, 17 SN pools; rules in the script header.\n", sep = "")
cat("\nReference |r| (", n_ref, " random same-contig pairs 1-20 kb apart): ",
    "median ", sprintf("%.2f", median(ref_r)), ", 95th ",
    sprintf("%.2f", quantile(ref_r, 0.95)), ", 99th (membership cut, r99) ",
    sprintf("%.2f", r99), ".\n", sep = "")
cat("SNPs within ", win / 1e3, " kb with >= ", min_pools, " pools: ",
    nrow(near), "; members: ", sum(near$member), " (",
    sprintf("%.1f", 100 * mean(near$member)), "%; 1% expected by chance).\n",
    sep = "")

cat("\n== Members per 1-kb bin, -20 to +20 kb (enriched: binomial P < 0.001",
    "vs. 1%)\n\n")
bins |>
    filter(bin >= -20, bin < 20) |>
    mutate(from_kb = bin, p = signif(p, 2)) |>
    select(from_kb, snps, members, p, enriched) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nEnriched bins farther out (beyond +/-20 kb): ",
    bins |> filter(enriched, bin < -20 | bin >= 20) |> nrow(), " of ",
    bins |> filter(bin < -20 | bin >= 20) |> nrow(), "\n", sep = "")

cat("\n== Span\n\n")
cat("Bins ", span_bins[1], " to ", span_bins[2], " kb; outermost members ",
    span_lim[1], "-", span_lim[2], " (", sprintf("%.1f", diff(span_lim) / 1e3),
    " kb; ", span_lim[1] - snp_pos, " to +", span_lim[2] - snp_pos,
    " bp from the focal SNP).\n", sep = "")
cat("SNPs tested in the span: ",
    sum(near$pos >= span_lim[1] & near$pos <= span_lim[2]), "; members: ",
    nrow(span), " plus the focal SNP.\n", sep = "")
cat("Median |r| among all pairs of span members (incl. focal): ",
    sprintf("%.2f", median(abs(pw_r), na.rm = TRUE)), " (",
    length(pw_r), " pairs).\n", sep = "")
cat("Members by location: ",
    paste(names(table(span$where)), table(span$where), sep = " ",
          collapse = "; "), ".\n", sep = "")
cat("\nGenes overlapping the span (Dmel best hit):\n")
genes_in_span |> as.data.frame() |> print(row.names = FALSE)

cat("\nSpan members (r with focal; BF: mp075, logN, NA = dropped for",
    "depth):\n")
span |>
    transmute(pos, dist, r = round(r, 2), where, bf_db = round(bf_db, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\n== Haplotype frequency per pool (members oriented to the focal",
    "SNP)\n\n")
hap_pools |>
    arrange(logN) |>
    mutate(across(c(hap_freq, focal_freq, logN), \(v) round(v, 3))) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nr with logN: haplotype ", sprintf("%.2f", cor(hf, hap_pools$logN)),
    ", focal SNP ", sprintf("%.2f", cor(fmat[i0, ], hap_pools$logN)),
    ", haplotype without the focal SNP ",
    sprintf("%.2f", cor(colMeans(fo[-1, , drop = FALSE], na.rm = TRUE),
                        hap_pools$logN)),
    ".\n", sep = "")
sink()
cat(readLines(out), sep = "\n")
