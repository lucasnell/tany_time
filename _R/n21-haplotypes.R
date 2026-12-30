#'
#' Linkage check of the top 21-pool SNPs (owner, 2026-12-30): is each a
#' single site or part of a haplotype? Post hoc. Same idea as
#' `_R/dhc1-haplotype.R`, for all SNPs of `_R/n21-top-snps.R` at once, on
#' the 21-pool inputs (`mp075n21`).
#'
#' Rules, set before running:
#'   - Linked: |r| between the pool frequencies of two SNPs >= r99, the
#'     99th percentile over 20,000 random pairs 1-20 kb apart on a contig;
#'     data in >= 17 of 21 pools for both. ~1% of unlinked SNPs pass.
#'   - Span: 1-kb bins within 50 kb; a bin is enriched when its count of
#'     linked SNPs has binomial P < 0.001 against 1%. The span runs from
#'     the focal SNP's bins (within 1 kb either side) outwards over
#'     enriched bins, allowing one-bin gaps.
#'   - Haplotype: >= 3 linked SNPs in the span. Fewer: single site or pair.
#'   - Haplotype frequency: mean over linked SNPs in the span, oriented to
#'     the focal SNP; its r with the covariate leaves the focal SNP out.
#'   - Comparison: the same for 1,000 random SNPs. Linked SNPs drift
#'     together, so a haplotype isn't evidence for selection; it shows the
#'     signal isn't an error at one site.
#'
#' Writes `_data/n21-haplotypes.txt`, `_data/n21-haplotypes.csv` (per
#' SNP), and `_data/n21-haplotypes-linked.csv` (linked SNPs in the spans).
#'
library(tidyverse)
source("_R/data-dir.R")
source("_R/n21-top-snps.R")
set.seed(20261230)
options(width = 150)
min_pools <- 17L

d <- load_n21()
f <- d$a / d$n
snps <- d$snps
ok <- which(rowSums(is.finite(f)) >= min_pools)
f <- f[ok, ]; snps <- snps[ok, ]
rm(d)
blk <- split(seq_len(nrow(snps)), snps$contig)

#' SNPs within `win` bp of row i.
near <- function(i, win) {
    b <- blk[[snps$contig[i]]]
    p <- snps$pos[b]
    b[(findInterval(snps$pos[i] - win - 1L, p) + 1L):
          findInterval(snps$pos[i] + win, p)]
}
ref_r <- map_dbl(sample(nrow(snps), 21000), \(i) {
    j <- near(i, 20000)
    j <- j[abs(snps$pos[j] - snps$pos[i]) >= 1000]
    if (length(j) == 0) return(NA_real_)
    abs(safe_cor(f[i, ], f[j[sample.int(length(j), 1)], ]))
})
ref_r <- head(ref_r[!is.na(ref_r)], 20000)
stopifnot(length(ref_r) == 20000)
r99 <- unname(quantile(ref_r, 0.99))

check <- function(i) {
    j <- setdiff(near(i, 50000), i)
    r <- suppressWarnings(as.vector(cor(f[i, ], t(f[j, , drop = FALSE]),
                                        use = "pairwise.complete.obs")))
    x <- tibble(j, pos = snps$pos[j], dist = snps$pos[j] - snps$pos[i], r) |>
        filter(!is.na(r)) |>
        mutate(linked = abs(r) >= r99, bin = floor(dist / 1000))
    en <- x |> group_by(bin) |>
        summarize(p = pbinom(sum(linked) - 1, n(), 0.01, lower.tail = FALSE)) |>
        filter(p < 0.001) |> pull(bin)
    walk <- function(b, s) {
        repeat {
            if ((b + s) %in% en) b <- b + s
            else if ((b + 2 * s) %in% en) b <- b + 2 * s
            else return(b)
        }
    }
    lim <- c(walk(-1, -1), walk(0, 1))
    list(tested_1kb = sum(abs(x$dist) <= 1000),
         max_r = max(abs(x$r[abs(x$dist) <= 1000]), -Inf),
         linked = x |> filter(linked, bin >= lim[1], bin <= lim[2]))
}
span_kb <- \(l) if (nrow(l) == 0) 0 else diff(range(c(0, l$dist))) / 1000

bf <- read_rds("_data/baypass-bf-n21.rds") |>
    transmute(covariate, contig = as.character(contig), pos, bf_db)
idx <- match(targets$id, paste0(snps$contig, ":", snps$pos))
stopifnot(!anyNA(idx))
res <- map(idx, check)
linked <- map2(res, seq_along(idx), \(x, k) x$linked |>
                   mutate(id = targets$id[k], covariate = targets$covariate[k],
                          contig = targets$contig[k])) |>
    list_rbind() |>
    left_join(bf, by = c("covariate", "contig", "pos"))
tab <- map(seq_along(idx), \(k) {
    l <- res[[k]]$linked
    cv <- covs[[targets$covariate[k]]]
    hf <- if (nrow(l) > 0) {
        m <- f[l$j, , drop = FALSE]
        m[l$r < 0, ] <- 1 - m[l$r < 0, ]
        colMeans(m, na.rm = TRUE)
    } else rep(NA_real_, length(pools))
    b <- linked$bf_db[linked$id == targets$id[k]]
    tibble(tested_1kb = res[[k]]$tested_1kb, max_r_1kb = res[[k]]$max_r,
           linked = nrow(l), span_kb = span_kb(l),
           r_focal = safe_cor(f[idx[k], ], cv), r_linked = safe_cor(hf, cv),
           linked_bf_max = if (length(b)) max(b, na.rm = TRUE) else NA,
           linked_bf20 = sum(b >= 20, na.rm = TRUE))
}) |> list_rbind()
tab <- bind_cols(targets, tab) |>
    left_join(bf, by = c("covariate", "contig", "pos")) |>
    mutate(call = case_when(linked >= 3 ~ "haplotype", linked > 0 ~ "pair",
                            TRUE ~ "single site"))
write_csv(select(tab, -id), "_data/n21-haplotypes.csv")
linked |> select(id, covariate, pos, dist, r, bf_db) |>
    mutate(across(c(r, bf_db), \(v) round(v, 3))) |>
    write_csv("_data/n21-haplotypes-linked.csv")

rnd <- map(sample(nrow(snps), 1000), \(i) {
    x <- check(i)
    tibble(linked = nrow(x$linked), span = span_kb(x$linked))
}) |> list_rbind()

out <- "_data/n21-haplotypes.txt"
sink(out)
cat("Linkage check of the top 21-pool SNPs (`_R/n21-haplotypes.R`,",
    "2026-12-30). Post hoc.\nRules in the script header. Linked: |r| >=",
    sprintf("%.2f", r99), "(99th percentile of random pairs; median",
    sprintf("%.2f).\n\n", median(ref_r)))
cat("linked: SNPs in the span; r_focal, r_linked: r with the covariate of",
    "the focal SNP and of\nthe linked SNPs' mean frequency (focal left out);",
    "linked_bf_max, linked_bf20: highest BF\namong them, and number >= 20",
    "dB.\n\n")
tab |> transmute(timing, rank, snp = id, bf = round(bf_db, 1), tested_1kb,
                 max_r_1kb = round(max_r_1kb, 2), linked,
                 span_kb = round(span_kb, 1), r_focal = round(r_focal, 2),
                 r_linked = round(r_linked, 2),
                 linked_bf_max = round(linked_bf_max, 1), linked_bf20, call) |>
    as.data.frame() |> print(row.names = FALSE)
cat("\n1,000 random SNPs: with 0 linked SNPs ",
    sprintf("%.0f%%", 100 * mean(rnd$linked == 0)), ", 1-2 ",
    sprintf("%.0f%%", 100 * mean(rnd$linked %in% 1:2)), ", >= 3 ",
    sprintf("%.0f%%", 100 * mean(rnd$linked >= 3)), "; >= 10 ",
    sprintf("%.0f%%", 100 * mean(rnd$linked >= 10)),
    ". Median span where >= 3: ",
    sprintf("%.1f", median(rnd$span[rnd$linked >= 3])), " kb.\n", sep = "")
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
