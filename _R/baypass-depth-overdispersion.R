#'
#' Do real read counts vary more than BayPass's read-sampling model allows,
#' and more so at low depth? (2026-12-01; exploratory.) Under the filtered
#' POD null, the share of small empirical p-values falls steadily with a
#' SNP's median relative depth (`_data/baypass-pod-threshold.txt`,
#' diagnostic in step 5). One explanation: real counts carry extra noise
#' (PCR duplicates, mapping error, degraded DNA) beyond the binomial read
#' sampling that BayPass assumes and the POD reproduces, and that noise
#' matters most where depth is low.
#'
#'   1. XtX (posterior mean M_XtX, a SNP's differentiation among pools
#'      given Ω) of real vs. POD SNPs by depth bin. If real counts are
#'      overdispersed relative to the model, real XtX exceeds POD XtX, and
#'      by more at lower depth. Real: run 1 of the hm_logN_6 runs,
#'      subsamples 1-3 (XtX barely depends on the covariate; rows of
#'      `_summary_pi_xtx.out.gz` follow `tany.snpdet.sub<k>`). POD: run 1 of
#'      the hm_logN_6 POD (rows in POD SNP order).
#'   2. Direct check on read counts, mp100 (no missing pools), subsample 1
#'      vs. the mp100 POD: per SNP, the variance across pools of the
#'      read-count frequency, scaled by p(1 - p) at the mean frequency p
#'      (an F_ST-like ratio), and the share of it expected from read
#'      sampling alone (mean over pools of 1 / depth). Compared by depth bin.
#'      Real and POD pools share depths (POD SNPs copy real SNPs' depths),
#'      so a difference is in the frequencies, not the depths.
#'
#' Depth: median relative depth (depth / pool median, pools with reads),
#' `_data/baypass-snp-depth.rds` and `tany_dir("baypass-pod",
#' "pod-rel-depth.rds")` (`_R/baypass-snp-depth.R`).
#'
#' Reads `tany_dir("baypass-beta")`, `tany_dir("baypass-pod")`,
#' `tany_dir("baypass-inputs")`. Writes `_data/baypass-depth-overdispersion.txt`.
#'

library(tidyverse)

source("_R/data-dir.R")

out_file <- "_data/baypass-depth-overdispersion.txt"
sink(out_file, split = TRUE)

tags <- c("mp050", "mp075", "mp100")
cv <- "hm_logN_6"
bin_breaks <- c(0, 0.5, 0.67, 0.9, 1.1, 1.3, Inf)
bin_of <- function(x) cut(x, bin_breaks, right = FALSE)

untar_tmp <- function(tar, members) {
    tmp <- tempfile()
    untar(tar, files = members, exdir = tmp)
    file.path(tmp, members)
}
read_xtx <- function(fn) {
    data.table::fread(cmd = paste0("gzip -dc '", fn, "'"),
                      select = c("MRK", "M_XtX"), data.table = FALSE)
}

snp_depth <- read_rds("_data/baypass-snp-depth.rds")
pod_depth <- read_rds(tany_dir("baypass-pod", "pod-rel-depth.rds"))



# =============================================================================*
# ---- 1. XtX by depth bin ----
# =============================================================================*


xtx <- map(tags, \(t) {
    real <- map(1:3, \(k) {
        nm <- sprintf("baypass-%s-sub%i-%s-beta0-run1", t, k, cv)
        fns <- untar_tmp(tany_dir("baypass-beta", paste0(nm, ".tar")),
                         file.path(nm, c(sprintf("tany-%s-sub%i-%s-beta0-run1_summary_pi_xtx.out.gz",
                                                 t, k, cv),
                                         sprintf("tany.snpdet.sub%i", k))))
        x <- read_xtx(fns[[1]])
        det <- read_table(fns[[2]], col_names = c("contig", "pos", "ref", "alt"),
                          col_types = "cdcc")
        stopifnot(nrow(x) == nrow(det), all(x$MRK == seq_len(nrow(det))))
        det |>
            select(contig, pos) |>
            mutate(tag = t, sub = k, xtx = x$M_XtX)
    }) |>
        list_rbind() |>
        left_join(snp_depth |> select(tag, sub, contig, pos, rel_depth),
                  by = c("tag", "sub", "contig", "pos"))
    stopifnot(!anyNA(real$rel_depth))
    np <- sprintf("baypass-pod-%s-%s-run1", t, cv)
    px <- read_xtx(untar_tmp(tany_dir("baypass-pod", paste0(np, ".tar")),
                             file.path(np, sprintf("tany-pod-%s-%s-run1_summary_pi_xtx.out.gz",
                                                   t, cv))))
    pd <- pod_depth$rel_depth[pod_depth$tag == t]
    stopifnot(nrow(px) == length(pd))
    bind_rows(real |> transmute(tag, source = "real", rel_depth, xtx),
              tibble(tag = t, source = "POD", rel_depth = pd, xtx = px$M_XtX))
}) |>
    list_rbind() |>
    mutate(bin = bin_of(rel_depth))

xtx_tab <- xtx |>
    group_by(tag, bin, source) |>
    summarize(n = n(), q50 = median(xtx), q90 = quantile(xtx, 0.9),
              q99 = quantile(xtx, 0.99), .groups = "drop") |>
    pivot_wider(names_from = source, values_from = c(n, q50, q90, q99)) |>
    mutate(r50 = q50_real / q50_POD, r90 = q90_real / q90_POD,
           r99 = q99_real / q99_POD)

cat("== 1. M_XtX by median relative depth, real (3 subsamples) vs. POD,",
    cv, "run 1; r = real / POD\n")
xtx_tab |>
    select(tag, bin, n_real, n_POD, q50_real, q50_POD, q90_real, q90_POD,
           q99_real, q99_POD, r50, r90, r99) |>
    mutate(across(c(starts_with("q")), \(x) round(x, 2)),
           across(starts_with("r"), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()
cat("\nOverall (all bins) real / POD:\n")
xtx |>
    group_by(tag, source) |>
    summarize(q50 = median(xtx), q90 = quantile(xtx, 0.9),
              q99 = quantile(xtx, 0.99), .groups = "drop") |>
    pivot_wider(names_from = source, values_from = c(q50, q90, q99)) |>
    transmute(tag, r50 = round(q50_real / q50_POD, 3),
              r90 = round(q90_real / q90_POD, 3),
              r99 = round(q99_real / q99_POD, 3)) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 2. read-count variance, mp100 ----
# =============================================================================*


count_stats <- function(g) {
    ref <- g[, seq(1, ncol(g), 2)]
    dep <- ref + g[, seq(2, ncol(g), 2)]
    stopifnot(all(dep > 0))
    f <- ref / dep
    p <- rowMeans(f)
    v <- apply(f, 1, var)
    tibble(p = p, fst_like = v / (p * (1 - p)),
           read_share = rowMeans(1 / dep))
}

fns <- untar_tmp(tany_dir("baypass-inputs", "baypass-inputs_mp100_3.tar.gz"),
                 file.path("baypass-inputs_mp100",
                           c("tany.genobaypass.sub1", "tany.snpdet.sub1")))
real_c <- count_stats(as.matrix(data.table::fread(fns[[1]], header = FALSE)))
det <- read_table(fns[[2]], col_names = c("contig", "pos", "ref", "alt"),
                  col_types = "cdcc")
stopifnot(nrow(det) == nrow(real_c))
real_c <- real_c |>
    mutate(contig = det$contig, pos = det$pos, tag = "mp100", sub = 1L) |>
    left_join(snp_depth |> select(tag, sub, contig, pos, rel_depth),
              by = c("tag", "sub", "contig", "pos"))
stopifnot(!anyNA(real_c$rel_depth))
pfn <- untar_tmp(tany_dir("baypass-pod", "baypass-pod-inputs.tar.gz"),
                 "baypass-pod_mp100/tany-pod.genobaypass")
pod_c <- count_stats(as.matrix(data.table::fread(pfn, header = FALSE))) |>
    mutate(rel_depth = pod_depth$rel_depth[pod_depth$tag == "mp100"])

#' Drop near-fixed SNPs, where the ratio is unstable.
cnt <- bind_rows(real_c |> mutate(source = "real"),
                 pod_c |> mutate(source = "POD")) |>
    filter(p >= 0.05, p <= 0.95) |>
    mutate(bin = bin_of(rel_depth))

cat("\n\n== 2. mp100 read counts (subsample 1 vs. POD; mean frequency",
    "0.05-0.95): median across-pool variance of frequency / p(1 - p), and",
    "median read-sampling share (mean 1 / depth)\n")
cnt |>
    group_by(bin, source) |>
    summarize(n = n(), fst_like = median(fst_like),
              read_share = median(read_share), .groups = "drop") |>
    pivot_wider(names_from = source, values_from = c(n, fst_like, read_share)) |>
    mutate(ratio = fst_like_real / fst_like_POD) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
