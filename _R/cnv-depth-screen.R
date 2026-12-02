#'
#' Copy-number screen from read depth (structural-variant option 1; owner,
#' 2026-12-01): do windows whose read depth varies among the 17 SN pools
#' track abundance? A deletion or duplication at different frequencies in
#' different generations changes the pools' depth there, relative to the
#' rest of the genome. Sees only copy-number changes of sequence in the
#' assembly, about 1 kb or longer; not insertions of new sequence,
#' inversions, or small indels.
#'
#' Rules (fixed 2026-12-01, before running):
#'   1. Windows: 1 kb, non-overlapping, along each contig (a last partial
#'      window is dropped). Kept if < 10% N in the assembly and the median
#'      over the 17 SN pools of normalized depth (below) is >= 0.25.
#'   2. Depth: mean read depth per window from `04-bam-cov` (MAPQ >= 20,
#'      primary alignments, duplicates not removed; `tany_dir("bam-cov")`),
#'      divided by the pool's median over kept windows; log2(x + 0.01).
#'   3. GC correction, per pool: loess (span 0.3) of log2 depth on the
#'      window's GC fraction over kept windows; the residual is the
#'      corrected log2 depth (degraded archival DNA can bias depth by GC).
#'   4. Association, per window and covariate (hm_logN_6, logN, logN_lag1,
#'      `_data/baypass-covariates.csv`): Pearson r of corrected log2 depth
#'      with the covariate across the 17 SN pools, as Fisher's
#'      z = atanh(r) sqrt(17 - 3), which is standard normal for a window with
#'      no association if pools were independent draws. Null: Efron's
#'      empirical null (owner, 2026-12-02; `locfdr`, maximum-likelihood fit
#'      to the central z values): a normal with mean and SD estimated from
#'      the bulk of windows, so a shift or spread shared by all windows
#'      (pool-level effects such as DNA quality varying with the
#'      covariate) is absorbed while windows in the tails can still stand
#'      out. p = two-sided tail of that normal; Storey's q per covariate.
#'      Candidates: q <= 0.10. Candidate windows within 1 kb are merged into
#'      regions.
#'      History: the first rule (p = rank of |r| among all windows) made p
#'      uniform by construction; the second (200 permutations of the
#'      covariate among pools) didn't absorb a genome-wide depth shift with
#'      logN (median r 0.13; 57,836 windows at q <= 0.10 for logN).
#'   5. Descriptive, for candidate regions: r leaving out each pool;
#'      variability of depth among pools (SD of corrected log2 depth, as a
#'      robust z against all windows), in the 17 SN pools and in the 18
#'      spatial pools of 2019; genes overlapping or within 10 kb.
#'
#' Window depths per pool are cached in `_data/cnv-windows/` (local,
#' `.rds`). Writes `_data/cnv-depth-screen.txt`, `_data/cnv-depth-screen.csv`
#' (candidate regions), and `_plots/cnv-depth-screen.pdf`.
#'

library(tidyverse)
library(seqinr)
count <- dplyr::count

source("_R/data-dir.R")

out_file <- "_data/cnv-depth-screen.txt"
cache_dir <- "_data/cnv-windows"
dir.create(cache_dir, showWarnings = FALSE)

win <- 1000L
covariates <- c("hm_logN_6", "logN", "logN_lag1")
time_pools <- read_lines("_bash/samples/time-pools.txt")
space_pools <- read_lines("_bash/samples/space-pools.txt")



# =============================================================================*
# ---- windows ----
# =============================================================================*


asm <- read.fasta("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz",
                  seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE)
windows <- imap(asm, \(x, ctg) {
    s <- toupper(x[[1]])
    n <- nchar(s) %/% win
    if (n == 0) return(NULL)
    starts <- (seq_len(n) - 1L) * win
    sub <- substring(s, starts + 1L, starts + win)
    tibble(contig = ctg, w = seq_len(n) - 1L, start = starts,
           gc = str_count(sub, "[GC]") / pmax(str_count(sub, "[ACGT]"), 1),
           n_frac = str_count(sub, "N") / win)
}) |>
    list_rbind()
rm(asm)

#' Mean depth per window from a bedGraph (zero-based, half-open; intervals
#' cut at window edges).
window_depth <- function(p) {
    cf <- file.path(cache_dir, paste0(p, ".rds"))
    if (file.exists(cf)) return(read_rds(cf))
    b <- data.table::fread(cmd = paste0("gzip -dc '", tany_dir("bam-cov",
                                                               paste0(p, "_bwa_cov.bed.gz")), "'"),
                           col.names = c("contig", "s", "e", "d"))
    b <- b[d > 0]
    b[, `:=`(w1 = s %/% win, w2 = (e - 1L) %/% win)]
    one <- b[w1 == w2, .(bp_d = sum(as.numeric(d) * (e - s))), by = .(contig, w = w1)]
    multi <- b[w1 != w2]
    if (nrow(multi) > 0) {
        multi <- multi[, .(w = w1:w2), by = .(contig, s, e, d, w1, w2)]
        multi[, `:=`(lo = pmax(s, w * win), hi = pmin(e, (w + 1L) * win))]
        multi <- multi[, .(bp_d = sum(as.numeric(d) * (hi - lo))), by = .(contig, w)]
        one <- data.table::rbindlist(list(one, multi))[, .(bp_d = sum(bp_d)), by = .(contig, w)]
    }
    out <- as_tibble(one) |> mutate(depth = bp_d / win, .keep = "unused")
    write_rds(out, cf, compress = "gz")
    out
}
dep <- map(c(time_pools, space_pools), \(p) {
    window_depth(p) |> mutate(pool = p)
}) |>
    list_rbind()

mat_of <- function(pools) {
    windows |>
        select(contig, w) |>
        left_join(dep |> filter(pool %in% pools) |>
                      pivot_wider(names_from = pool, values_from = depth),
                  by = c("contig", "w")) |>
        select(all_of(pools)) |>
        as.matrix() |>
        (\(m) {
            m[is.na(m)] <- 0
            m
        })()
}
d_time <- mat_of(time_pools)
d_space <- mat_of(space_pools)



# =============================================================================*
# ---- normalization and GC ----
# =============================================================================*


sink(out_file, split = TRUE)

#' Rule 1-2: normalized depth with pool medians over windows passing the N
#' filter first, then the depth filter, then medians again over kept
#' windows.
ok_n <- windows$n_frac < 0.1
norm <- function(m, keep) sweep(m, 2, apply(m[keep, , drop = FALSE], 2, median), "/")
keep <- ok_n & apply(norm(d_time, ok_n), 1, median) >= 0.25
cat("== Windows:", nrow(windows), "of 1 kb;", sum(ok_n), "with < 10% N;",
    sum(keep), "kept (median normalized depth over SN pools >= 0.25)\n")
gc_correct <- function(m) {
    l2 <- log2(norm(m, keep)[keep, , drop = FALSE] + 0.01)
    gc <- windows$gc[keep]
    apply(l2, 2, \(y) {
        fit <- loess(y ~ gc, span = 0.3, degree = 2,
                     control = loess.control(surface = "interpolate"))
        y - predict(fit, gc)
    })
}
#' Corrected matrices are cached (local) so the association step can be
#' rerun quickly; delete `corrected.rds` to rebuild.
cc_file <- file.path(cache_dir, "corrected.rds")
if (file.exists(cc_file)) {
    cc <- read_rds(cc_file)
    stopifnot(identical(cc$keep, keep))
} else {
    cc <- list(keep = keep, time = gc_correct(d_time), space = gc_correct(d_space))
    write_rds(cc, cc_file, compress = "gz")
}
c_time <- cc$time
c_space <- cc$space
kw <- windows[keep, ]
cat("Pool medians of depth (SN pools):",
    paste(round(apply(d_time[keep, ], 2, median), 1), collapse = " "), "\n")
cat("SD of corrected log2 depth over windows, per SN pool:",
    paste(round(apply(c_time, 2, sd), 3), collapse = " "), "\n")



# =============================================================================*
# ---- association ----
# =============================================================================*


cov_df <- read_csv("_data/baypass-covariates.csv", col_types = cols())
stopifnot(identical(cov_df$pool[match(time_pools, cov_df$pool)], time_pools))
cov_m <- as.matrix(cov_df[match(time_pools, cov_df$pool), covariates])

#' Pearson r of each window (row) with each covariate.
row_cor <- function(m, x) {
    mc <- m - rowMeans(m)
    xc <- x - mean(x)
    as.vector(mc %*% xc) / (sqrt(rowSums(mc^2)) * sqrt(sum(xc^2)))
}
n_pools <- length(time_pools)
null_fits <- list()
res <- map(covariates, \(cv) {
    x <- cov_m[, cv]
    r <- row_cor(c_time, x)
    z <- atanh(r) * sqrt(n_pools - 3)
    #' locfdr warns when its fit of the overall z density is poor; kept
    #' and reported.
    warn <- character(0)
    fit <- withCallingHandlers(
        locfdr::locfdr(z, nulltype = 1, plot = 0),
        warning = \(w) {
            warn <<- c(warn, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    d0 <- fit$fp0["mlest", "delta"]
    s0 <- fit$fp0["mlest", "sigma"]
    null_fits[[cv]] <<- tibble(covariate = cv, delta = d0, sigma = s0,
                               p0 = fit$fp0["mlest", "p0"],
                               z_q25 = quantile(z, 0.25), z_q50 = median(z),
                               z_q75 = quantile(z, 0.75),
                               warnings = paste(unique(str_squish(warn)),
                                                collapse = " | "))
    p <- 2 * pnorm(-abs(z - d0) / s0)
    qv <- qvalue::qvalue(p)
    kw |>
        mutate(covariate = cv, r = r, z = z, p = p, q = qv$qvalues, pi0 = qv$pi0)
}) |>
    list_rbind()

#' Variability among pools: robust z of the SD of corrected log2 depth.
rz <- function(s) (s - median(s)) / mad(s)
kw <- kw |>
    mutate(sd_time = apply(c_time, 1, sd), sd_space = apply(c_space, 1, sd),
           z_time = rz(sd_time), z_space = rz(sd_space))
res <- res |> left_join(kw |> select(contig, w, sd_time, z_time, sd_space, z_space),
                        by = c("contig", "w"))

cat("\n== Association of corrected log2 depth with each covariate (17 SN pools)\n")
res |>
    group_by(covariate) |>
    summarize(windows = n(), pi0 = round(pi0[[1]], 3),
              median_r = round(median(r), 3),
              q99_abs_r = round(quantile(abs(r), 0.99), 3),
              min_q = signif(min(q), 3), q10 = sum(q <= 0.10),
              .groups = "drop") |>
    as.data.frame() |>
    print()
cat("Empirical null fitted to the central z values (theoretical: mean 0, SD 1):\n")
nf <- list_rbind(null_fits)
nf |>
    select(-warnings) |>
    mutate(across(where(is.double), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()
cat("locfdr warnings:\n")
walk2(nf$covariate, nf$warnings, \(k, w) cat(" ", k, ":", if (w == "") "none" else w, "\n"))

cand <- res |> filter(q <= 0.10)
if (nrow(cand) > 0) {
    regs <- cand |>
        arrange(covariate, contig, w) |>
        group_by(covariate, contig) |>
        mutate(reg = cumsum(c(TRUE, diff(w) > 2))) |>
        group_by(covariate, contig, reg) |>
        summarize(from = min(start), to = max(start) + win, windows = n(),
                  r_mean = mean(r), min_q = min(q),
                  z_time = max(z_time), z_space = max(z_space), .groups = "drop")
    gff <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#",
                    col_names = c("contig", "source", "type", "start", "end",
                                  "score", "strand", "phase", "attributes"),
                    col_types = "ccciicccc") |>
        mutate(transcript = str_match(attributes, "ID=([^;]+)")[, 2])
    regs <- regs |>
        mutate(genes = pmap_chr(list(contig, from, to), \(c, lo, hi) {
            g <- gff |> filter(contig == c, end >= lo - 10000, start <= hi + 10000)
            paste(g$transcript, collapse = ", ")
        }))
    write_csv(regs |> select(-reg) |>
                  mutate(across(where(is.double), \(x) signif(x, 4))),
              "_data/cnv-depth-screen.csv")
    cat("\n== Candidate regions (q <= 0.10; windows within 1 kb merged), by",
        "covariate (all in `_data/cnv-depth-screen.csv`):\n")
    print(as.data.frame(count(regs, covariate, name = "regions")))
    cat("Up to 15 per covariate, smallest q first:\n")
    regs |>
        group_by(covariate) |>
        arrange(min_q, desc(abs(r_mean)), .by_group = TRUE) |>
        slice_head(n = 15) |>
        ungroup() |>
        mutate(across(c(r_mean, z_time, z_space), \(x) round(x, 2)),
               min_q = signif(min_q, 3),
               genes = str_trunc(str_remove_all(genes, "_anno[12]"), 50)) |>
        select(-reg) |>
        as.data.frame() |>
        print()
} else {
    cat("\nNo window at q <= 0.10 for any covariate.\n")
}
cat("\nTop 10 windows per covariate by |r|:\n")
res |>
    group_by(covariate) |>
    slice_max(abs(r), n = 10, with_ties = FALSE) |>
    ungroup() |>
    transmute(covariate, contig, start, r = round(r, 3), p = signif(p, 2),
              q = signif(q, 3), z_time = round(z_time, 1),
              z_space = round(z_space, 1)) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)

#' Plot: depth vs. covariate for the top 12 windows of hm_logN_6.
top <- res |>
    filter(covariate == "hm_logN_6") |>
    slice_max(abs(r), n = 12, with_ties = FALSE)
idx <- match(paste(top$contig, top$w), paste(kw$contig, kw$w))
pd <- map(seq_along(idx), \(i) {
    tibble(window = sprintf("%s:%d (r %.2f, q %.2g)", top$contig[i], top$start[i],
                            top$r[i], top$q[i]),
           pool = time_pools, log2_depth = c_time[idx[i], ],
           hm_logN_6 = cov_m[, "hm_logN_6"])
}) |>
    list_rbind()
dir.create("_plots", showWarnings = FALSE)
pdf("_plots/cnv-depth-screen.pdf", width = 10, height = 7)
print(pd |>
          ggplot(aes(hm_logN_6, log2_depth)) +
          geom_point() +
          geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4) +
          facet_wrap(~ window, scales = "free_y") +
          labs(y = "Corrected log2 depth") +
          theme_classic(base_size = 8))
print(res |>
          ggplot(aes(r)) +
          geom_histogram(bins = 100) +
          facet_wrap(~ covariate) +
          labs(x = "Pearson r, corrected log2 depth vs. covariate (all windows)") +
          theme_classic())
invisible(dev.off())
