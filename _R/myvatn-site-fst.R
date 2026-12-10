#'
#' Pairwise F_ST between Mývatn sites sampled in the same generation, as a
#' check of panmixia across the lake (owner, 2026-12-10):
#'
#'   2019:  MySN-19 (SN), MyKS-19-B (KS, 7 males), MyBR-19 (BR; 3 weeks
#'          earlier than the other two)
#'   2011 generation 1:  H-1-11 (H) and KS-1-11 (KS), one day apart
#'
#' Reference pairs, for scale (the estimator's expectation is 0 for two
#' samples of one population, so these show what a real difference looks
#' like):
#'
#'   one generation of drift at SN: generation 1 vs. 2 of the same year
#'          (1999, 2002, 2007, 2008; all four years where both pools passed
#'          QC)
#'   MySN-19 vs. other lakes in 2019, the owner's groups in
#'          `_R/pool-admixture.R`: very closely related (Mik-19, Skj-19,
#'          Vik-19) and "about as related as Mývatn sites to each other"
#'          (Sva-19)
#'
#' Estimator: Hivert et al. 2018 (doi:10.1534/genetics.118.300900),
#' `poolfstat::compute.pairwiseFST(method = "Anova")`, which corrects for
#' both pool sampling (haploid pool size 2 x males) and read sampling.
#' SE by block jackknife, blocks of ~1 Mb (number of SNPs / 92 per block;
#' assembly ~92 Mb).
#'
#' Sites: each pool's partially masked SNAPE sync (coverage, repeat, and
#' indel masks, as in `04-combine-syncs`), from the `01-snape` archives in
#' `tany_dir("snape")`. For each pair, a site is used if neither pool is
#' masked there and SNAPE calls at least one of the two polymorphic
#' (P >= 0.9), as `04-combine-syncs` does for a set. Reads of a pool SNAPE
#' calls monomorphic (P <= 0.1) are assigned to the reference base
#' (`--clean-mono 0.1`, as for BayPass). The two alleles with most reads
#' over the pair are kept; then pooled minor-allele read frequency
#' >= 0.05 (0.01 as a sensitivity check).
#'
#' Cache: per-site counts and SNAPE P for all 17 pools at sites where any
#' pool has P >= 0.9, `tany_dir("myvatn-fst", "sites.tsv.gz")` (slow,
#' written if absent; delete to rebuild), with the extraction log
#' `sites-log.txt` next to it.
#'
#' Writes `_data/myvatn-site-fst.csv` and `_data/myvatn-site-fst.txt`.
#'

library(tidyverse)
library(poolfstat)

source("_R/data-dir.R")

pairs <- tribble(
    ~group,                     ~pool1,           ~pool2,
    "Mývatn sites, 2019",       "MySN-19_S19",    "MyKS-19-B_S18",
    "Mývatn sites, 2019",       "MySN-19_S19",    "MyBR-19_S17",
    "Mývatn sites, 2019",       "MyKS-19-B_S18",  "MyBR-19_S17",
    "Mývatn sites, 2011 gen 1", "H-1-11_S9",      "KS-1-11_S45",
    "SN, gen 1 vs. 2",          "SN-1-99_S28",    "SN-2-99_S38",
    "SN, gen 1 vs. 2",          "SN-1-02_S55",    "SN-2-02_S30",
    "SN, gen 1 vs. 2",          "SN-1-07_S23",    "SN-2-07_S31",
    "SN, gen 1 vs. 2",          "SN-1-08_S24",    "SN-2-08_S32",
    "Other lakes, 2019",        "MySN-19_S19",    "Mik-19_S15",
    "Other lakes, 2019",        "MySN-19_S19",    "Skj-19_S22",
    "Other lakes, 2019",        "MySN-19_S19",    "Vik-19_S41",
    "Other lakes, 2019",        "MySN-19_S19",    "Sva-19_S39")

pools <- unique(c(pairs$pool1, pairs$pool2))

n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
n_hap <- set_names(2L * n_adults$n_adults, n_adults$pool)[pools]
stopifnot(!anyNA(n_hap))

MIN_PP <- 0.9
MAX_PP_MONO <- 0.1
MIN_MAF <- 0.05
MIN_MAF_SENS <- 0.01
GENOME_MB <- 92



# =============================================================================*
# ---- extract sites ----
# =============================================================================*

#' One pass over the 17 per-pool syncs, pasted side by side (every sync has
#' one line per reference base, in the same order; the awk checks contig
#' and position agree). Per pool, five columns: A, T, C, G read counts and
#' SNAPE P(polymorphic) as a class (0: P <= MAX_PP_MONO, 1: between,
#' 2: P >= MIN_PP); -1 in all five where the pool is masked.

out_dir <- tany_dir("myvatn-fst")
sites_file <- file.path(out_dir, "sites.tsv.gz")
log_file <- file.path(out_dir, "sites-log.txt")

if (!file.exists(sites_file)) {
    dir.create(out_dir, showWarnings = FALSE)
    one <- paste0(
        "<(tar -xOf '%1$s' '%2$s_snape/%2$s_snape_part_masked.sync.gz' ",
        "| gzip -dc | awk 'BEGIN{FS=OFS=\"\\t\"} ",
        "{if (NF < 5 || $4 == \".:.:.:.:.:.\") x = \"-1\\t-1\\t-1\\t-1\\t-1\"; ",
        "else {split($4, a, \":\"); split($5, b, \":\"); ",
        "pc = (b[5] >= ", MIN_PP, ") ? 2 : ((b[5] <= ", MAX_PP_MONO,
        ") ? 0 : 1); ",
        "x = a[1] \"\\t\" a[2] \"\\t\" a[3] \"\\t\" a[4] \"\\t\" pc} ",
        "print $1, $2, $3, x}')")
    streams <- sprintf(one, tany_dir("snape", paste0(pools, "_snape.tar")),
                       pools)
    stopifnot(all(file.exists(tany_dir("snape", paste0(pools, "_snape.tar")))))
    main_awk <- paste0(
        "awk -v n=", length(pools), " ",
        "'BEGIN{FS=OFS=\"\\t\"} ",
        "{nl++; keep = 0; ",
        "for (i = 0; i < n; i++) { ",
        "  if ($(8*i+1) != $1 || $(8*i+2) != $2) { ",
        "    print \"misaligned at line \" nl > \"/dev/stderr\"; bad = 1; exit 1 } ",
        "  if ($(8*i+8) == 2) keep = 1 } ",
        "if (keep) { ",
        "  printf \"%s\\t%s\\t%s\", $1, $2, $3; ",
        "  for (i = 0; i < n; i++) for (k = 4; k <= 8; k++) ",
        "    printf \"\\t%s\", $(8*i+k); ",
        "  printf \"\\n\"; nk++ } } ",
        "END{ if (!bad) print \"lines \" nl \"; sites kept \" nk ",
        "> \"/dev/stderr\" }'")
    # stderr of the whole pipeline (awk's line counts, any tar or gzip
    # error) goes to the log:
    cmd <- paste0("{ set -o pipefail; paste ", paste(streams, collapse = " "),
                  " | ", main_awk, " | gzip > '", sites_file, ".tmp'; } 2> '",
                  log_file, "'")
    status <- system2("bash", c("-c", shQuote(cmd)))
    lg <- read_lines(log_file)
    cat(lg, sep = "\n")
    if (status != 0 || !any(grepl("^lines ", lg))) {
        stop("site extraction failed; see ", log_file)
    }
    stopifnot(file.rename(paste0(sites_file, ".tmp"), sites_file))
}



# =============================================================================*
# ---- read sites ----
# =============================================================================*

x <- data.table::fread(cmd = paste0("gzip -dc '", sites_file, "'"),
                       header = FALSE, sep = "\t", showProgress = FALSE)
stopifnot(ncol(x) == 3 + 5 * length(pools))
site_contig <- x[[1]]
site_pos <- x[[2]]
site_ref <- x[[3]]
cnt <- lapply(seq_along(pools), \(i) {
    m <- as.matrix(x[, (3 + 5 * (i - 1) + 1):(3 + 5 * (i - 1) + 4), with = FALSE])
    storage.mode(m) <- "integer"
    m
}) |> set_names(pools)
#' SNAPE class: -1 masked, 0 monomorphic (P <= MAX_PP_MONO), 2 polymorphic
#' (P >= MIN_PP), 1 between.
pp <- lapply(seq_along(pools), \(i) as.integer(x[[3 + 5 * i]])) |>
    set_names(pools)
rm(x); invisible(gc())

#' Reference base as a column index of A, T, C, G (NA otherwise).
ref_col <- match(site_ref, c("A", "T", "C", "G"))



# =============================================================================*
# ---- pairwise F_ST ----
# =============================================================================*

#' Counts of one pool at the given sites, after the monomorphic cleaning.
pool_counts <- function(pool, idx) {
    m <- cnt[[pool]][idx, , drop = FALSE]
    mono <- which(pp[[pool]][idx] == 0L & !is.na(ref_col[idx]))
    if (length(mono) > 0) {
        tot <- rowSums(m[mono, , drop = FALSE])
        m[mono, ] <- 0L
        m[cbind(mono, ref_col[idx][mono])] <- tot
    }
    m
}

pair_fst <- function(p1, p2, min_maf, nh = n_hap[c(p1, p2)]) {
    idx <- which(pp[[p1]] >= 0 & pp[[p2]] >= 0 &
                     pmax(pp[[p1]], pp[[p2]]) == 2L)
    m1 <- pool_counts(p1, idx)
    m2 <- pool_counts(p2, idx)
    tot <- m1 + m2
    a1 <- max.col(tot, ties.method = "first")
    tot2 <- tot
    tot2[cbind(seq_along(a1), a1)] <- -1L
    a2 <- max.col(tot2, ties.method = "first")
    r1 <- m1[cbind(seq_along(a1), a1)]
    r2 <- m2[cbind(seq_along(a1), a1)]
    d1 <- r1 + m1[cbind(seq_along(a2), a2)]
    d2 <- r2 + m2[cbind(seq_along(a2), a2)]
    maf <- 1 - (r1 + r2) / (d1 + d2)
    ok <- d1 > 0 & d2 > 0 & maf >= min_maf
    nuc <- c("A", "T", "C", "G")
    pd <- new("pooldata",
              npools = 2L, nsnp = sum(ok),
              refallele.readcount = cbind(r1[ok], r2[ok]),
              readcoverage = cbind(d1[ok], d2[ok]),
              snp.info = data.frame(Chromosome = site_contig[idx][ok],
                                    Position = site_pos[idx][ok],
                                    RefAllele = nuc[a1[ok]],
                                    AltAllele = nuc[a2[ok]]),
              poolsizes = unname(nh),
              poolnames = c(p1, p2))
    block <- ceiling(sum(ok) / GENOME_MB)
    f <- computeFST(pd, method = "Anova", nsnp.per.bjack.block = block,
                    verbose = FALSE)
    tibble(pool1 = p1, pool2 = p2, n_hap1 = nh[[1]], n_hap2 = nh[[2]],
           min_maf = min_maf,
           n_sites = length(idx), n_snps = sum(ok), snps_per_block = block,
           depth1 = median(d1[ok]), depth2 = median(d2[ok]),
           fst = f$Fst[["Estimate"]],
           fst_bjack_mean = f$Fst[["bjack mean"]],
           fst_se = f$Fst[["bjack s.e."]])
}

#' Sensitivity (added after the first results): MyKS-19-B's F_ST with the
#' other 2019 Mývatn pools is clearly negative when its pool size is 14
#' haplotypes (7 males), i.e., the two pools differ less than 14
#' haplotypes allow. So its pairs are also given with MyKS-19-B treated as
#' 80 haplotypes (40 males, as in the other pools). Neither number is
#' known to be right.
myks <- "MyKS-19-B_S18"
pairs_all <- bind_rows(
    pairs,
    pairs |>
        filter(pool1 == myks | pool2 == myks) |>
        mutate(group = "Mývatn sites, 2019; MyKS-19-B as 40 males"))

res <- pairs_all |>
    crossing(min_maf = c(MIN_MAF, MIN_MAF_SENS)) |>
    pmap(\(group, pool1, pool2, min_maf) {
        nh <- n_hap[c(pool1, pool2)]
        if (grepl("as 40 males", group)) nh[names(nh) == myks] <- 80L
        pair_fst(pool1, pool2, min_maf, nh) |>
            mutate(group = group, .before = 1)
    }) |>
    list_rbind() |>
    mutate(lo95 = fst - 1.96 * fst_se, hi95 = fst + 1.96 * fst_se,
           .after = fst_se) |>
    arrange(match(group, unique(pairs_all$group)), desc(min_maf))

write_csv(res, "_data/myvatn-site-fst.csv")



# =============================================================================*
# ---- null check ----
# =============================================================================*

#' The estimator's expectation for two pools from one population, with
#' pool sizes 14 and 80 haplotypes and depth ~150: simulate haplotype
#' frequencies ~ Binomial(n, p), reads ~ Binomial(depth, frequency).
#' Should be ~0. Two misspecified cases: a 14-haplotype pool given to the
#' estimator as 80 (expected positive), and an 80-haplotype pool given as
#' 14 (expected negative: a pool holding more haplotypes than recorded).
set.seed(1406218317)
null_fst <- function(n_true, n_used, n = 50000L) {
    p <- rbeta(n, 0.5, 0.5)
    hap <- cbind(rbinom(n, n_true[1], p) / n_true[1],
                 rbinom(n, n_true[2], p) / n_true[2])
    d <- matrix(rpois(2 * n, 150) + 10L, n)
    r <- matrix(rbinom(2 * n, d, hap), n)
    ok <- rowSums(r) > 0 & rowSums(d - r) > 0
    pd <- new("pooldata", npools = 2L, nsnp = sum(ok),
              refallele.readcount = r[ok, ], readcoverage = d[ok, ],
              snp.info = data.frame(Chromosome = "c", Position = seq_len(sum(ok)),
                                    RefAllele = "A", AltAllele = "T"),
              poolsizes = n_used, poolnames = c("a", "b"))
    f <- computeFST(pd, nsnp.per.bjack.block = 500L, verbose = FALSE)
    tibble(n_true = paste(n_true, collapse = "/"),
           n_used = paste(n_used, collapse = "/"),
           fst = f$Fst[["Estimate"]], se = f$Fst[["bjack s.e."]])
}
null_res <- bind_rows(null_fst(c(14L, 80L), c(14L, 80L)),
                      null_fst(c(14L, 80L), c(80L, 80L)),
                      null_fst(c(80L, 80L), c(14L, 80L)))



# =============================================================================*
# ---- report ----
# =============================================================================*

#' Printed tables, without trailing whitespace.
print_tbl <- function(d) {
    out <- capture.output(print(as.data.frame(d), right = FALSE,
                                row.names = FALSE))
    cat(sub("[[:space:]]+$", "", out), sep = "\n")
}
op <- options(width = 250)
sink("_data/myvatn-site-fst.txt", split = TRUE)
cat("== Pairwise F_ST (Hivert et al. 2018 pool-seq estimator, poolfstat",
    as.character(packageVersion("poolfstat")), "), from _R/myvatn-site-fst.R\n")
cat("SE: block jackknife, ~1-Mb blocks. n_hap = 2 x males in the pool.\n")
cat(read_lines(log_file), sep = "\n")
for (mm in c(MIN_MAF, MIN_MAF_SENS)) {
    cat(sprintf("\n== Pooled minor-allele read frequency >= %.2f\n", mm))
    res |>
        filter(min_maf == mm) |>
        transmute(group,
                  pair = paste(str_remove(pool1, "_S[0-9]+$"),
                               str_remove(pool2, "_S[0-9]+$"), sep = " vs "),
                  n_hap = paste(n_hap1, n_hap2, sep = "/"),
                  depth = paste(depth1, depth2, sep = "/"),
                  n_snps,
                  fst = sprintf("%.4f", fst),
                  se = sprintf("%.4f", fst_se),
                  ci95 = sprintf("[%.4f, %.4f]", lo95, hi95)) |>
        print_tbl()
}
cat("\n== Null check: simulated pools from one population (true haplotypes",
    "n_true;\n   pool sizes given to the estimator n_used)\n")
null_res |>
    mutate(across(c(fst, se), \(z) sprintf("%.4f", z))) |>
    print_tbl()
sink()
options(op)
