#'
#' Gene-set test of density-dependent sexual selection
#' (`_R/sexsel-design.md`, approved by the owner 2026-12-04, sections 5–6
#' and 8).
#'
#' Per BayPass run (setting `tag` × `covariate` × thinned subsample `sub`,
#' `_data/baypass-qvalues.rds`):
#'   - SNP statistic: −log10 of the empirical p against the POD null
#'     (`p_emp`; sensitivity `p_emp_x2`, `p_emp_none`).
#'   - Gene window: *T. gracilentus* gene ± 2 kb (all transcripts with the
#'     same `geneID` in `~/_data/Tgraci_genes.gff3`).
#'   - Gene score: mean SNP statistic in the window (secondary: maximum,
#'     i.e. −log10 of the minimum p). Genes without SNPs in the run are left
#'     out.
#'   - Set score: mean gene score over the set; enrichment = set score /
#'     background score. Backgrounds: all genes with a fly best hit
#'     (fertility sets) or those tested in the 2009 screen (bristle sets).
#'   - Null: circular permutation. SNPs are ordered along the concatenated
#'     contigs and their statistics rotated by a random offset, with the
#'     gene windows (as SNP index ranges) fixed. Keeps linkage, SNP density,
#'     and SNPs per gene. 10,000 offsets per run, shared by all sets, so the
#'     male − female difference uses the same permutations.
#'     p = (1 + # permuted ≥ observed) / (1 + 10,000).
#'   - Sensitivity: genes whose window comes within 5 kb of one of the 8
#'     regions in `TODO.md` are removed from sets and backgrounds.
#' Checks (primary statistic, `p_emp`, `hm_logN_6`, mp050, sub 1; 1,000
#' offsets): 100 random background sets of the male set's size (null
#' calibration) and spiked SNP statistics in the male set's windows (rough
#' power).
#'
#' Sets: `_data/sexsel-gene-sets.csv` (`_R/sexsel-gene-sets.R`).
#'
#' Output: `_data/sexsel-geneset-test.csv` (all results) and
#' `_data/sexsel-geneset-test.txt` (summary, support rule, checks).
#'

library(tidyverse)

set.seed(1957093)
n_perm <- as.integer(Sys.getenv("SEXSEL_NPERM", "10000"))  # env: quick tests
n_perm_check <- min(1000L, n_perm)
window_bp <- 2000
region_bp <- 5000
contig_levels <- paste0("CONTIG", 1:45)

regions <- tribble(
    ~contig, ~pos,
    "CONTIG27", 48700,
    "CONTIG39", 3623088,
    "CONTIG39", 4267464,
    "CONTIG40", 2486651,
    "CONTIG43", 150268,
    "CONTIG43", 5286358,
    "CONTIG43", 7456086,
    "CONTIG44", 6124708)


# ============================================================================*
# ---- Genes and sets ----
# ============================================================================*

genes <- read_tsv(path.expand("~/_data/Tgraci_genes.gff3"), comment = "#",
                  col_names = c("contig", "src", "type", "start", "end",
                                "score", "strand", "phase", "attr"),
                  col_types = "cccddcccc") |>
    filter(type == "transcript") |>
    mutate(tg_gene = str_match(attr, "geneID=([^;]+)")[,2]) |>
    group_by(tg_gene, contig) |>
    summarize(start = min(start) - window_bp, end = max(end) + window_bp,
              .groups = "drop")
stopifnot(!anyDuplicated(genes$tg_gene))

near_region <- genes |>
    inner_join(regions, by = "contig", relationship = "many-to-many") |>
    filter(start <= pos + region_bp, end >= pos - region_bp) |>
    pull(tg_gene) |>
    unique()

orth <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE)
sets_df <- read_csv("_data/sexsel-gene-sets.csv", show_col_types = FALSE)
set_list <- list(
    male_fertility = unique(sets_df$tg_gene[sets_df$set == "male_fertility"]),
    female_fertility = unique(sets_df$tg_gene[sets_df$set ==
                                                  "female_fertility"]),
    bristle = unique(sets_df$tg_gene[sets_df$set == "bristle"]),
    bristle_all_lines = unique(sets_df$tg_gene[sets_df$set ==
                                                   "bristle_all_lines"]),
    rival = unique(sets_df$tg_gene[sets_df$set == "rival"]),
    rival_any = unique(sets_df$tg_gene[sets_df$set == "rival_any"]))
bg_list <- list(
    male_fertility = orth$tg_gene,
    female_fertility = orth$tg_gene,
    bristle = unique(sets_df$tg_gene[sets_df$set == "bristle_background"]),
    bristle_all_lines = unique(sets_df$tg_gene[sets_df$set ==
                                                   "bristle_background"]),
    rival = orth$tg_gene,
    rival_any = orth$tg_gene)
stopifnot(all(map2_lgl(set_list, bg_list, \(s, b) all(s %in% b))))
genes <- filter(genes, tg_gene %in% orth$tg_gene)


# ============================================================================*
# ---- Permutation machinery ----
# ============================================================================*

# Sparse table on a doubled vector for range maxima.
sparse_max <- function(x) {
    st <- list(x)
    j <- 1L
    while (2^j <= length(x)) {
        prev <- st[[j]]
        h <- 2^(j - 1)
        st[[j + 1]] <- pmax(prev, c(prev[-(1:h)], rep(-Inf, h)))
        j <- j + 1L
    }
    st
}
#' Mean gene score over each index set in `idx` (named list of row indices
#' into `lo`, `hi`), for SNP statistic `x` (in genome order) rotated by each
#' of `offsets` (0 = observed). Returns, for the gene mean and the gene
#' maximum, a matrix offsets × index sets.
set_scores <- function(x, lo, hi, offsets, idx) {
    x2 <- c(x, x)
    cs <- c(0, cumsum(x2))
    st <- sparse_max(x2)
    len <- hi - lo + 1
    k <- floor(log2(len))
    m_mean <- matrix(NA_real_, length(offsets), length(idx),
                     dimnames = list(NULL, names(idx)))
    m_max <- m_mean
    for (j in seq_along(offsets)) {
        l <- lo + offsets[j]
        h <- hi + offsets[j]
        g_mean <- (cs[h + 1] - cs[l]) / len
        g_max <- numeric(length(l))
        for (kk in unique(k)) {
            i <- which(k == kk)
            v <- st[[kk + 1]]
            g_max[i] <- pmax(v[l[i]], v[h[i] - 2^kk + 1])
        }
        m_mean[j, ] <- map_dbl(idx, \(ii) mean(g_mean[ii]))
        m_max[j, ] <- map_dbl(idx, \(ii) mean(g_max[ii]))
    }
    list(mean = m_mean, max = m_max)
}

perm_p <- \(obs, null) (1 + sum(null >= obs)) / (1 + length(null))


# ============================================================================*
# ---- Runs ----
# ============================================================================*

qv <- readRDS("_data/baypass-qvalues.rds") |>
    select(tag, covariate, sub, contig, pos, p_emp, p_emp_x2, p_emp_none) |>
    mutate(contig = factor(contig, levels = contig_levels))
stopifnot(!anyNA(qv$contig))

run_keys <- distinct(qv, tag, covariate, sub) |> arrange(tag, covariate, sub)
pvars <- c("p_emp", "p_emp_x2", "p_emp_none")

# SNP index ranges of each gene window in a run's SNP order.
gene_ranges <- function(snps, gene_tab) {
    gene_tab |>
        mutate(contig = factor(contig, levels = contig_levels)) |>
        group_by(contig) |>
        group_modify(\(g, k) {
            i <- which(snps$contig == k$contig)
            if (length(i) == 0) return(tibble())
            p <- snps$pos[i]
            lo <- findInterval(g$start - 1, p) + 1
            hi <- findInterval(g$end, p)
            tibble(tg_gene = g$tg_gene, lo = i[1] - 1 + lo,
                   hi = i[1] - 1 + hi)
        }) |>
        ungroup() |>
        filter(hi >= lo)
}

run_one <- function(snps, offsets, exclude = character(0)) {
    rng <- gene_ranges(snps, filter(genes, !tg_gene %in% exclude))
    idx <- c(map(set_list, \(g) which(rng$tg_gene %in% g)),
             bg_all = list(which(rng$tg_gene %in% bg_list$male_fertility)),
             bg_screen = list(which(rng$tg_gene %in% bg_list$bristle)))
    bg_of <- c(male_fertility = "bg_all", female_fertility = "bg_all",
               bristle = "bg_screen", bristle_all_lines = "bg_screen",
               rival = "bg_all", rival_any = "bg_all")
    out <- list()
    for (pv in pvars) {
        x <- -log10(snps[[pv]])
        sc <- set_scores(x, rng$lo, rng$hi, offsets, idx)
        for (stat in c("mean", "max")) {
            m <- sc[[stat]]
            enr <- map(names(set_list), \(s) m[, s] / m[, bg_of[[s]]]) |>
                set_names(names(set_list))
            diff_mf <- enr$male_fertility - enr$female_fertility
            res <- map_dfr(names(enr), \(s) {
                tibble(set = s,
                       n_genes = length(idx[[s]]),
                       n_bg = length(idx[[bg_of[[s]]]]),
                       enrichment = enr[[s]][1],
                       null_median = median(enr[[s]][-1]),
                       p_perm = perm_p(enr[[s]][1], enr[[s]][-1]))
            }) |>
                bind_rows(tibble(set = "male_minus_female", n_genes = NA,
                                 n_bg = NA, enrichment = diff_mf[1],
                                 null_median = median(diff_mf[-1]),
                                 p_perm = perm_p(diff_mf[1], diff_mf[-1])))
            out[[length(out) + 1]] <- mutate(res, pvar = pv, stat = stat,
                                             .before = 1)
        }
    }
    bind_rows(out)
}

results <- list()
for (r in seq_len(nrow(run_keys))) {
    k <- run_keys[r, ]
    snps <- qv |>
        filter(tag == k$tag, covariate == k$covariate, sub == k$sub) |>
        arrange(contig, pos)
    offsets <- c(0L, sample.int(nrow(snps) - 1L, n_perm))
    for (excl in c(FALSE, TRUE)) {
        res <- run_one(snps, offsets, if (excl) near_region else character(0))
        results[[length(results) + 1]] <- bind_cols(k, n_snps = nrow(snps),
                                                    exclude_regions = excl,
                                                    res)
    }
    message(sprintf("%s %s %d done", k$tag, k$covariate, k$sub))
}
results <- bind_rows(results)
stopifnot(nrow(results) == nrow(run_keys) * 2 * length(pvars) * 2 *
              (length(set_list) + 1))

write_csv(results, "_data/sexsel-geneset-test.csv")


# ============================================================================*
# ---- Support rule (design section 6) ----
# ============================================================================*

prim <- results |>
    filter(pvar == "p_emp", stat == "mean", !exclude_regions)

by_setting <- prim |>
    group_by(set, covariate, tag) |>
    summarize(enrichment_med = median(enrichment),
              p_med = median(p_perm), p_min = min(p_perm),
              p_max = max(p_perm), .groups = "drop")

enriched <- by_setting |>
    filter(set != "male_minus_female") |>
    mutate(sig = p_med <= 0.05)
mf_pos <- by_setting |>
    filter(set == "male_minus_female") |>
    transmute(covariate, tag, mf_pos = enrichment_med > 0)
support <- enriched |>
    filter(set %in% c("male_fertility", "rival"),
           covariate == "hm_logN_6") |>
    left_join(mf_pos, by = c("covariate", "tag")) |>
    group_by(set) |>
    summarize(n_settings = sum(sig & mf_pos), .groups = "drop")
sig_by_cov <- enriched |>
    group_by(set, covariate) |>
    summarize(n_settings_sig = sum(sig), .groups = "drop") |>
    pivot_wider(names_from = covariate, values_from = n_settings_sig)


# ============================================================================*
# ---- Checks ----
# ============================================================================*

chk_snps <- qv |>
    filter(tag == "mp050", covariate == "hm_logN_6", sub == 1) |>
    arrange(contig, pos)
chk_rng <- gene_ranges(chk_snps, genes)
chk_x <- -log10(chk_snps$p_emp)
chk_off <- c(0L, sample.int(nrow(chk_snps) - 1L, n_perm_check))
bg_idx <- which(chk_rng$tg_gene %in% orth$tg_gene)
male_idx <- which(chk_rng$tg_gene %in% set_list$male_fertility)

# Null calibration: random background sets of the male set's size.
rand_idx <- map(1:100, \(i) sample(bg_idx, length(male_idx))) |>
    set_names(paste0("r", 1:100))
chk_m <- set_scores(chk_x, chk_rng$lo, chk_rng$hi, chk_off,
                    c(rand_idx, bg = list(bg_idx)))$mean
null_p <- map_dbl(names(rand_idx), \(r) {
    e <- chk_m[, r] / chk_m[, "bg"]
    perm_p(e[1], e[-1])
})

# Power: a share f of SNPs in male-set windows get statistics drawn from
# the run's top 1%.
male_snps <- unique(unlist(map2(chk_rng$lo[male_idx], chk_rng$hi[male_idx],
                                seq)))
top1 <- chk_x[chk_x >= quantile(chk_x, 0.99)]
spike <- map_dfr(c(0.01, 0.02, 0.05, 0.10), \(f) {
    map_dfr(1:10, \(i) {
        x <- chk_x
        s <- sample(male_snps, round(f * length(male_snps)))
        x[s] <- sample(top1, length(s), replace = TRUE)
        m <- set_scores(x, chk_rng$lo, chk_rng$hi, chk_off,
                        list(male = male_idx, bg = bg_idx))$mean
        e <- m[, "male"] / m[, "bg"]
        tibble(f = f, rep = i, enrichment = e[1], p = perm_p(e[1], e[-1]))
    })
}) |>
    group_by(f) |>
    summarize(enrichment_med = median(enrichment), p_med = median(p),
              share_p05 = mean(p <= 0.05), .groups = "drop")


# ============================================================================*
# ---- Summary ----
# ============================================================================*

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))
wide <- function(d) {
    d |>
        group_by(set, covariate, tag) |>
        summarize(cell = sprintf("%.3f (%.3g)", median(enrichment),
                                 median(p_perm)), .groups = "drop") |>
        pivot_wider(names_from = tag, values_from = cell) |>
        mutate(covariate = factor(covariate, levels = c("hm_logN_6",
                                                        "logN_lag1",
                                                        "logN"))) |>
        arrange(set, covariate)
}

sink("_data/sexsel-geneset-test.txt")
cat("Gene-set test, density-dependent sexual selection",
    "(_R/sexsel-geneset-test.R; design _R/sexsel-design.md)\n")
cat(sprintf("%d runs (setting x covariate x subsample), %d circular",
            nrow(run_keys), n_perm),
    "permutations each.\n")
cat("Cells: median over the 3 subsamples of enrichment (set / background",
    "mean gene score; male_minus_female: difference) and, in brackets,",
    "of permutation p.\n\n")
cat("== Primary: p_emp, gene score = mean -log10 p, all genes\n")
print(as.data.frame(wide(prim)), row.names = FALSE)
cat("\nPer-subsample permutation p, primary, hm_logN_6:\n")
print(as.data.frame(fmt(prim |>
                            filter(covariate == "hm_logN_6") |>
                            select(set, tag, sub, n_genes, n_bg,
                                   enrichment, p_perm) |>
                            arrange(set, tag, sub))),
      row.names = FALSE)
cat("\nSupport rule (design section 6): male_fertility or rival median p",
    "<= 0.05 for hm_logN_6 in >= 2 of 3 settings, with male - female > 0",
    "in the same settings, and not enriched only with logN:\n")
for (i in seq_len(nrow(support))) {
    cat(sprintf("  %s: settings meeting it: %d of 3 -> %s\n",
                support$set[i], support$n_settings[i],
                if (support$n_settings[i] >= 2) "met" else "not met"))
}
cat("Settings (of 3) with median p <= 0.05, per set and covariate:\n")
print(as.data.frame(sig_by_cov), row.names = FALSE)
for (s in list(c("p_emp", "max", FALSE), c("p_emp_x2", "mean", FALSE),
               c("p_emp_none", "mean", FALSE), c("p_emp", "mean", TRUE))) {
    cat(sprintf("\n== Sensitivity: %s, gene score = %s, %s\n", s[1],
                if (s[2] == "mean") "mean -log10 p" else "max -log10 p",
                if (as.logical(s[3])) "genes near the 8 regions removed"
                else "all genes"))
    print(as.data.frame(wide(filter(results, pvar == s[1], stat == s[2],
                                    exclude_regions == as.logical(s[3])))),
          row.names = FALSE)
}
cat("\n== Checks (p_emp, mean, hm_logN_6, mp050, sub 1;", n_perm_check,
    "permutations)\n")
cat("Null: 100 random background sets of the male set's size:\n")
cat(sprintf("  share p <= 0.05: %.2f; share p <= 0.10: %.2f;",
            mean(null_p <= 0.05), mean(null_p <= 0.10)),
    sprintf("KS test vs. uniform p = %.3g\n",
            suppressWarnings(ks.test(null_p, "punif")$p.value)))
cat("Power: share f of SNPs in male-set windows replaced by draws from the",
    "run's top 1% (10 replicates each):\n")
print(as.data.frame(fmt(spike)), row.names = FALSE)
sink()
