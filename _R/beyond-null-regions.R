#'
#' Exploratory screen of every region with SNPs beyond the POD null in
#' mp050 or mp075 (owner, 2026-11-30). None of these SNPs passes the
#' candidate rule (q <= 0.10; `_data/baypass-check-candidates.txt`), and
#' the regions were chosen after seeing the results, so nothing here is
#' evidence of association. The aim, as for CONTIG18 (`_R/contig18-*.R`), is
#' to see which signals look like artifacts and which might be worth a
#' closer look.
#'
#' Regions: SNPs beyond the null (`beyond_null_unstrat` in
#' `_data/baypass-qvalues.rds`: unstratified, shifted by Δ for P(δ)) in mp050 or
#' mp075, any covariate, merged when within 1 kb on the same contig.
#'
#' Per region:
#'   1. BayPass: which setting x covariate pairs put SNPs beyond the null;
#'      SNPs tested in each setting (mp100 too); smallest p and q, largest
#'      median BF, runs at the ceiling; and the smallest p and q under the
#'      depth-stratified null (`min_p_strat`, `min_q_strat`).
#'   2. Read counts (mp050 BayPass inputs, 17 SN pools): depth relative to
#'      each pool's median depth over its SNPs (collapsed paralogs show
#'      high depth), pools with no reads, and whether frequency tracks depth
#'      across pools (reads carrying one allele mapping poorly, as at
#'      CONTIG18, make frequency fall as depth falls).
#'   3. Haplotype: correlation among the region's SNPs' frequencies.
#'   4. Association: mean frequency over the region's SNPs (oriented to the
#'      first SNP) vs. each covariate: Pearson r, its range leaving out each
#'      pool, r with time, and r within each era (before / after 2003;
#'      hm_logN_6 is high before the 2003-2005 crash and low after). The
#'      sign of r depends only on which allele is the reference, so it
#'      carries no meaning, and these regions were picked for strong
#'      association, so large |r| is expected; what matters is whether r
#'      survives leaving out pools and holds within eras.
#'   5. SNP density: SNPs tested in mp050 in the region's 1-kb window, as a
#'      percentile of all 1-kb windows with SNPs (dense SNPs in a short
#'      stretch can mean collapsed paralogs).
#'   6. Genes: annotated transcripts overlapping the region, or the nearest
#'      within 10 kb, with descriptions (`~/_data/Tgraci_genes.gff3`,
#'      `~/_data/midgenomes/go-terms/`). The annotation has transcripts
#'      only, so exon vs. intron isn't known.
#'   7. Diversity: π and Tajima's D of the region's 10-kb npstat window, as
#'      percentiles of each pool's genome-wide windows (>= 5,000 unmasked
#'      sites), median over the 17 SN pools and over the 18 spatial pools
#'      of 2019.
#' Flags (thresholds set before running, 2026-11-30): depth (median
#' relative depth > 1.5 or < 0.67), depth_freq (|r| of frequency with
#' relative depth > 0.5), sparse (>= 3 pools without reads at any SNP),
#' one_pool (leaving out one pool changes r by > 0.2 or flips its sign),
#' dense (1-kb window above the 99th percentile of SNP density), era (r
#' within both eras < 0.3 in absolute value while |r| overall > 0.5).
#'
#' Writes `_data/beyond-null-regions.txt`, `_data/beyond-null-regions.csv`
#' (one row per region), and `_plots/beyond-null-regions.pdf` (frequency vs.
#' covariate and vs. time per region).
#'

library(tidyverse)

source("_R/data-dir.R")

out_file <- "_data/beyond-null-regions.txt"
sink(out_file, split = TRUE)

pools <- read_lines("_bash/samples/time-pools.txt")
covariates <- c("hm_logN_6", "logN", "logN_lag1")
merge_bp <- 1000
gene_flank <- 10000



# =============================================================================*
# ---- regions ----
# =============================================================================*


q_df <- read_rds("_data/baypass-qvalues.rds")

#' Regions as chosen 2026-11-30, before the depth-stratified null: beyond
#' the unstratified null shifted by Δ (`beyond_null_unstrat`); the
#' stratified null's `beyond_null` compares SNPs with fewer POD SNPs, so it
#' would pick a different set.
q_df <- q_df |>
    rename(p_strat = p_emp, q_strat = q, beyond_strat = beyond_null) |>
    mutate(beyond_null = beyond_null_unstrat, p_emp = p_emp_unstrat,
           q = q_unstrat)
beyond <- q_df |>
    filter(tag %in% c("mp050", "mp075"), beyond_null) |>
    select(tag, covariate, contig, pos)
snp_reg <- beyond |>
    distinct(contig, pos) |>
    arrange(contig, pos) |>
    group_by(contig) |>
    mutate(region_i = cumsum(c(TRUE, diff(pos) > merge_bp))) |>
    ungroup() |>
    mutate(region = paste0(contig, ":", region_i))
regions <- snp_reg |>
    group_by(region, contig) |>
    summarize(from = min(pos), to = max(pos), .groups = "drop") |>
    mutate(region = sprintf("%s:%s-%s", contig, from, to)) |>
    arrange(factor(contig, levels = paste0("CONTIG", 1:45)), from)
snp_reg <- snp_reg |>
    select(-region) |>
    left_join(regions |> select(region, contig, from, to), by = "contig",
              relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    select(contig, pos, region)
beyond <- beyond |> left_join(snp_reg, by = c("contig", "pos"))

cat("== Regions:", nrow(regions), "from", n_distinct(paste(beyond$contig, beyond$pos)),
    "SNPs beyond the null in mp050 or mp075 (merged within", merge_bp, "bp)\n\n")



# =============================================================================*
# ---- 1. BayPass ----
# =============================================================================*


in_region <- function(df) {
    df |>
        inner_join(regions |> select(region, contig, from, to), by = "contig",
                   relationship = "many-to-many") |>
        filter(pos >= from, pos <= to)
}
reg_q <- q_df |>
    select(tag, covariate, sub, contig, pos, bf_db, z, n_runs_ceiling, p_emp,
           q, beyond_null, p_strat, q_strat, beyond_strat) |>
    in_region()

flagged_by <- beyond |>
    group_by(region) |>
    summarize(beyond_in = paste(sort(unique(paste(tag, covariate))), collapse = "; "),
              covs = list(unique(covariate)), .groups = "drop")

cat("== 1. BayPass statistics of the regions' SNPs, by setting and covariate\n")
bp_tab <- reg_q |>
    group_by(region, tag, covariate) |>
    summarize(snps = n(), beyond = sum(beyond_null),
              min_p = min(p_emp), min_q = min(q), max_bf = max(bf_db),
              max_runs_ceiling = max(n_runs_ceiling), .groups = "drop")
for (r in regions$region) {
    cat("\n", r, " (beyond the null in: ",
        flagged_by$beyond_in[flagged_by$region == r], ")\n", sep = "")
    bp_tab |>
        filter(region == r) |>
        select(-region) |>
        mutate(min_p = signif(min_p, 2), min_q = signif(min_q, 3),
               max_bf = round(max_bf, 1)) |>
        as.data.frame() |>
        print()
}



# =============================================================================*
# ---- 2-5. read counts, haplotype, association, SNP density ----
# =============================================================================*


#' Counts at every mp050 SNP in the regions, and each pool's median depth
#' over all its mp050 SNPs (subsamples 1-3).
tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp050_3.tar.gz"), exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp050")
all_pos <- list()
cnt <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    g <- data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                           header = FALSE) |>
        as.matrix()
    stopifnot(ncol(g) == 2 * length(pools))
    ref <- g[, seq(1, ncol(g), 2)]
    dep <- ref + g[, seq(2, ncol(g), 2)]
    dep_na <- dep
    dep_na[dep_na == 0] <- NA
    med <- apply(dep_na, 2, median, na.rm = TRUE)
    #' Genome-wide baseline: per SNP, median depth relative to the pool
    #' median (pools with reads) and pools without reads.
    rd <- sweep(dep_na, 2, med, "/")
    all_pos[[k]] <<- det |>
        select(contig, pos) |>
        mutate(rel_depth = apply(rd, 1, median, na.rm = TRUE),
               missing = rowSums(dep == 0))
    hit <- det |>
        mutate(i = row_number()) |>
        in_region()
    list(med = med,
         loc = tibble(region = rep(hit$region, each = length(pools)),
                      contig = rep(hit$contig, each = length(pools)),
                      pos = rep(hit$pos, each = length(pools)),
                      pool = rep(pools, nrow(hit)),
                      ref = as.vector(t(ref[hit$i, , drop = FALSE])),
                      depth = as.vector(t(dep[hit$i, , drop = FALSE]))))
})
unlink(tmp, recursive = TRUE)
pool_med <- colMeans(do.call(rbind, map(cnt, "med")))
cov_df <- read_csv("_data/baypass-covariates.csv", col_types = cols()) |>
    mutate(time = year + (gen == "b") / 2) |>
    select(pool, time, all_of(covariates))
stopifnot(setequal(cov_df$pool, pools))
loc <- map(cnt, "loc") |>
    list_rbind() |>
    mutate(freq = ifelse(depth > 0, ref / depth, NA_real_),
           rel_depth = depth / pool_med[match(pool, pools)]) |>
    left_join(cov_df, by = "pool")

#' Orient each SNP so its frequencies correlate positively with those of
#' the region's first SNP, then average over the region's SNPs.
loc <- loc |>
    group_by(region) |>
    group_modify(\(x, key) {
        f1 <- x |> filter(pos == min(pos)) |> select(pool, f1 = freq)
        x |>
            left_join(f1, by = "pool") |>
            group_by(pos) |>
            mutate(flip = isTRUE(cor(freq, f1, use = "complete.obs") < 0),
                   freq_o = ifelse(flip, 1 - freq, freq)) |>
            ungroup() |>
            select(-f1)
    }) |>
    ungroup()
hap <- loc |>
    group_by(region, pool, time, across(all_of(covariates))) |>
    summarize(freq = mean(freq_o, na.rm = TRUE), rel_depth = median(rel_depth),
              .groups = "drop") |>
    mutate(freq = ifelse(is.nan(freq), NA_real_, freq))

safe_cor <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (sum(ok) < 4 || sd(a[ok]) == 0 || sd(b[ok]) == 0) return(NA_real_)
    cor(a[ok], b[ok])
}

#' SNP density: mp050 SNPs per 1-kb window.
dens <- list_rbind(all_pos) |>
    mutate(kb = floor(pos / 1000)) |>
    count(contig, kb)
dens_q99 <- quantile(dens$n, 0.99)
base <- list_rbind(all_pos)
cat("\n== Baseline over all", nrow(base), "mp050 SNPs: median relative depth",
    "quantiles (5, 25, 50, 75, 95%):",
    round(quantile(base$rel_depth, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE), 2),
    "\n   share with median relative depth < 0.67:",
    round(mean(base$rel_depth < 0.67, na.rm = TRUE), 3),
    "; < 0.3:", round(mean(base$rel_depth < 0.3, na.rm = TRUE), 3),
    "; share with >= 3 pools without reads:", round(mean(base$missing >= 3), 3),
    "\n")

reg_stats <- regions |>
    left_join(flagged_by |> select(region, beyond_in, covs), by = "region") |>
    mutate(stats = pmap(list(region, contig, from, covs), \(r, ctg, lo, cv) {
        l <- loc |> filter(region == r)
        h <- hap |> filter(region == r)
        if (nrow(l) == 0) return(tibble(mp050_snps = 0L))
        #' The covariate it was flagged for (the first, if several).
        cv1 <- intersect(covariates, cv)[[1]]
        r_cv <- map_dbl(covariates, \(k) safe_cor(h$freq, h[[k]]))
        names(r_cv) <- paste0("r_", covariates)
        r_loo <- map_dbl(pools, \(p) {
            x <- h |> filter(pool != p)
            safe_cor(x$freq, x[[cv1]])
        })
        r1 <- r_cv[[paste0("r_", cv1)]]
        pre <- h |> filter(time < 2003)
        post <- h |> filter(time > 2003)
        snp_cor <- l |>
            select(pool, pos, freq) |>
            pivot_wider(names_from = pos, values_from = freq) |>
            select(-pool) |>
            as.matrix()
        hap_cor <- if (ncol(snp_cor) > 1) {
            m <- suppressWarnings(cor(snp_cor, use = "pairwise.complete.obs"))
            median(abs(m[upper.tri(m)]), na.rm = TRUE)
        } else NA_real_
        miss <- l |>
            group_by(pool) |>
            summarize(m = any(depth == 0), .groups = "drop")
        dw <- dens |> filter(contig == ctg, kb == floor(lo / 1000))
        as_tibble(as.list(r_cv)) |>
            mutate(mp050_snps = n_distinct(l$pos),
                   flag_cov = cv1,
                   rel_depth = median(l$rel_depth[l$depth > 0]),
                   rel_depth_pct = 100 * mean(base$rel_depth <=
                                                  median(l$rel_depth[l$depth > 0]),
                                              na.rm = TRUE),
                   pools_missing = sum(miss$m),
                   r_freq_depth = safe_cor(h$freq, h$rel_depth),
                   hap_cor = hap_cor,
                   r_flag = r1,
                   r_loo_min = min(r_loo, na.rm = TRUE),
                   r_loo_max = max(r_loo, na.rm = TRUE),
                   r_time = safe_cor(h$freq, h$time),
                   r_pre2003 = safe_cor(pre$freq, pre[[cv1]]),
                   r_post2003 = safe_cor(post$freq, post[[cv1]]),
                   mean_freq = mean(h$freq, na.rm = TRUE),
                   snps_1kb = if (nrow(dw) == 0) 0L else dw$n,
                   .before = 1)
    })) |>
    select(-covs) |>
    unnest(stats)



# =============================================================================*
# ---- 6. genes ----
# =============================================================================*


gff <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#",
                col_names = c("contig", "source", "type", "start", "end",
                              "score", "strand", "phase", "attributes"),
                col_types = "ccciicccc") |>
    filter(type == "transcript") |>
    mutate(transcript = str_match(attributes, "ID=([^;]+)")[, 2])
desc <- read_lines("~/_data/midgenomes/go-terms/Tgraci_go-terms.tsv")[-1] |>
    str_split("\t") |>
    map(\(x) tibble(transcript = x[[1]],
                    desc = paste(str_remove(x[startsWith(x, "description:")],
                                            "^description:"), collapse = "; "))) |>
    list_rbind()
gene_hits <- regions |>
    select(region, contig, from, to) |>
    mutate(g = pmap(list(contig, from, to), \(ctg, lo, hi) {
        x <- gff |>
            filter(contig == ctg, end >= lo - gene_flank, start <= hi + gene_flank) |>
            mutate(dist = pmax(0, start - hi, lo - end))
        if (nrow(x) == 0) return(tibble(transcript = NA_character_, dist = NA_real_))
        x |>
            filter(dist == min(dist)) |>
            select(transcript, start, end, strand, dist)
    })) |>
    unnest(g) |>
    left_join(desc, by = "transcript")
genes_short <- gene_hits |>
    group_by(region) |>
    summarize(gene = paste(unique(na.omit(transcript)), collapse = ", "),
              gene_dist = min(dist),
              gene_desc = paste(unique(str_trunc(na.omit(desc[desc != ""]), 60)),
                                collapse = " | "),
              .groups = "drop") |>
    mutate(gene_desc = ifelse(gene_desc == "", NA_character_, gene_desc))



# =============================================================================*
# ---- 7. diversity ----
# =============================================================================*


np_pct <- function(set) {
    ps <- read_lines(sprintf("_bash/samples/%s-pools.txt", set))
    map(ps, \(p) {
        data.table::fread(cmd = paste0("gzip -dc '",
                                       tany_dir("npstat", paste0(p, "_npstat_10kb.stat.gz")),
                                       "'"),
                          select = c("sequence", "window", "length", "Pi",
                                     "Tajima_D")) |>
            as_tibble() |>
            filter(length >= 5000) |>
            mutate(pool = p,
                   pi_pct = 100 * rank(Pi) / n(),
                   d_pct = 100 * rank(Tajima_D, na.last = "keep") /
                       sum(!is.na(Tajima_D)))
    }) |>
        list_rbind() |>
        inner_join(regions |>
                       transmute(region, sequence = contig,
                                 window = from %/% 10000 + 1),
                   by = c("sequence", "window"),
                   relationship = "many-to-many") |>
        group_by(region) |>
        summarize(pi_pct = median(pi_pct), d_pct = median(d_pct, na.rm = TRUE),
                  .groups = "drop") |>
        rename_with(\(x) paste0(x, "_", set), -region)
}
div <- np_pct("time") |>
    full_join(np_pct("space"), by = "region")



# =============================================================================*
# ---- summary ----
# =============================================================================*


summ <- reg_stats |>
    left_join(reg_q |>
                  group_by(region) |>
                  summarize(min_q = min(q[tag %in% c("mp050", "mp075")]),
                            #' Under the depth-stratified null (primary
                            #' since 2026-11-30), mp050 and mp075:
                            min_p_strat = min(p_strat[tag %in% c("mp050", "mp075")]),
                            min_q_strat = min(q_strat[tag %in% c("mp050", "mp075")]),
                            beyond_strat = any(beyond_strat & tag %in% c("mp050", "mp075")),
                            tested_mp100 = any(tag == "mp100"),
                            beyond_mp100 = any(beyond_null & tag == "mp100"),
                            .groups = "drop"),
              by = "region") |>
    left_join(genes_short, by = "region") |>
    left_join(div, by = "region") |>
    mutate(f_depth = rel_depth > 1.5 | rel_depth < 0.67,
           f_depth_freq = abs(r_freq_depth) > 0.5,
           f_sparse = pools_missing >= 3,
           f_one_pool = sign(r_loo_min) != sign(r_loo_max) |
               pmax(abs(r_loo_max - r_flag), abs(r_flag - r_loo_min)) > 0.2,
           f_dense = snps_1kb > dens_q99,
           f_era = abs(r_flag) > 0.5 & abs(r_pre2003) < 0.3 & abs(r_post2003) < 0.3,
           across(starts_with("f_"), \(x) replace_na(x, FALSE)),
           n_flags = f_depth + f_depth_freq + f_sparse + f_one_pool + f_dense + f_era,
           flags = pmap_chr(across(starts_with("f_")), \(...) {
               x <- c(...)
               paste(str_remove(names(x)[x], "^f_"), collapse = ",")
           }))

write_csv(summ |>
              mutate(across(c(from, to), as.integer),
                     across(where(is.double), \(x) signif(x, 4))),
          "_data/beyond-null-regions.csv")

cat("\n\n== 2-7. Summary per region (genome order)\n")
cat("rel_depth: median depth / pool median (rd_pct: its percentile among",
    "all mp050 SNPs); r_freq_depth: frequency vs.",
    "relative depth across pools; hap_cor: median |r| among the region's",
    "SNPs; r_flag: r with the covariate it was flagged for (flag_cov),",
    "with its leave-one-pool-out range; pi/d_pct: percentiles of the",
    "region's 10-kb window (median over pools)\n\n")
summ |>
    transmute(region, beyond_in, mp050_snps, flag_cov,
              r_flag = round(r_flag, 2),
              loo = sprintf("%.2f..%.2f", r_loo_min, r_loo_max),
              r_pre = round(r_pre2003, 2), r_post = round(r_post2003, 2),
              r_time = round(r_time, 2),
              rel_depth = round(rel_depth, 2), rd_pct = round(rel_depth_pct),
              r_fd = round(r_freq_depth, 2),
              miss = pools_missing, hap = round(hap_cor, 2),
              snps_1kb, mean_f = round(mean_freq, 2)) |>
    as.data.frame() |>
    print()
cat("\nGenes and diversity:\n")
summ |>
    transmute(region, min_q = signif(min_q, 3),
              min_p_strat = signif(min_p_strat, 2), min_q_strat = signif(min_q_strat, 3),
              beyond_strat, mp100 = ifelse(tested_mp100,
                                                              ifelse(beyond_mp100, "beyond", "tested"),
                                                              "not tested"),
              gene, gene_dist, pi_time = round(pi_pct_time), d_time = round(d_pct_time),
              pi_space = round(pi_pct_space), d_space = round(d_pct_space)) |>
    as.data.frame() |>
    print()
cat("\nGene descriptions:\n")
summ |>
    filter(!is.na(gene_desc)) |>
    transmute(region, gene_desc = str_trunc(gene_desc, 110)) |>
    as.data.frame() |>
    print()
cat("\nCorrelation of region frequency with each covariate:\n")
summ |>
    select(region, starts_with("r_"), -r_flag, -r_loo_min, -r_loo_max,
           -r_freq_depth, -r_time, -r_pre2003, -r_post2003) |>
    mutate(across(where(is.double), \(x) round(x, 2))) |>
    as.data.frame() |>
    print()
cat("\nFlags (thresholds in the script header):\n")
summ |>
    select(region, n_flags, flags) |>
    as.data.frame() |>
    print()
cat("\nRegions by number of flags:\n")
print(table(summ$n_flags))
cat("1-kb SNP density 99th percentile (mp050):", dens_q99, "\n")



# =============================================================================*
# ---- plot ----
# =============================================================================*


plot_df <- hap |>
    left_join(summ |> select(region, flag_cov, n_flags, flags), by = "region") |>
    mutate(x_cov = pmap_dbl(list(flag_cov, hm_logN_6, logN, logN_lag1),
                            \(k, a, b, c) c(hm_logN_6 = a, logN = b, logN_lag1 = c)[[k]]),
           lab = sprintf("%s\n%s; flags: %s", region, flag_cov,
                         ifelse(flags == "", "none", flags)),
           lab = factor(lab, levels = unique(lab[order(match(region, regions$region))])))
dir.create("_plots", showWarnings = FALSE)
pdf("_plots/beyond-null-regions.pdf", width = 11, height = 8.5)
print(plot_df |>
          ggplot(aes(x_cov, freq)) +
          geom_point(aes(color = time > 2003), size = 1.2) +
          geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                      color = "gray40", linewidth = 0.4) +
          facet_wrap(~ lab, scales = "free", ncol = 6) +
          scale_color_manual(values = c("dodgerblue3", "firebrick3"),
                             labels = c("before 2003", "after 2003"),
                             name = NULL) +
          labs(x = "Covariate the region was flagged for",
               y = "Mean frequency (oriented)") +
          theme_classic(base_size = 7) +
          theme(legend.position = "top"))
print(plot_df |>
          ggplot(aes(time, freq)) +
          geom_line(color = "gray60") +
          geom_point(aes(color = x_cov), size = 1.2) +
          facet_wrap(~ lab, scales = "free_y", ncol = 6) +
          scale_color_viridis_c(name = "Flagged covariate") +
          labs(x = "Year", y = "Mean frequency (oriented)") +
          theme_classic(base_size = 7))
print(loc |>
          ggplot(aes(rel_depth, freq_o)) +
          geom_point(size = 0.6, alpha = 0.5) +
          facet_wrap(~ region, scales = "free", ncol = 6) +
          labs(x = "Depth / pool median depth", y = "Frequency (oriented)") +
          theme_classic(base_size = 7))
invisible(dev.off())

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
