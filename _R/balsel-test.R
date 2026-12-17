#'
#' Balancing-selection test (`_R/balsel-design.md`, approved by the owner
#' 2026-12-17): are the top SNPs for larval abundance (`logN_larval1`)
#' in 1-kb windows of higher diversity (θ_π) than SNPs matched on allele
#' frequency, relative depth, and pools with data? Step 2 of 2; step 1,
#' `_R/balsel-diversity.R`, computes the windows.
#'
#' Per analysis (covariate × setting × diversity pool set × top-SNP count
#' × artifact exclusion):
#'   1. SNPs with median relative depth >= 0.5; ranked by median BF (ties
#'      by z); top N (1,000; 5,000 as sensitivity).
#'   2. Lead SNPs: top SNPs in rank order, each kept only if no kept SNP
#'      is within 1 kb. Leads without a diversity estimate in the pool set
#'      are dropped (counted).
#'   3. Control candidates: SNPs more than 1 kb from every top SNP, with a
#'      diversity estimate. Strata: minor-allele frequency of the mean
#'      allele frequency (0.05-wide bins), relative depth (deciles over all
#'      depth-filtered SNPs of the setting), pools with data (all or all
#'      but one vs. fewer).
#'   4. 1,000 draws: one control per lead from its stratum (leads in
#'      strata without candidates dropped, counted). Primary statistic:
#'      median θ_π of leads minus the median over draws of the controls'
#'      median θ_π; one-sided p = (1 + # draws with control median >=
#'      lead median) / (1 + 1,000).
#'   Secondary, same draws: θ_π / θ_W - 1 at 1 kb, and npstat 10-kb
#'   percentiles of π and Tajima's D (median over pools of each pool's
#'   genome-wide percentile, windows with >= 5,000 unmasked sites).
#'
#' Primary: `logN` (= logN_larval1), mp075, spatial pools, N = 1,000, no
#' exclusion. Support (design section 4): primary p <= 0.05, and the
#' difference > 0 with the SN pools, with N = 5,000, and with the
#' artifact exclusion (leads and controls with relative depth > 1.5, and
#' the CONTIG18 locus and CONTIG45 tandem repeat, as given below).
#'
#' Inputs: `_data/balsel-diversity.rds`, `_data/baypass-bf.rds`,
#' `_data/baypass-bf-env.rds`, `_data/baypass-snp-depth.rds`,
#' `tany_dir("baypass-inputs")` (allele frequencies; cached in
#' `_data/balsel-snp-freq.rds`), `tany_dir("npstat")`.
#' Writes `_data/balsel-test.csv` and `_data/balsel-test.txt`.
#'

library(tidyverse)
source("_R/data-dir.R")
options(width = 140)
set.seed(20261217)

n_draws <- 1000
min_rel_depth <- 0.5
top_ns <- c(1000L, 5000L)
lead_gap <- 1000L
#' Known artifact regions (`TODO.md`): the CONTIG18 haplotype (mapping
#' undercounts it) and the CONTIG45 tandem repeat (no unique anchors;
#' SNPs and indels there in 2026-11 and 2026-12 results), each +/- 1 kb.
artifact_regions <- tribble(
    ~contig,    ~from,   ~to,
    "CONTIG18", 372124,  374206,
    "CONTIG45", 3162058, 3165371)
max_rel_depth <- 1.5
out_csv <- "_data/balsel-test.csv"
out_txt <- "_data/balsel-test.txt"

specs <- tribble(
    ~covariate,  ~tag,    ~role,
    "logN",      "mp075", "primary",
    "logN_lag1", "mp075", "comparison",
    "cohort",    "mp075", "comparison",
    "logN",      "mp050", "sensitivity",
    "logN",      "mp100", "sensitivity",
    "logN_lag1", "mp050", "sensitivity",
    "logN_lag1", "mp100", "sensitivity")
cov_report <- c(logN = "logN_larval1", logN_lag1 = "logN_adult1",
                cohort = "cohort")



# =============================================================================*
# ---- inputs ----
# =============================================================================*

#' Mean reference-allele frequency over pools with data, per SNP and
#' setting, from the BayPass inputs (cached).
freq_file <- "_data/balsel-snp-freq.rds"
if (file.exists(freq_file)) {
    freq <- read_rds(freq_file)
} else {
    freq <- map(c("mp050", "mp075", "mp100"), \(tag) {
        td <- tempfile()
        untar(tany_dir("baypass-inputs",
                       sprintf("baypass-inputs_%s_3.tar.gz", tag)),
              exdir = td)
        d <- file.path(td, paste0("baypass-inputs_", tag))
        out <- map(1:3, \(k) {
            det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                              col_names = c("contig", "pos", "ref", "alt"),
                              col_types = "cdcc")
            g <- as.matrix(data.table::fread(
                file.path(d, paste0("tany.genobaypass.sub", k)),
                header = FALSE))
            ref <- g[, seq(1, ncol(g), 2)]
            dep <- ref + g[, seq(2, ncol(g), 2)]
            f <- ref / dep
            f[dep == 0] <- NA
            tibble(tag = tag, sub = k, contig = det$contig,
                   pos = as.integer(det$pos),
                   mean_freq = rowMeans(f, na.rm = TRUE))
        }) |>
            list_rbind()
        unlink(td, recursive = TRUE)
        out
    }) |>
        list_rbind()
    write_rds(freq, freq_file, compress = "gz")
}

depth <- read_rds("_data/baypass-snp-depth.rds") |>
    mutate(pos = as.integer(pos))
n_pools <- 17L
bf <- bind_rows(read_rds("_data/baypass-bf.rds"),
                read_rds("_data/baypass-bf-env.rds")) |>
    filter(covariate %in% specs$covariate) |>
    mutate(contig = as.character(contig), pos = as.integer(pos)) |>
    select(tag, covariate, sub, contig, pos, bf_db, z)

div <- read_rds("_data/balsel-diversity.rds") |>
    mutate(pos = as.integer(pos))

#' npstat 10-kb percentiles per window, median over pools (secondary).
np_pct <- map(c(time = "time", space = "space"), \(set) {
    pools <- read_lines(sprintf("_bash/samples/%s-pools.txt", set))
    map(pools, \(p) {
        data.table::fread(cmd = paste0("gzip -dc '",
                                       tany_dir("npstat", paste0(p, "_npstat_10kb.stat.gz")),
                                       "'"),
                          select = c("sequence", "window", "length", "Pi",
                                     "Tajima_D")) |>
            as_tibble() |>
            filter(length >= 5000) |>
            mutate(pi_pct = 100 * rank(Pi) / n(),
                   d_pct = 100 * rank(Tajima_D, na.last = "keep") /
                       sum(!is.na(Tajima_D)))
    }) |>
        list_rbind() |>
        group_by(contig = sequence, window) |>
        summarize(np_pi = median(pi_pct), np_d = median(d_pct, na.rm = TRUE),
                  .groups = "drop") |>
        mutate(set = set)
}) |>
    list_rbind()



# =============================================================================*
# ---- one analysis ----
# =============================================================================*

#' SNPs within `gap` bp of any of `ref` (same contig).
near_any <- function(contig, pos, ref, gap) {
    out <- logical(length(pos))
    for (ctg in unique(ref$contig)) {
        r <- sort(ref$pos[ref$contig == ctg])
        i <- which(contig == ctg)
        if (length(i) == 0) next
        j <- findInterval(pos[i], r)
        lo <- ifelse(j >= 1, pos[i] - r[pmax(j, 1)], Inf)
        hi <- ifelse(j < length(r), r[pmin(j + 1, length(r))] - pos[i], Inf)
        out[i] <- pmin(lo, hi) <= gap
    }
    out
}

thin_leads <- function(top) {
    keep <- logical(nrow(top))
    kept <- list()
    for (i in seq_len(nrow(top))) {
        k <- kept[[top$contig[i]]]
        if (is.null(k) || all(abs(k - top$pos[i]) > lead_gap)) {
            keep[i] <- TRUE
            kept[[top$contig[i]]] <- c(k, top$pos[i])
        }
    }
    top[keep, ]
}

in_artifact <- function(contig, pos) {
    out <- logical(length(pos))
    for (r in seq_len(nrow(artifact_regions))) {
        out <- out | (contig == artifact_regions$contig[r] &
                          pos >= artifact_regions$from[r] &
                          pos <= artifact_regions$to[r])
    }
    out
}

snp_tables <- map(seq_len(nrow(specs)), \(i) {
    s <- specs[i, ]
    d <- bf |>
        filter(tag == s$tag, covariate == s$covariate) |>
        left_join(filter(depth, tag == s$tag) |> select(-tag),
                  by = c("sub", "contig", "pos")) |>
        left_join(filter(freq, tag == s$tag) |> select(-tag),
                  by = c("sub", "contig", "pos"))
    stopifnot(!anyNA(d$rel_depth), !anyNA(d$mean_freq))
    d |>
        filter(rel_depth >= min_rel_depth) |>
        mutate(maf = pmin(mean_freq, 1 - mean_freq),
               maf_bin = cut(maf, seq(0, 0.5, 0.05), include.lowest = TRUE),
               depth_bin = ntile(rel_depth, 10),
               data_bin = if_else(n_pools - missing >= n_pools - 1L,
                                  "all or all but one", "fewer"),
               stratum = paste(maf_bin, depth_bin, data_bin),
               window = pos %/% 10000L + 1L) |>
        arrange(desc(bf_db), desc(z))
})

run_one <- function(d, set, top_n, exclude) {
    top <- d[seq_len(top_n), ]
    leads <- thin_leads(top)
    dv <- div |> filter(set == !!set) |> select(contig, pos, theta_pi, tdr)
    npv <- np_pct |> filter(set == !!set) |> select(-set)
    add <- \(x) x |>
        left_join(dv, by = c("contig", "pos")) |>
        left_join(npv, by = c("contig", "window"))
    leads <- add(leads)
    n_leads_all <- nrow(leads)
    leads <- filter(leads, !is.na(theta_pi))
    cand <- d[-seq_len(top_n), ] |>
        filter(!near_any(contig, pos, top, lead_gap)) |>
        add() |>
        filter(!is.na(theta_pi))
    if (exclude) {
        leads <- filter(leads, rel_depth <= max_rel_depth,
                        !in_artifact(contig, pos))
        cand <- filter(cand, rel_depth <= max_rel_depth,
                       !in_artifact(contig, pos))
    }
    by_stratum <- split(seq_len(nrow(cand)), cand$stratum)
    leads <- filter(leads, stratum %in% names(by_stratum))
    idx <- by_stratum[leads$stratum]
    draws <- replicate(n_draws, vapply(idx, \(v) v[sample.int(length(v), 1)],
                                       integer(1)))
    med_of <- \(v) apply(draws, 2, \(j) median(cand[[v]][j], na.rm = TRUE))
    stat <- \(v) {
        null <- med_of(v)
        obs <- median(leads[[v]], na.rm = TRUE)
        c(lead = obs, control = median(null), diff = obs - median(null),
          p = (1 + sum(null >= obs)) / (1 + n_draws))
    }
    out <- map(c(theta_pi = "theta_pi", tdr = "tdr", np_pi = "np_pi",
                 np_d = "np_d"), stat)
    vals <- unlist(unname(imap(out, \(x, nm) {
        set_names(x, paste(nm, names(x), sep = "_"))
    })))
    bind_cols(tibble(set = set, top_n = top_n, exclude = exclude,
                     leads_thinned = n_leads_all, leads = nrow(leads),
                     candidates = nrow(cand)),
              as_tibble_row(vals))
}

res <- map(seq_len(nrow(specs)), \(i) {
    d <- snp_tables[[i]]
    crossing(set = c("space", "time"), top_n = top_ns,
             exclude = c(FALSE, TRUE)) |>
        pmap(\(set, top_n, exclude) run_one(d, set, top_n, exclude)) |>
        list_rbind() |>
        mutate(covariate = cov_report[[specs$covariate[i]]],
               tag = specs$tag[i], role = specs$role[i], .before = 1)
}) |>
    list_rbind()
write_csv(res, out_csv)



# =============================================================================*
# ---- report ----
# =============================================================================*

prim <- res |> filter(role == "primary")
p_main <- prim |> filter(set == "space", top_n == 1000, !exclude)
checks <- c(
    sn_pools = prim |> filter(set == "time", top_n == 1000, !exclude) |>
        pull(theta_pi_diff) > 0,
    top_5000 = prim |> filter(set == "space", top_n == 5000, !exclude) |>
        pull(theta_pi_diff) > 0,
    exclusion = prim |> filter(set == "space", top_n == 1000, exclude) |>
        pull(theta_pi_diff) > 0)
supported <- p_main$theta_pi_p <= 0.05 && all(checks)

fmt <- \(d) mutate(d, across(where(is.double), \(x) signif(x, 3)))
sink(out_txt)
cat("Balancing-selection test: diversity around top SNPs vs. matched",
    "controls (_R/balsel-test.R;\ndesign _R/balsel-design.md, approved",
    "2026-12-17)\n\n")
cat("theta_pi: nucleotide diversity per site in the 1-kb window centred on",
    "the SNP (SNP itself left\nout), median over pools; tdr: theta_pi /",
    "theta_W - 1 there; np_pi, np_d: npstat 10-kb percentiles of pi\nand",
    "Tajima's D. lead / control: median over lead SNPs / median over draws",
    "of the controls' median;\np: one-sided, share of", n_draws,
    "control draws at or above the leads. Pool sets: space = 18 spatial",
    "\npools of 2019 (primary), time = 17 SN pools.\n\n")
cat("== Primary (logN_larval1, mp075, spatial pools, top 1,000, no",
    "exclusion)\n")
p_main |>
    select(leads_thinned, leads, candidates, starts_with("theta_pi")) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nRequired checks (difference > 0):",
    paste(names(checks), ifelse(checks, "yes", "no"), sep = " ",
          collapse = "; "), "\n")
cat("SUPPORT (design section 4):", if (supported) "yes" else "no", "\n")
cat("\n== All analyses, theta_pi (primary statistic)\n")
res |>
    select(covariate, tag, role, set, top_n, exclude, leads,
           theta_pi_lead, theta_pi_control, theta_pi_diff, theta_pi_p) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\n== Secondary statistics (reported, not used for support)\n")
res |>
    select(covariate, tag, set, top_n, exclude, tdr_diff, tdr_p,
           np_pi_lead, np_pi_control, np_pi_p, np_d_lead, np_d_control,
           np_d_p) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
