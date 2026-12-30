#'
#' Raw-read check of the top indels (`_R/indel-design.md`, step 6; owner,
#' 2026-12-16): do indel frequencies counted straight from the reads,
#' without mapping, agree with the mapped (freebayes) ones, and does the
#' association survive? Measures reference bias: if mapping undercounts
#' the indel allele, raw frequencies are higher than mapped ones. Chosen
#' after the results (the top BFs), so this is a check, not a selection.
#'
#' Indels: for each set (non-homopolymer, homopolymer) and covariate, the
#' highest-BF indel of each of the top 10 regions
#' (`_data/baypass-indel-top-regions.csv`, `_R/baypass-indel-bf.R`), plus
#' every indel at the BF ceiling in all 10 runs; an indel in the top list
#' of more than one covariate is checked once, against each of them.
#'
#' Method, as `_R/regions-raw-reads.R` for SNPs: per indel, two 20-bp
#' anchors, one ~35-100 bp left of the indel and one ~15-80 bp right of
#' it; unique in the assembly (both strands), no tested SNP (any setting)
#' and no indel of either BayPass set, no N, no 6-bp homopolymer. Reads
#' containing an anchor (either strand) are collected from each pool's
#' fastp-trimmed reads (R1 and R2, not merged) and oriented to the
#' reference strand. From each read, the stretch between the anchor and
#' 15 bp past the indel on the far side is compared, by edit distance,
#' with the assembly's stretch (reference allele) and with the same
#' stretch carrying the indel (indel allele), each at its own length. The
#' read gets the allele with fewer edits if it has at most `max_edit`
#' edits and the other allele has more; otherwise "other" (another indel,
#' errors, or a divergent haplotype). Two anchors give two independent
#' counts.
#'
#' Raw indel frequency: indel / (indel + reference) reads. Mapped: the
#' indel's AO / DP from the BayPass input (`tany_dir("indels")`), where DP
#' also counts reads with other alleles. Pools whose mapped depth was
#' masked (< 10 or above the SNP ceiling) have no mapped frequency.
#'
#' Reads `trimmed_<pool>.tar` from lan_images4 (`ill/dna/trimmed/`) or
#' LAN_4TB_SSD (`sequencing/ill/dna/trimmed/`); caches anchored reads per
#' pool in `_data/indel-reads/<pool>.rds` (local, git-ignored; valid only
#' for the same anchors), so a rerun scans only pools not yet cached.
#' Writes `_data/indel-raw-reads.txt`, `_data/indel-raw-reads.csv` (per
#' indel, pool, and anchor: read counts and mapped counts), and
#' `_data/indel-raw-reads-summary.csv` (per indel, anchor, and covariate
#' it was picked for: reads, "other" share, mean raw and mapped
#' frequencies, and the correlations; for `_R/baypass-indel-report-data.R`).
#'
#' Run from the repo root: `Rscript _R/indel-raw-reads.R`
#' (`INDEL_RAW_TEST=1`: 2 pools, output `_data/indel-raw-reads-test.*`).
#'
#' 21-pool runs (owner, 2026-12-29): set `pool_set <- "n21"` before
#' sourcing. Same method and rules, on the top regions of
#' `_data/baypass-n21-indel-top-regions.csv` and the ceiling indels of
#' `_data/baypass-bf-indel-n21.rds`; pools of
#' `_bash/samples/trajectory-pools.txt`, no spatial pools; covariates
#' `logN_snks` and `logN_lag1_snks` (no KS-1-77 value); anchors avoid the
#' SNPs and indels of the 17- and 21-pool sets. Cache in
#' `_data/indel-reads-n21/`; outputs `_data/indel-raw-reads-n21*`.
#'

library(tidyverse)
library(seqinr)
count <- dplyr::count
options(width = 160)

source("_R/data-dir.R")

if (!exists("pool_set")) pool_set <- "sn17"
stopifnot(pool_set %in% c("sn17", "n21"))
n21 <- pool_set == "n21"
sfx <- if (n21) "-n21" else ""
out_file <- sprintf("_data/indel-raw-reads%s.txt", sfx)
cache_dir <- paste0("_data/indel-reads", sfx)
dir.create(cache_dir, showWarnings = FALSE)

anc_len <- 20L
pad <- 15L
max_edit <- 3L
covariates <- c("logN", "logN_lag1", "wtemp_1", "d13C_1", "cohort")
cov_names <- c(logN = "logN_larval1", logN_lag1 = "logN_adult1",
               wtemp_1 = "wtemp_1", d13C_1 = "d13C_1", cohort = "cohort")
if (n21) {
    covariates <- c("logN_snks", "logN_lag1_snks")
    cov_names <- c(logN_snks = "logN_larval1", logN_lag1_snks = "logN_adult1")
}
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)

trim_dir <- c("/Volumes/lan_images4/ill/dna/trimmed",
              "/Volumes/LAN_4TB_SSD/sequencing/ill/dna/trimmed")
trim_dir <- trim_dir[dir.exists(trim_dir)][1]
stopifnot(!is.na(trim_dir))
time_pools <- read_lines(if (n21) "_bash/samples/trajectory-pools.txt" else
                             "_bash/samples/time-pools.txt")
#' Column order of the indel BayPass inputs (`_R/indel-combine.R`).
input_pools <- time_pools
space_pools <- if (n21) character() else
    read_lines("_bash/samples/space-pools.txt")
if (nzchar(Sys.getenv("INDEL_RAW_TEST"))) {
    time_pools <- "SN-2-97_S37"
    space_pools <- "Tjornin_S40"
    out_file <- sprintf("_data/indel-raw-reads%s-test.txt", sfx)
}

revcomp <- \(x) chartr("ACGT", "TGCA", stringi::stri_reverse(x))



# =============================================================================*
# ---- indels to check ----
# =============================================================================*


bf_df <- read_rds(sprintf("_data/baypass-bf-indel%s.rds", sfx)) |>
    select(-any_of("rank")) |>
    mutate(contig = as.character(contig),
           covariate = as.character(covariate))
top_reg <- read_csv(if (n21) "_data/baypass-n21-indel-top-regions.csv" else
                        "_data/baypass-indel-top-regions.csv",
                    col_types = cols(contig = "c"))
#' The highest-BF indel of each top region (ties by z, as in the regions):
top_indels <- top_reg |>
    select(set, covariate, rank, contig, from, to) |>
    inner_join(bf_df, by = c("set", "covariate", "contig"),
               relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    group_by(set, covariate, rank) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 1) |>
    ungroup() |>
    mutate(why = paste0("top ", rank))
stopifnot(nrow(top_indels) == nrow(top_reg))
ceil_indels <- bf_df |>
    filter(n_runs_ceiling == n_runs) |>
    mutate(why = "ceiling")
#' One row per indel and covariate it was picked for:
checks <- bind_rows(top_indels, ceil_indels) |>
    group_by(set, covariate, contig, pos) |>
    summarize(why = paste(unique(why), collapse = ", "),
              across(c(ref, alt, len, mrk, bf_db, z, m_beta, mean_freq,
                       rel_depth), first),
              .groups = "drop")
#' One row per indel:
indels <- checks |>
    distinct(set, contig, pos, ref, alt, len, mrk) |>
    mutate(id = sprintf("%s:%i%s%i", contig, pos, if_else(len > 0, "+", ""),
                        len),
           from = pos, to = pos + nchar(ref) - 1L)
stopifnot(!anyDuplicated(indels$id))
checks <- left_join(checks, select(indels, set, contig, pos, id),
                    by = c("set", "contig", "pos"))



# =============================================================================*
# ---- anchors ----
# =============================================================================*


asm <- read.fasta("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz",
                  seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE)
asm <- map_chr(asm, \(x) toupper(x[[1]]))
#' Positions an anchor may not cover: tested SNPs (any setting) and the
#' spans of all indels in either BayPass set.
avoid_snps <- read_rds("_data/baypass-snp-depth.rds") |>
    distinct(contig, pos) |>
    mutate(contig = as.character(contig), end = pos)
avoid_indels <- bf_df |>
    distinct(contig, pos, ref) |>
    transmute(contig, pos, end = pos + nchar(ref) - 1L)
avoid <- bind_rows(avoid_snps, avoid_indels)
if (n21) {
    avoid <- bind_rows(
        avoid,
        read_rds("_data/baypass-snp-depth-n21.rds") |>
            transmute(contig = as.character(contig), pos, end = pos),
        read_rds("_data/baypass-bf-indel.rds") |>
            distinct(contig = as.character(contig), pos, ref) |>
            transmute(contig, pos, end = pos + nchar(ref) - 1L)) |>
        distinct()
}

n_occ <- function(k) {
    sum(map_int(asm, \(s) {
        sum(gregexpr(k, s, fixed = TRUE)[[1]] > 0) +
            sum(gregexpr(revcomp(k), s, fixed = TRUE)[[1]] > 0)
    }))
}
pick_anchor <- function(ctg, starts) {
    s <- asm[[ctg]]
    av <- avoid[avoid$contig == ctg, ]
    #' Why candidates failed (reported when a side has no anchor):
    fail <- c(lowcx = 0L, variant = 0L, repeated = 0L)
    for (a in starts) {
        if (a < 1 || a + anc_len - 1 > nchar(s)) next
        k <- substr(s, a, a + anc_len - 1)
        if (grepl("N", k) || grepl("(A{6}|C{6}|G{6}|T{6})", k)) {
            fail[["lowcx"]] <- fail[["lowcx"]] + 1L
            next
        }
        if (any(av$pos <= a + anc_len - 1 & av$end >= a)) {
            fail[["variant"]] <- fail[["variant"]] + 1L
            next
        }
        if (n_occ(k) != 1) {
            fail[["repeated"]] <- fail[["repeated"]] + 1L
            next
        }
        return(tibble(start = a, anchor = k, fail = NA_character_))
    }
    tibble(start = NA_integer_, anchor = NA_character_,
           fail = paste0(names(fail), " ", fail, collapse = ", "))
}
anchors <- indels |>
    mutate(left = map2(contig, from, \(c, lo) {
               pick_anchor(c, c((lo - 60):(lo - 100), (lo - 59):(lo - 35)))
           }),
           right = map2(contig, to, \(c, hi) {
               pick_anchor(c, c((hi + 40):(hi + 80), (hi + 39):(hi + 15)))
           })) |>
    select(id, contig, pos, from, to, ref, alt, left, right) |>
    pivot_longer(c(left, right), names_to = "side", values_to = "a") |>
    unnest(a) |>
    #' Stretch compared with the assembly: from the anchor to `pad` bp past
    #' the indel on the far side.
    mutate(seg_lo = ifelse(side == "left", start + anc_len, from - pad),
           seg_hi = ifelse(side == "left", to + pad, start - 1L),
           ref_seg = pmap_chr(list(contig, seg_lo, seg_hi),
                              \(c, a, b) substr(asm[[c]], a, b)),
           #' The indel allele: REF replaced by ALT (VCF style, shared first
           #' base) at its position in the stretch.
           off = pos - seg_lo + 1L,
           ref_ok = substr(ref_seg, off, off + nchar(ref) - 1L) == ref,
           alt_seg = paste0(substr(ref_seg, 1, off - 1L), alt,
                            substr(ref_seg, off + nchar(ref),
                                   nchar(ref_seg))))
stopifnot(all(anchors$ref_ok[!is.na(anchors$anchor)]))
no_anchor <- anchors |> filter(is.na(anchor))
anchors <- anchors |> filter(!is.na(anchor))
rm(asm)



# =============================================================================*
# ---- scan reads ----
# =============================================================================*


pat <- tempfile(fileext = ".txt")
write_lines(c(anchors$anchor, revcomp(anchors$anchor)), pat)
#' A pool's cache is valid only for these anchors.
anchor_key <- paste(sort(anchors$anchor), collapse = ",")
cache_ok <- \(p) {
    cf <- file.path(cache_dir, paste0(p, ".rds"))
    file.exists(cf) && identical(read_rds(cf)$key, anchor_key)
}
todo <- discard(c(time_pools, space_pools), cache_ok)
cat(sprintf("Indels: %i (%i anchors); pools to scan: %i\n", nrow(indels),
            nrow(anchors), length(todo)))
#' As `_R/regions-raw-reads.R`: a Perl regex of all anchors over the whole
#' FASTQ records (quality lines that match are dropped after); 4 pools at
#' a time.
scan_pool <- function(p) {
    tar <- file.path(trim_dir, paste0("trimmed_", p, ".tar"))
    members <- sprintf("trimmed_%s_L002_R%i_001.fastq.gz", p, 1:2)
    cmd <- sprintf(paste("tar -xOf '%s' %s | gzip -dc |",
                         "perl -ne 'BEGIN{open F, \"%s\"; @p = map {chomp; $_} <F>;",
                         "$re = join(\"|\", @p); $re = qr/$re/} print if /$re/'"),
                   tar, paste(members, collapse = " "), pat)
    t0 <- Sys.time()
    r <- system(cmd, intern = TRUE)
    if (!is.null(attr(r, "status"))) stop("scan failed: ", p)
    r <- r[grepl("^[ACGTN]+$", r)]
    write_rds(list(key = anchor_key, reads = r),
              file.path(cache_dir, paste0(p, ".rds")), compress = "gz")
    msg <- sprintf("%s %s: %d reads, %.1f min", format(Sys.time(), "%H:%M"),
                   p, length(r),
                   as.numeric(difftime(Sys.time(), t0, units = "mins")))
    message(msg)
    msg
}
res <- parallel::mclapply(todo, \(p) {
    tryCatch(scan_pool(p), error = \(e) conditionMessage(e))
}, mc.cores = 4)
walk(res, message)
stopifnot(all(map_lgl(c(time_pools, space_pools), cache_ok)))



# =============================================================================*
# ---- allele calls ----
# =============================================================================*


#' Per pool and anchor: each anchored read's allele. A read must reach the
#' end of the longer allele's stretch.
call_pool <- function(p) {
    r <- read_rds(file.path(cache_dir, paste0(p, ".rds")))$reads
    map(seq_len(nrow(anchors)), \(j) {
        a <- anchors[j, ]
        rr <- c(r[grepl(a$anchor, r, fixed = TRUE)],
                revcomp(r[grepl(revcomp(a$anchor), r, fixed = TRUE)]))
        if (length(rr) == 0) return(NULL)
        loc <- as.integer(regexpr(a$anchor, rr, fixed = TRUE))
        lr <- nchar(a$ref_seg)
        la <- nchar(a$alt_seg)
        lm <- max(lr, la)
        ok <- if (a$side == "left") {
            loc + anc_len + lm - 1 <= nchar(rr)
        } else {
            loc - lm >= 1
        }
        rr <- rr[ok]; loc <- loc[ok]
        if (length(rr) == 0) return(NULL)
        win <- \(L) if (a$side == "left") {
            substr(rr, loc + anc_len, loc + anc_len + L - 1)
        } else {
            substr(rr, loc - L, loc - 1)
        }
        d_ref <- as.vector(adist(win(lr), a$ref_seg))
        d_alt <- as.vector(adist(win(la), a$alt_seg))
        tibble(pool = p, id = a$id, side = a$side,
               allele = case_when(d_ref <= max_edit & d_ref < d_alt ~ "ref",
                                  d_alt <= max_edit & d_alt < d_ref ~ "indel",
                                  TRUE ~ "other"))
    }) |>
        list_rbind()
}
calls <- map(c(time_pools, space_pools), call_pool) |>
    list_rbind()
raw <- calls |>
    count(id, pool, side, allele) |>
    pivot_wider(names_from = allele, values_from = n, values_fill = 0L,
                names_prefix = "r_")
for (k in c("r_ref", "r_indel", "r_other")) {
    if (!k %in% names(raw)) raw[[k]] <- 0L
}
#' Every indel x pool x anchor, zero reads included:
raw <- anchors |>
    distinct(id, side) |>
    crossing(pool = c(time_pools, space_pools)) |>
    left_join(raw, by = c("id", "side", "pool")) |>
    mutate(across(starts_with("r_"), \(x) replace_na(x, 0L)))

#' Mapped counts (17 SN pools, or the 21) from the BayPass inputs: per row, pairs of
#' (non-indel, indel) reads per pool.
mapped <- map(c("nonhp", "hp"), \(s) {
    ii <- filter(indels, set == s)
    if (nrow(ii) == 0) return(NULL)
    g <- as.matrix(data.table::fread(
        tany_dir("indels", sprintf("indels-mp075%s-%s.genobaypass",
                                   if (n21) "n21" else "", s)),
        header = FALSE))[ii$mrk, , drop = FALSE]
    P <- length(input_pools)
    tibble(id = rep(ii$id, each = P),
           pool = rep(input_pools, nrow(ii)),
           m_non = as.vector(t(g[, seq(1, 2 * P, 2), drop = FALSE])),
           m_indel = as.vector(t(g[, seq(2, 2 * P, 2), drop = FALSE])))
}) |>
    list_rbind()
#' Check the inputs line up with the details (mean indel frequency over
#' pools with data):
chk <- mapped |>
    filter(m_non + m_indel > 0) |>
    group_by(id) |>
    summarize(f = mean(m_indel / (m_non + m_indel))) |>
    left_join(distinct(checks, id, mean_freq), by = "id")
stopifnot(max(abs(chk$f - chk$mean_freq)) < 1e-3)

raw <- raw |>
    left_join(mapped, by = c("id", "pool")) |>
    left_join(select(indels, id, set, contig, pos, ref, alt, len), by = "id") |>
    select(id, set, contig, pos, ref, alt, len, pool, side, r_ref, r_indel,
           r_other, m_non, m_indel)
if (!nzchar(Sys.getenv("INDEL_RAW_TEST"))) {
    write_csv(raw, str_replace(out_file, "txt$", "csv"))
}



# =============================================================================*
# ---- report ----
# =============================================================================*


cov_df <- read_csv(sprintf("_data/baypass-covariates%s.csv", sfx),
                   col_types = cols()) |>
    select(pool, all_of(covariates)) |>
    pivot_longer(-pool, names_to = "covariate", values_to = "cov")
safe_cor <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (sum(ok) < 4 || sd(a[ok]) == 0 || sd(b[ok]) == 0) return(NA_real_)
    cor(a[ok], b[ok])
}
fmt <- \(d) mutate(d, across(where(is.double), \(x) round(x, 2)))
pr <- \(d) print(as.data.frame(fmt(d)), row.names = FALSE)
len_class <- \(len) cut(abs(len), c(0, 5, 20, Inf),
                        labels = c("1-5", "6-20", ">20"))

sn <- raw |>
    filter(pool %in% time_pools) |>
    mutate(raw_f = ifelse(r_ref + r_indel > 0, r_indel / (r_ref + r_indel),
                          NA),
           map_f = ifelse(m_non + m_indel > 0, m_indel / (m_non + m_indel),
                          NA))
#' Per indel and anchor: reads, "other" share, mean frequencies (pooled
#' reads over pools with both), and the raw-mapped correlation.
per_anchor <- sn |>
    group_by(id, set, len, side) |>
    summarize(reads = sum(r_ref + r_indel + r_other),
              other = sum(r_other) / max(reads, 1),
              pools_10 = sum(r_ref + r_indel >= 10),
              both = sum(!is.na(raw_f) & !is.na(map_f)),
              raw = mean(raw_f[!is.na(map_f)], na.rm = TRUE),
              mapped = mean(map_f[!is.na(raw_f)], na.rm = TRUE),
              r_raw_map = safe_cor(raw_f, map_f),
              .groups = "drop") |>
    mutate(gap = raw - mapped)
#' Per indel, anchor, and covariate it was picked for: r of each
#' frequency with the covariate, over the same pools.
per_cov <- sn |>
    inner_join(select(checks, id, covariate, why, bf_db), by = "id",
               relationship = "many-to-many") |>
    left_join(cov_df, by = c("pool", "covariate")) |>
    group_by(id, set, covariate, why, bf_db, side) |>
    summarize(r_raw_cov = safe_cor(raw_f, cov),
              r_map_cov = {
                  ok <- !is.na(raw_f)
                  safe_cor(map_f[ok], cov[ok])
              },
              .groups = "drop") |>
    mutate(covariate = cov_names[covariate])

if (!nzchar(Sys.getenv("INDEL_RAW_TEST"))) {
    checks |>
        select(id, set, covariate, why, bf_db, len) |>
        inner_join(select(anchors, id, side), by = "id",
                   relationship = "many-to-many") |>
        left_join(per_anchor |> select(id, side, reads, other, pools_10, raw,
                                       mapped, gap, r_raw_map),
                  by = c("id", "side")) |>
        left_join(per_cov |>
                      mutate(covariate = names(cov_names)[match(covariate,
                                                                cov_names)]) |>
                      select(id, covariate, side, r_map_cov, r_raw_cov),
                  by = c("id", "covariate", "side")) |>
        bind_rows(checks |>
                      filter(!id %in% anchors$id) |>
                      select(id, set, covariate, why, bf_db, len) |>
                      mutate(side = "none")) |>
        arrange(set, covariate, desc(bf_db), id, side) |>
        write_csv(sprintf("_data/indel-raw-reads%s-summary.csv", sfx))
}

sink(out_file, split = TRUE)
cat("Raw-read check of the top indels (_R/indel-raw-reads.R)\n\n")
cat("Raw indel frequency: indel / (indel + reference) anchored reads;\n",
    "mapped: AO / DP of the BayPass input. Allele call: fewer edits",
    " (<= ", max_edit, ") to that allele's stretch than to the other;\n",
    "\"other\": neither. ", if (n21) "21 pools" else
        "17 SN pools unless stated", ".\n\n", sep = "")
cat("Indels checked:", nrow(indels), "(nonhp", sum(indels$set == "nonhp"),
    "; hp", sum(indels$set == "hp"), "); indel x covariate checks:",
    nrow(checks), "\n")
if (nrow(no_anchor) > 0) {
    cat("No suitable anchor (candidates failing each rule: lowcx = N or",
        "6-bp homopolymer,\nvariant = covers a tested SNP or indel,",
        "repeated = not unique in the assembly):\n")
    pr(select(no_anchor, id, side, fail))
}
cat("Indels with no anchor on either side:",
    sum(!indels$id %in% anchors$id), "\n")

cat("\n== 1. Summary by set and indel length: per indel and anchor with",
    ">= 10 pools of >= 10 reads.\n",
    "gap = mean raw - mean mapped frequency (> 0: mapping undercounts the",
    "indel)\n")
good <- per_anchor |> filter(pools_10 >= 10)
good |>
    mutate(len_class = len_class(len)) |>
    group_by(set, len_class) |>
    summarize(anchors = n(), indels = n_distinct(id),
              med_other = median(other),
              med_gap = median(gap), q10_gap = quantile(gap, 0.1),
              q90_gap = quantile(gap, 0.9),
              med_r_raw_map = median(r_raw_map, na.rm = TRUE),
              share_r_lt_05 = mean(r_raw_map < 0.5, na.rm = TRUE),
              .groups = "drop") |>
    pr()
cat("\nAnchors with fewer than 10 pools of >= 10 reads:",
    sum(per_anchor$pools_10 < 10), "of", nrow(per_anchor), "\n")

cat("\n== 2. Association: r with the covariate the indel was picked for,",
    "raw vs. mapped\n(same pools; anchors as in section 1)\n")
per_cov |>
    semi_join(good, by = c("id", "side")) |>
    group_by(set) |>
    summarize(n = n(),
              med_abs_r_map = median(abs(r_map_cov), na.rm = TRUE),
              med_abs_r_raw = median(abs(r_raw_cov), na.rm = TRUE),
              share_same_sign = mean(sign(r_raw_cov) == sign(r_map_cov),
                                     na.rm = TRUE),
              share_raw_half = mean(abs(r_raw_cov) >=
                                        abs(r_map_cov) / 2, na.rm = TRUE),
              .groups = "drop") |>
    pr()
cat("share_raw_half: raw |r| at least half the mapped |r|\n")

cat("\n== 3. Per indel and anchor (sorted by set, covariate, BF)\n")
per_cov |>
    left_join(select(per_anchor, id, side, reads, other, pools_10, raw,
                     mapped, r_raw_map), by = c("id", "side")) |>
    arrange(set, covariate, desc(bf_db), id, side) |>
    select(set, covariate, why, id, side, bf_db, reads, other, pools_10,
           raw, mapped, r_raw_map, r_map_cov, r_raw_cov) |>
    group_by(set) |>
    group_walk(\(d, k) {
        cat("\n", k$set, "\n", sep = "")
        pr(d)
    })

cat("\n== 4. Indels at the BF ceiling: per pool (raw frequency (reads) by",
    "anchor, mapped\nfrequency (depth), covariate)\n")
for (i in unique(filter(checks, str_detect(why, "ceiling"))$id)) {
    cvs <- filter(checks, id == i, str_detect(why, "ceiling"))$covariate
    for (cv in cvs) {
        cat("\n", i, ", ", cov_names[[cv]], "\n", sep = "")
        sn |>
            filter(id == i) |>
            left_join(filter(cov_df, covariate == cv), by = "pool") |>
            mutate(raw = sprintf("%.2f (%d)", raw_f, r_ref + r_indel),
                   map = sprintf("%.2f (%d)", map_f, m_non + m_indel)) |>
            select(pool, side, raw, map, cov) |>
            pivot_wider(names_from = side, values_from = raw,
                        names_prefix = "raw_") |>
            arrange(cov) |>
            pr()
    }
}

if (!n21) {
cat("\n== 5. 18 spatial pools (2019): raw indel frequency, median and",
    "range over pools,\nper indel at the ceiling\n")
raw |>
    filter(pool %in% space_pools,
           id %in% filter(checks, str_detect(why, "ceiling"))$id) |>
    mutate(f = ifelse(r_ref + r_indel > 0, r_indel / (r_ref + r_indel),
                      NA)) |>
    group_by(id, side) |>
    summarize(reads = sum(r_ref + r_indel), med = median(f, na.rm = TRUE),
              min = min(f, na.rm = TRUE), max = max(f, na.rm = TRUE),
              .groups = "drop") |>
    pr()
}
sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
