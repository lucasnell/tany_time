#'
#' Raw-read check of the 8 unflagged regions beyond the POD null (owner,
#' 2026-12-01; exploratory, chosen after the results; regions from
#' `_R/beyond-null-regions.R` with no artifact flag). As for CONTIG18
#' (`_R/contig18-flank.R`, `_R/contig18-raw-assoc.R`): do allele
#' frequencies counted straight from the reads, without mapping, agree with
#' the mapped ones, and is the region a simple SNP or a divergent haplotype
#' (indels, many differences) that mapping represents as SNPs?
#'
#' Per region, two 20-bp anchors, one ~15-80 bp left of the region's first
#' SNP and one ~15-80 bp right of its last (nearest 40-60 bp tried first): unique in the assembly (both
#' strands), no tested SNP (`_data/baypass-snp-depth.rds`, any setting),
#' no N, and no 6-bp homopolymer. Reads containing an anchor (either
#' strand) are collected from each pool's fastp-trimmed reads (R1 and R2,
#' not merged) and oriented to the reference strand. From each read, the
#' segment between the anchor and 15 bp past the region on the far side is
#' compared with the assembly: if its length matches, the base at each SNP
#' is read off (reference, alternate, or other, with alleles from the
#' BayPass inputs); reads whose segment differs in length (an indel) are
#' counted separately. Two anchors give two independent counts, so an
#' anchor that overlaps an unknown variant shows up as disagreement.
#'
#' Per region:
#'   1. Anchors and reads per pool.
#'   2. Distinct segment sequences (all pools): the most common ones, their
#'      edit distance to the assembly, and the share of reads with indels.
#'   3. Per SNP and pool (17 SN pools): raw alternate-allele frequency from
#'      each anchor, and mapped frequency (mp050 BayPass inputs, or mp075 if
#'      not in mp050). Pearson r of raw with mapped across pools, and of each
#'      with the covariate the region was flagged for, with slopes.
#'   4. Indel reads: where a SNP tags a haplotype that differs from the
#'      assembly by an indel nearby, that haplotype's reads are excluded
#'      from the allele calls (they can't be lined up base by base), so its
#'      frequency is the share of anchored reads with an indel; per pool, vs.
#'      mapped frequency and the covariate.
#'   5. The 18 spatial pools of 2019: raw frequency and indel share (no
#'      mapped counts).
#'
#' Reads `/Volumes/lan_images4/ill/dna/trimmed/` (or LAN_4TB_SSD); caches
#' anchored reads per pool in `_data/regions-reads/<pool>.rds` (local,
#' git-ignored), so a rerun scans only pools not yet cached. Writes
#' `_data/regions-raw-reads.txt` and `_data/regions-raw-reads.csv` (per
#' region, SNP, pool, anchor: counts).
#'

library(tidyverse)
library(seqinr)
count <- dplyr::count

source("_R/data-dir.R")

out_file <- "_data/regions-raw-reads.txt"
cache_dir <- "_data/regions-reads"
dir.create(cache_dir, showWarnings = FALSE)

#' Regions (owner's choice, 2026-12-01): the 8 with no artifact flag in
#' `_data/beyond-null-regions.csv` (depth filter of 2026-12-01).
regions <- read_csv("_data/beyond-null-regions.csv", col_types = cols()) |>
    filter(n_flags == 0) |>
    select(region, contig, from, to, flag_cov, beyond_in)
stopifnot(nrow(regions) == 8)

anc_len <- 20L
pad <- 15L
trim_dir <- c("/Volumes/lan_images4/ill/dna/trimmed",
              "/Volumes/LAN_4TB_SSD/sequencing/ill/dna/trimmed")
trim_dir <- trim_dir[dir.exists(trim_dir)][1]
stopifnot(!is.na(trim_dir))
time_pools <- read_lines("_bash/samples/time-pools.txt")
#' Column order of the BayPass inputs (all 17 SN pools, also in test mode).
input_pools <- time_pools
space_pools <- read_lines("_bash/samples/space-pools.txt")
#' Quick test on two pools: `REGIONS_TEST=1 Rscript _R/regions-raw-reads.R`
#' (writes to `_data/regions-raw-reads-test.*`).
if (nzchar(Sys.getenv("REGIONS_TEST"))) {
    time_pools <- "SN-2-97_S37"
    space_pools <- "Tjornin_S40"
    out_file <- "_data/regions-raw-reads-test.txt"
}

revcomp <- \(x) chartr("ACGT", "TGCA", stringi::stri_reverse(x))



# =============================================================================*
# ---- anchors ----
# =============================================================================*


asm <- read.fasta("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz",
                  seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE)
asm <- map_chr(asm, \(x) toupper(x[[1]]))
snp_depth <- read_rds("_data/baypass-snp-depth.rds")
tested <- snp_depth |> distinct(contig, pos)
#' Region SNPs and their alleles: every tested SNP in the region span, any
#' setting (alleles from the BayPass inputs are read below).
reg_snps <- regions |>
    select(region, contig, from, to) |>
    inner_join(tested, by = "contig", relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    select(region, contig, pos)

n_occ <- function(k) {
    sum(map_int(asm, \(s) {
        sum(gregexpr(k, s, fixed = TRUE)[[1]] > 0) +
            sum(gregexpr(revcomp(k), s, fixed = TRUE)[[1]] > 0)
    }))
}
pick_anchor <- function(ctg, starts) {
    s <- asm[[ctg]]
    tp <- tested$pos[tested$contig == ctg]
    for (a in starts) {
        k <- substr(s, a, a + anc_len - 1)
        if (grepl("N", k) || grepl("(A{6}|C{6}|G{6}|T{6})", k)) next
        if (any(tp >= a & tp <= a + anc_len - 1)) next
        if (n_occ(k) != 1) next
        return(tibble(start = a, anchor = k))
    }
    tibble(start = NA_integer_, anchor = NA_character_)
}
anchors <- regions |>
    mutate(left = map2(contig, from, \(c, lo) pick_anchor(c, c((lo - 60):(lo - 100), (lo - 59):(lo - 35)))),
           right = map2(contig, to, \(c, hi) pick_anchor(c, c((hi + 40):(hi + 80), (hi + 39):(hi + 15))))) |>
    select(region, contig, from, to, left, right) |>
    pivot_longer(c(left, right), names_to = "side", values_to = "a") |>
    unnest(a) |>
    #' Segment compared with the assembly: from the anchor to `pad` bp past
    #' the region on the far side (left anchor: anchor end + 1 to to + pad;
    #' right anchor: from - pad to anchor start - 1).
    mutate(seg_lo = ifelse(side == "left", start + anc_len, from - pad),
           seg_hi = ifelse(side == "left", to + pad, start - 1),
           ref_seg = pmap_chr(list(contig, seg_lo, seg_hi),
                              \(c, a, b) substr(asm[[c]], a, b)))
#' A side with no suitable anchor (dense SNPs or low complexity) is
#' dropped; every region needs at least one.
no_anchor <- anchors |> filter(is.na(anchor))
anchors <- anchors |> filter(!is.na(anchor))
stopifnot(all(regions$region %in% anchors$region))
rm(asm)



# =============================================================================*
# ---- scan reads ----
# =============================================================================*


pat <- tempfile(fileext = ".txt")
write_lines(c(anchors$anchor, revcomp(anchors$anchor)), pat)
#' A pool's cache is valid only for these anchors.
anchor_key <- paste(sort(anchors$anchor), collapse = ",")
#' Pools not yet cached for these anchors, 4 at a time (each scan is
#' tar + gzip + grep over ~4-10 GB of compressed reads).
todo <- keep(c(time_pools, space_pools), \(p) {
    cf <- file.path(cache_dir, paste0(p, ".rds"))
    !(file.exists(cf) && identical(read_rds(cf)$key, anchor_key))
})
scan_pool <- function(p) {
    tar <- file.path(trim_dir, paste0("trimmed_", p, ".tar"))
    members <- sprintf("trimmed_%s_L002_R%i_001.fastq.gz", p, 1:2)
    #' Matching with a Perl regex of the anchors (Perl compiles a list of
    #' literal alternatives to a trie): ~30x faster here than macOS's
    #' `grep -F -f`. It runs on whole FASTQ records (an awk step to keep
    #' only sequence lines took longer than the match); quality lines that
    #' happen to match are dropped after.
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
    sprintf("%s: %d reads, %.1f min", p, length(r),
            as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
res <- parallel::mclapply(todo, \(p) tryCatch(scan_pool(p), error = \(e) conditionMessage(e)),
                          mc.cores = 4)
walk(res, message)
stopifnot(all(map_lgl(c(time_pools, space_pools), \(p) {
    cf <- file.path(cache_dir, paste0(p, ".rds"))
    file.exists(cf) && identical(read_rds(cf)$key, anchor_key)
})))



# =============================================================================*
# ---- segments and alleles ----
# =============================================================================*


#' Alleles of the region SNPs from the BayPass inputs (mp050, else mp075),
#' and mapped counts per pool.
mapped_counts <- function(tag) {
    td <- tempfile()
    untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s_3.tar.gz", tag)),
          exdir = td)
    d <- file.path(td, paste0("baypass-inputs_", tag))
    out <- map(1:3, \(k) {
        det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                          col_names = c("contig", "pos", "ref", "alt"),
                          col_types = "cdcc")
        i <- which(paste(det$contig, det$pos) %in% paste(reg_snps$contig, reg_snps$pos))
        if (length(i) == 0) return(NULL)
        g <- as.matrix(data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                                         header = FALSE))[i, , drop = FALSE]
        tibble(contig = rep(det$contig[i], each = length(input_pools)),
               pos = rep(det$pos[i], each = length(input_pools)),
               ref = rep(det$ref[i], each = length(input_pools)),
               alt = rep(det$alt[i], each = length(input_pools)),
               pool = rep(input_pools, length(i)),
               m_ref = as.vector(t(g[, seq(1, ncol(g), 2), drop = FALSE])),
               m_alt = as.vector(t(g[, seq(2, ncol(g), 2), drop = FALSE])))
    }) |>
        list_rbind()
    unlink(td, recursive = TRUE)
    out |> mutate(tag = tag)
}
mapped <- bind_rows(mapped_counts("mp050"), mapped_counts("mp075")) |>
    group_by(contig, pos) |>
    filter(tag == min(tag)) |>
    ungroup()
reg_snps <- reg_snps |>
    left_join(mapped |> distinct(contig, pos, ref, alt, tag), by = c("contig", "pos"))
stopifnot(!anyNA(reg_snps$ref))

#' Segments from one pool's reads, for every anchor: the L bp after a left
#' anchor or before a right one (L = segment length in the assembly). Reads
#' that end inside the segment are dropped.
segments <- function(p) {
    r <- read_rds(file.path(cache_dir, paste0(p, ".rds")))$reads
    map(seq_len(nrow(anchors)), \(j) {
        a <- anchors[j, ]
        rr <- c(r[grepl(a$anchor, r, fixed = TRUE)],
                revcomp(r[grepl(revcomp(a$anchor), r, fixed = TRUE)]))
        if (length(rr) == 0) return(NULL)
        loc <- as.integer(regexpr(a$anchor, rr, fixed = TRUE))
        L <- nchar(a$ref_seg)
        st <- if (a$side == "left") loc + anc_len else loc - L
        ok <- st >= 1 & st + L - 1 <= nchar(rr)
        tibble(pool = p, region = a$region, side = a$side,
               seg = substr(rr[ok], st[ok], st[ok] + L - 1))
    }) |>
        list_rbind()
}
segs <- map(c(time_pools, space_pools), segments) |>
    list_rbind() |>
    left_join(anchors |> select(region, side, contig, seg_lo, ref_seg),
              by = c("region", "side"))

#' Indel: the best alignment of the segment to the assembly's has an
#' insertion or deletion (equal lengths, so a shifted read shows as an
#' insertion plus a deletion, cheaper than the substitutions it would
#' otherwise need).
seg_types <- segs |>
    distinct(region, side, seg, ref_seg) |>
    mutate(cnt = map2(seg, ref_seg, \(a, b) {
               x <- attr(adist(a, b, counts = TRUE), "counts")
               tibble(ins = x[, , "ins"], del = x[, , "del"], sub = x[, , "sub"])
           })) |>
    unnest(cnt) |>
    mutate(indel = ins + del > 0, edit = ins + del + sub)
segs <- segs |> left_join(seg_types |> select(region, side, seg, indel, edit),
                          by = c("region", "side", "seg"))

#' Allele at each SNP in segments without indels.
calls <- segs |>
    filter(!indel) |>
    inner_join(reg_snps |> select(region, pos, ref, alt), by = "region",
               relationship = "many-to-many") |>
    mutate(off = pos - seg_lo + 1,
           base = substr(seg, off, off),
           allele = case_when(base == ref ~ "ref", base == alt ~ "alt",
                              TRUE ~ "other"))
stopifnot(all(calls$off >= 1 & calls$off <= nchar(calls$seg)))
raw <- calls |>
    mutate(allele = paste0("r_", allele)) |>
    count(region, contig, pos, pool, side, allele) |>
    pivot_wider(names_from = allele, values_from = n, values_fill = 0)
for (k in c("r_ref", "r_alt", "r_other")) if (!k %in% names(raw)) raw[[k]] <- 0L
raw <- raw |>
    left_join(reg_snps |> select(contig, pos, ref, alt), by = c("contig", "pos"))
write_csv(raw, str_replace(out_file, "txt$", "csv"))



# =============================================================================*
# ---- report ----
# =============================================================================*


sink(out_file, split = TRUE)

cov_df <- read_csv("_data/baypass-covariates.csv", col_types = cols())
safe_cor <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    if (sum(ok) < 4 || sd(a[ok]) == 0 || sd(b[ok]) == 0) return(NA_real_)
    cor(a[ok], b[ok])
}
safe_slope <- function(y, x) {
    ok <- !is.na(y) & !is.na(x)
    if (sum(ok) < 4) return(NA_real_)
    unname(coef(lm(y[ok] ~ x[ok]))[2])
}

cat("== 1. Anchors (unique in the assembly, no tested SNP)\n")
if (nrow(no_anchor) > 0) {
    cat("No suitable anchor:", paste(no_anchor$region, no_anchor$side), "\n")
}
anchors |>
    select(region, side, start, anchor, seg_lo, seg_hi) |>
    as.data.frame() |>
    print()

for (rg in regions$region) {
    reg <- regions |> filter(region == rg)
    cv <- reg$flag_cov
    cat("\n\n==================== ", rg, " (beyond the null in: ", reg$beyond_in,
        "; flagged covariate ", cv, ")\n", sep = "")
    s <- segs |> filter(region == rg)
    cat("\nAnchored reads with a full segment, by anchor: ",
        paste(names(table(s$side)), table(s$side), sep = " ", collapse = "; "),
        "; with an indel vs. the assembly: ",
        paste(sprintf("%s %.3f", names(tapply(s$indel, s$side, mean)),
                      tapply(s$indel, s$side, mean)), collapse = "; "), "\n", sep = "")
    cat("Most common segments (all pools; edit = edits vs. assembly):\n")
    s |>
        count(side, seg, indel, edit, sort = TRUE) |>
        group_by(side) |>
        slice_head(n = 4) |>
        ungroup() |>
        mutate(share = round(n / ave(n, side, FUN = sum), 3)) |>
        as.data.frame() |>
        print()
    for (ps in c("time", "space")) {
        pools <- if (ps == "time") time_pools else space_pools
        x <- raw |>
            filter(region == rg, pool %in% pools) |>
            mutate(raw_f = r_alt / (r_ref + r_alt))
        if (ps == "time") {
            x <- x |>
                left_join(mapped |> select(contig, pos, pool, m_ref, m_alt, tag),
                          by = c("contig", "pos", "pool")) |>
                mutate(map_f = ifelse(m_ref + m_alt > 0, m_alt / (m_ref + m_alt), NA)) |>
                left_join(cov_df |> select(pool, all_of(cv)) |> rename(cov = all_of(cv)),
                          by = "pool")
            cat("\n17 SN pools, per SNP and anchor: reads (ref + alt), other-base share,",
                "r of raw with mapped alt frequency, and r and slope of each",
                "with", cv, "\n")
            x |>
                group_by(pos, side) |>
                summarize(reads = sum(r_ref + r_alt),
                          other = round(sum(r_other) / sum(r_ref + r_alt + r_other), 3),
                          mean_raw = round(sum(r_alt) / sum(r_ref + r_alt), 3),
                          mean_map = round(sum(m_alt, na.rm = TRUE) /
                                               sum(m_ref + m_alt, na.rm = TRUE), 3),
                          r_raw_map = round(safe_cor(raw_f, map_f), 2),
                          r_raw_cov = round(safe_cor(raw_f, cov), 2),
                          r_map_cov = round(safe_cor(map_f, cov), 2),
                          b_raw = signif(safe_slope(raw_f, cov), 2),
                          b_map = signif(safe_slope(map_f, cov), 2),
                          .groups = "drop") |>
                as.data.frame() |>
                print()
            #' Share of anchored reads with an indel vs. the assembly, per
            #' pool: where a SNP tags an indel haplotype, reads of that
            #' haplotype are counted here, not in the allele calls above.
            ind <- segs |>
                filter(region == rg, pool %in% pools) |>
                group_by(pool, side) |>
                summarize(indel_f = mean(indel), n = n(), .groups = "drop") |>
                left_join(x |> filter(pos == min(pos)) |> distinct(pool, map_f, cov),
                          by = "pool")
            cat("Indel reads: share per pool vs. mapped alt frequency (first SNP)",
                "and", cv, "\n")
            ind |>
                group_by(side) |>
                summarize(reads = sum(n), mean_indel = round(weighted.mean(indel_f, n), 3),
                          r_indel_map = round(safe_cor(indel_f, map_f), 2),
                          r_indel_cov = round(safe_cor(indel_f, cov), 2),
                          b_indel = signif(safe_slope(indel_f, cov), 2),
                          .groups = "drop") |>
                as.data.frame() |>
                print()
            cat("Per pool (first SNP of the region; raw alt frequency (reads) by",
                "anchor; mapped alt frequency and depth)\n")
            x |>
                filter(pos == min(pos)) |>
                mutate(raw = sprintf("%.2f (%d)", raw_f, r_ref + r_alt),
                       map_f = round(map_f, 2), m_depth = m_ref + m_alt,
                       cov = round(cov, 2)) |>
                select(pool, side, raw, map_f, m_depth, cov) |>
                pivot_wider(names_from = side, values_from = raw, names_prefix = "raw_") |>
                arrange(cov) |>
                as.data.frame() |>
                print()
        } else {
            cat("\n18 spatial pools (2019): share of anchored reads with an indel,",
                "by anchor:",
                segs |>
                    filter(region == rg, pool %in% pools) |>
                    group_by(side) |>
                    summarize(x = sprintf("%s %.3f (range over pools %.2f-%.2f)", side[[1]],
                                          mean(indel),
                                          min(tapply(indel, pool, mean)),
                                          max(tapply(indel, pool, mean))),
                              .groups = "drop") |>
                    pull(x) |>
                    paste(collapse = "; "), "\n")
            cat("Raw alt frequency (reads) by anchor, first SNP of the region\n")
            x |>
                filter(pos == min(pos)) |>
                mutate(raw = sprintf("%.2f (%d)", raw_f, r_ref + r_alt)) |>
                select(pool, side, raw) |>
                pivot_wider(names_from = side, values_from = raw, names_prefix = "raw_") |>
                as.data.frame() |>
                print()
        }
    }
}

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
