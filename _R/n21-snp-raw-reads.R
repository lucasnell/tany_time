#'
#' Raw-read check of the top 21-pool SNPs (owner, 2026-12-30): do allele
#' frequencies counted straight from the reads, without mapping, agree
#' with the mapped ones, and does the association hold? SNPs:
#' `_R/n21-top-snps.R` (chosen after the results, so a check, not a
#' selection). Method as `_R/indel-raw-reads.R`.
#'
#' Per SNP, two 20-bp anchors, ~35-100 bp left and ~15-80 bp right; unique
#' in the assembly, no tested SNP or indel (17- and 21-pool sets), no N,
#' no 6-bp homopolymer. Reads holding an anchor (either strand) are taken
#' from the trimmed reads of the 21 pools. The stretch from the anchor to
#' 15 bp past the SNP is compared by edit distance with the assembly's
#' stretch carrying each allele; a read gets the allele with fewer edits
#' (at most 3), otherwise "other".
#'
#' Rules, set before running:
#'   - Usable anchor: >= 10 pools with >= 10 reads of either allele.
#'   - Agrees with mapping: r between raw and mapped frequency >= 0.7.
#'   - Association holds: raw r with the covariate has the mapped sign and
#'     at least two-thirds of its size, over the same pools.
#'   - Per SNP: "holds" if every usable anchor passes both; "partly" if
#'     some do; "fails" if none; "no anchor" if none is usable.
#'   - Where an anchor fails, the read sequence whose share best matches
#'     the mapped frequency is shown too (its covariate r isn't used to
#'     pick it), since an allele on a diverged haplotype counts as "other".
#'
#' Cache: `_data/snp-reads-n21/` (git-ignored). Writes
#' `_data/n21-snp-raw-reads.txt`, `.csv` (per anchor), and
#' `_data/n21-snp-raw-reads-pools.csv` (counts per pool). With
#' `N21_EVIDENCE=1`, checks the SNP leads of `_R/n21-evidence-regions.R`
#' instead; cache and outputs then end in `-evidence`.
#'
library(tidyverse)
source("_R/data-dir.R")
source("_R/n21-top-snps.R")
options(width = 160)

anc_len <- 20L; pad <- 15L; max_edit <- 3L
sfx <- if (evidence_run) "-evidence" else ""
cache_dir <- paste0("_data/snp-reads-n21", sfx)
dir.create(cache_dir, showWarnings = FALSE)
trim_dir <- c("/Volumes/lan_images4/ill/dna/trimmed",
              "/Volumes/LAN_4TB_SSD/sequencing/ill/dna/trimmed")
trim_dir <- trim_dir[dir.exists(trim_dir)][1]
stopifnot(!is.na(trim_dir))
revcomp <- \(x) chartr("ACGT", "TGCA", stringi::stri_reverse(x))

# ---- Mapped counts ----
d <- load_n21()
i <- match(targets$id, paste0(d$snps$contig, ":", d$snps$pos))
stopifnot(!anyNA(i))
targets <- targets |> mutate(ref = d$snps$ref[i], alt = d$snps$alt[i])
map_f <- d$a[i, ] / d$n[i, ]
rm(d)

# ---- Anchors ----
asm <- Biostrings::readDNAStringSet(
    "~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
nms <- str_remove(names(asm), "\\s.*$")
asm <- set_names(toupper(as.character(asm)), nms)
avoid <- bind_rows(
    read_rds("_data/baypass-snp-depth.rds") |>
        transmute(contig = as.character(contig), pos, end = pos),
    read_rds("_data/baypass-snp-depth-n21.rds") |>
        transmute(contig = as.character(contig), pos, end = pos),
    map(c("", "-n21"), \(s) read_rds(sprintf("_data/baypass-bf-indel%s.rds", s)) |>
            distinct(contig = as.character(contig), pos, ref) |>
            transmute(contig, pos, end = pos + nchar(ref) - 1L))) |>
    distinct()
n_occ <- \(k) sum(stringi::stri_count_fixed(asm, k, overlap = TRUE)) +
    sum(stringi::stri_count_fixed(asm, revcomp(k), overlap = TRUE))
pick <- function(ctg, starts) {
    av <- avoid[avoid$contig == ctg, ]
    fail <- c(lowcx = 0L, variant = 0L, repeated = 0L)
    for (a in starts) {
        k <- substr(asm[[ctg]], a, a + anc_len - 1L)
        w <- if (grepl("N", k) || grepl("(A{6}|C{6}|G{6}|T{6})", k)) "lowcx"
            else if (any(av$pos <= a + anc_len - 1L & av$end >= a)) "variant"
            else if (n_occ(k) != 1) "repeated" else NA
        if (is.na(w)) return(tibble(start = a, anchor = k, why = NA))
        fail[[w]] <- fail[[w]] + 1L
    }
    tibble(start = NA_integer_, anchor = NA_character_,
           why = paste0(names(fail), " ", fail, collapse = ", "))
}
anchors <- targets |>
    mutate(left = map2(contig, pos, \(c, p) pick(c, c((p - 60):(p - 100),
                                                      (p - 59):(p - 35)))),
           right = map2(contig, pos, \(c, p) pick(c, c((p + 40):(p + 80),
                                                       (p + 39):(p + 15))))) |>
    pivot_longer(c(left, right), names_to = "side", values_to = "x") |>
    unnest(x) |>
    mutate(lo = if_else(side == "left", start + anc_len, pos - pad),
           hi = if_else(side == "left", pos + pad, start - 1L),
           seg = pmap_chr(list(contig, lo, hi), \(c, a, b) substr(asm[[c]], a, b)),
           base = map2_chr(contig, pos, \(c, p) substr(asm[[c]], p, p)))
#' The assembly carries one of the two alleles:
stopifnot(all(anchors$base == anchors$ref | anchors$base == anchors$alt))
no_anchor <- filter(anchors, is.na(anchor))
anchors <- filter(anchors, !is.na(anchor))
rm(asm)

# ---- Scan reads (as `_R/indel-raw-reads.R`) ----
pat <- tempfile(fileext = ".txt")
write_lines(c(anchors$anchor, revcomp(anchors$anchor)), pat)
key <- paste(sort(anchors$anchor), collapse = ",")
cf <- \(p) file.path(cache_dir, paste0(p, ".rds"))
cached <- \(p) file.exists(cf(p)) && identical(read_rds(cf(p))$key, key)
todo <- discard(pools, cached)
cat("Anchors:", nrow(anchors), "; pools to scan:", length(todo), "\n")
scan_pool <- function(p) {
    t0 <- Sys.time()
    r <- system(sprintf(paste(
        "tar -xOf '%s' %s | gzip -dc |",
        "perl -ne 'BEGIN{open F, \"%s\"; @p = map {chomp; $_} <F>;",
        "$re = join(\"|\", @p); $re = qr/$re/} print if /$re/'"),
        file.path(trim_dir, paste0("trimmed_", p, ".tar")),
        paste(sprintf("trimmed_%s_L002_R%i_001.fastq.gz", p, 1:2),
              collapse = " "), pat), intern = TRUE)
    if (!is.null(attr(r, "status"))) stop("scan failed: ", p)
    r <- r[grepl("^[ACGTN]+$", r)]
    write_rds(list(key = key, reads = r), cf(p), compress = "gz")
    message(sprintf("%s %s: %d reads, %.1f min", format(Sys.time(), "%H:%M"), p,
                    length(r), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
invisible(parallel::mclapply(todo, scan_pool, mc.cores = 4))
stopifnot(all(map_lgl(pools, cached)))

# ---- Allele calls ----
rd <- map(set_names(pools), \(p) read_rds(cf(p))$reads)
calls <- map(seq_len(nrow(anchors)), \(k) {
    a <- anchors[k, ]
    L <- nchar(a$seg)
    #' Both alleles' stretches:
    at <- a$pos - a$lo + 1L
    s_ref <- a$seg; substr(s_ref, at, at) <- a$ref
    s_alt <- a$seg; substr(s_alt, at, at) <- a$alt
    imap(rd, \(r, p) {
        rr <- c(r[grepl(a$anchor, r, fixed = TRUE)],
                revcomp(r[grepl(revcomp(a$anchor), r, fixed = TRUE)]))
        loc <- as.integer(regexpr(a$anchor, rr, fixed = TRUE))
        w <- if (a$side == "left") {
            substr(rr, loc + anc_len, loc + anc_len + L - 1L)
        } else substr(rr, loc - L, loc - 1L)
        tibble(pool = p, seq = w[nchar(w) == L])
    }) |> list_rbind() |>
        count(pool, seq) |>
        mutate(id = a$id, side = a$side,
               d_ref = as.vector(adist(seq, s_ref)),
               d_alt = as.vector(adist(seq, s_alt)),
               allele = case_when(d_ref <= max_edit & d_ref < d_alt ~ "ref",
                                  d_alt <= max_edit & d_alt < d_ref ~ "alt",
                                  TRUE ~ "other"))
}) |> list_rbind()
mapped <- as_tibble(map_f, .name_repair = \(x) pools) |>
    mutate(id = targets$id) |>
    pivot_longer(-id, names_to = "pool", values_to = "map_f")
cov_l <- covs |> select(pool, all_of(names(cov_nm))) |>
    pivot_longer(-pool, names_to = "covariate", values_to = "cov")
per_pool <- calls |>
    group_by(id, side, pool) |>
    summarize(n_ref = sum(n[allele == "ref"]), n_alt = sum(n[allele == "alt"]),
              n_other = sum(n[allele == "other"]), .groups = "drop") |>
    left_join(select(targets, id, covariate), by = "id") |>
    left_join(mapped, by = c("id", "pool")) |>
    left_join(cov_l, by = c("pool", "covariate")) |>
    mutate(raw_f = if_else(n_ref + n_alt >= 5, n_alt / (n_ref + n_alt), NA))
write_csv(select(per_pool, -covariate), paste0("_data/n21-snp-raw-reads-pools", sfx, ".csv"))

per_anchor <- per_pool |>
    group_by(id, side) |>
    summarize(reads = sum(n_ref + n_alt + n_other),
              other = sum(n_other) / reads,
              pools_10 = sum(n_ref + n_alt >= 10),
              raw = mean(raw_f[!is.na(map_f)], na.rm = TRUE),
              mapped = mean(map_f[!is.na(raw_f)], na.rm = TRUE),
              r_raw_map = safe_cor(raw_f, map_f),
              r_map_cov = safe_cor(if_else(is.na(raw_f), NA, map_f), cov),
              r_raw_cov = safe_cor(raw_f, cov), .groups = "drop") |>
    mutate(usable = pools_10 >= 10,
           agrees = !is.na(r_raw_map) & r_raw_map >= 0.7,
           holds = !is.na(r_raw_cov) & sign(r_raw_cov) == sign(r_map_cov) &
               abs(r_raw_cov) >= 2 / 3 * abs(r_map_cov))

#' Best-matching sequence per anchor (share >= 5% of its reads).
best <- calls |>
    group_by(id, side, seq, d_ref, d_alt) |> mutate(tot = sum(n)) |>
    group_by(id, side) |> mutate(share = tot / sum(n)) |> ungroup() |>
    filter(share >= 0.05) |>
    distinct(id, side, seq, d_ref, d_alt, share) |>
    inner_join(per_pool |> transmute(id, side, pool, map_f, cov,
                                     tot = n_ref + n_alt + n_other),
               by = c("id", "side"), relationship = "many-to-many") |>
    left_join(select(calls, id, side, seq, pool, n),
              by = c("id", "side", "seq", "pool")) |>
    filter(tot >= 5) |>
    mutate(f = replace_na(n, 0L) / tot) |>
    group_by(id, side, seq, d_ref, d_alt, share) |>
    summarize(seq_r_map = safe_cor(f, map_f), seq_r_cov = safe_cor(f, cov),
              .groups = "drop") |>
    group_by(id, side) |>
    slice_max(abs(seq_r_map), n = 1, with_ties = FALSE) |> ungroup()

res <- targets |>
    select(id, timing, rank, ref, alt) |>
    crossing(side = c("left", "right")) |>
    left_join(per_anchor, by = c("id", "side")) |>
    left_join(best, by = c("id", "side")) |>
    mutate(usable = replace_na(usable, FALSE))
verdict <- res |>
    group_by(id) |>
    summarize(verdict = {
        g <- (agrees & holds)[usable]
        if (length(g) == 0) "no anchor" else if (all(g)) "holds" else
            if (any(g)) "partly" else "fails"
    })
res <- res |> left_join(verdict, by = "id") |>
    mutate(o = as.integer(if_else(rank == "Dhc1", "11", rank))) |>
    arrange(desc(timing), o, side) |> select(-o)
write_csv(res, paste0("_data/n21-snp-raw-reads", sfx, ".csv"))

out <- paste0("_data/n21-snp-raw-reads", sfx, ".txt")
r2 <- \(x) mutate(x, across(where(is.double), \(v) round(v, 2)))
sink(out)
cat("Raw-read check of the top 21-pool SNPs (`_R/n21-snp-raw-reads.R`,",
    "2026-12-30). Rules in\nthe script header. raw, mapped: mean alt-allele",
    "frequency; r_map_cov, r_raw_cov: r with the\ncovariate over the same",
    "pools; other: reads matching neither allele.\n\n")
res |> select(timing, rank, snp = id, side, reads, other, pools_10, raw, mapped,
              r_raw_map, r_map_cov, r_raw_cov, verdict) |> r2() |>
    as.data.frame() |> print(row.names = FALSE)
if (nrow(no_anchor) > 0) {
    cat("\nNo suitable anchor (candidates failing each rule):\n")
    no_anchor |> select(id, side, why) |> as.data.frame() |>
        print(row.names = FALSE)
}
cat("\nAnchors that fail or aren't usable: the read sequence whose share best",
    "matches the mapped\nfrequency (d_ref, d_alt: edits to each allele's",
    "stretch)\n")
res |> filter(!is.na(reads), !(usable & agrees & holds)) |>
    select(snp = id, side, share, d_ref, d_alt, seq_r_map, r_map_cov,
           seq_r_cov) |> r2() |> as.data.frame() |> print(row.names = FALSE)
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
cat(read_lines(out), sep = "\n")
