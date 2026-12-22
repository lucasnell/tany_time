#'
#' Is the Dhc1 SNP (CONTIG39:4,267,464) linked to an insertion, sequence
#' absent from the reference that mapping can't see? Owner's request,
#' 2026-12-19, after `_data/dhc1-unmasked.txt` found no filtered SNP,
#' short indel, or deletion that could drive it.
#'
#' Reads: pairs with a reference 31-mer of CONTIG39:4,265,900-4,269,100
#' (W1, the SNP +/- ~1.6 kb) or 4,272,500-4,273,700 (W2, the +5.6 kb SNP
#' cluster), from each SN pool's trimmed reads
#' (`_R/dhc1-insertion-reads.sh` → `tany_dir("dhc1-reads")`).
#'
#' Each read is oriented to the reference by its 31-mer hits and placed
#' by its main diagonal (reference position - read position, the most
#' common over its hits). Rules, set before running:
#'   - Anchored read: >= 10 31-mer hits on its main diagonal.
#'   - Clipped end: >= 40 bp at either end with no reference hit on any
#'     diagonal and > 15% mismatches against the reference continuing on
#'     the read's diagonal (so clusters of SNPs don't count). Breakpoint:
#'     the reference coordinate of the last placed base next to the clip;
#'     only breakpoints inside the windows. Reads are placed against
#'     each window +/- 600 bp, so reads crossing an edge aren't clipped.
#'   - Junction: a breakpoint with >= 10 clipped reads in total across
#'     pools and clipped reads in >= 3 pools (to exclude chimeras and
#'     errors). Per pool, junction share = clipped reads at it / (clipped
#'     + anchored reads spanning it with >= 40 bp each side).
#'   - Orphan pair: one mate anchored at >= 400 bp from both window edges,
#'     the other mate with no hit. Per 200-bp bin of the anchored mate's
#'     start, per pool: orphan share = orphan pairs / pairs with that
#'     mate anchored there.
#'   - Linked: |r| >= 0.73 between a pool-level share and the focal SNP's
#'     frequency (mapped, `_data/dhc1-haplotype-pools.csv`), with >= 14
#'     pools; 0.73 is the genome-wide 99th percentile of |r| for SNPs 1-20
#'     kb apart (`_data/dhc1-haplotype.txt`).
#'   - Small indels: reads with hits on a second diagonal (>= 5 hits,
#'     shift of 1-30 bp), as a check against `_data/dhc1-region.txt`;
#'     r over pools with >= 5 reads spanning the indel (>= 14 needed).
#'
#' Writes `_data/dhc1-insertion.txt`.
#'

#' Locus: `_R/locus-settings.R` (default the Dhc1 SNP; set `locus_name`
#' before sourcing for another; outputs then `_data/<name>-...`).
library(Biostrings)
library(tidyverse)
source("_R/data-dir.R")
source("_R/locus-settings.R")

out <- L$out("insertion")
ctg <- L$ctg
snp_pos <- L$pos
k <- 31L
r_cut <- 0.73
wins <- L$wins
#' Pools: `L$ins_pools`. Focal SNP frequency per pool: from the locus's
#' haplotype check (17 SN pools), or, with `L$ins_tag` set, from those
#' BayPass inputs (mapped counts; the allele BayPass calls alt).
pools <- read_lines(L$ins_pools)
if (is.na(L$ins_tag)) {
    f0 <- read_csv(L$out("haplotype-pools", "csv"), show_col_types = FALSE) |>
        select(pool, f0 = focal_freq)
} else {
    f0 <- local({
        tmp <- tempfile()
        untar(tany_dir("baypass-inputs",
                       sprintf("baypass-inputs_%s_3.tar.gz", L$ins_tag)),
              exdir = tmp)
        d <- file.path(tmp, paste0("baypass-inputs_", L$ins_tag))
        x <- map(1:3, \(s) {
            det <- read_table(file.path(d, paste0("tany.snpdet.sub", s)),
                              col_names = c("contig", "pos", "ref", "alt"),
                              col_types = "cdcc")
            i <- which(det$contig == ctg & det$pos == snp_pos)
            if (length(i) == 0) return(NULL)
            g <- as.matrix(data.table::fread(
                file.path(d, paste0("tany.genobaypass.sub", s)),
                header = FALSE))[i, ]
            a <- g[seq(2, length(g), 2)]
            a / (a + g[seq(1, length(g), 2)])
        }) |> compact()
        unlink(tmp, recursive = TRUE)
        stopifnot(length(x) == 1, length(x[[1]]) == length(pools))
        tibble(pool = pools, f0 = x[[1]])
    })
}

asm <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(asm) <- str_remove(names(asm), "\\s.*$")
cseq <- asm[[ctg]]
rm(asm)

#' Reference 31-mer index (forward strand): k-mer -> position of its
#' first base. k-mers occurring twice in the windows are dropped.
#' Indexed over each window +/- `ext` bp, so reads and mates reaching
#' past a window's edge still place (reads were collected from the
#' windows only).
ext <- 600L
ref_km <- imap(wins, \(w, nm) {
    w <- w + c(-ext, ext)
    r <- as.character(subseq(cseq, w[1], w[2]))
    tibble(km = substring(r, 1:(nchar(r) - k + 1), k:nchar(r)),
           pos = w[1] + 0:(nchar(r) - k), win = nm)
}) |>
    list_rbind() |>
    filter(!str_detect(km, "N")) |>
    add_count(km) |>
    filter(n == 1) |>
    select(-n)
rc <- \(x) as.character(reverseComplement(DNAStringSet(x)))
km_rc <- rc(ref_km$km)

#' Place one read: orientation, main diagonal, hits, clips, indel shift.
place <- function(s) {
    n <- nchar(s) - k + 1
    if (n < 1) return(NULL)
    kms <- substring(s, 1:n, k:(n + k - 1))
    fw <- match(kms, ref_km$km)
    rv <- match(kms, km_rc)
    if (sum(!is.na(rv)) > sum(!is.na(fw))) {
        s <- rc(s)
        kms <- substring(s, 1:n, k:(n + k - 1))
        fw <- match(kms, ref_km$km)
    }
    hit <- which(!is.na(fw))
    if (length(hit) == 0) return(tibble(hits = 0L))
    diag <- ref_km$pos[fw[hit]] - hit
    tb <- sort(table(diag), decreasing = TRUE)
    d1 <- as.integer(names(tb)[1])
    on1 <- hit[diag == d1]
    other <- setdiff(seq_along(diag), which(diag == d1))
    #' Second diagonal (>= 5 hits, 1-30 bp away): a small indel. shift =
    #' diagonal right of it - diagonal left of it (> 0: bases missing from
    #' the read, a deletion; < 0: an insertion); shift_pos = last
    #' reference base before it.
    shift <- NA_integer_; shift_pos <- NA_integer_
    use <- diag == d1
    if (length(tb) > 1 && tb[2] >= 5) {
        d2 <- as.integer(names(tb)[2])
        if (abs(d2 - d1) >= 1 && abs(d2 - d1) <= 30) {
            use <- diag %in% c(d1, d2)
            h1 <- hit[diag == d1]; h2 <- hit[diag == d2]
            if (max(h1) < min(h2)) {
                shift <- d2 - d1; shift_pos <- max(h1) + k - 1 + d1
            } else if (max(h2) < min(h1)) {
                shift <- d1 - d2; shift_pos <- max(h2) + k - 1 + d2
            }
        }
    }
    len <- nchar(s)
    first <- min(on1); last <- max(on1)
    #' Clip lengths: bases before the first / after the last base covered
    #' by any hit (any diagonal).
    left_clip <- min(hit) - 1
    right_clip <- len - (max(hit) + k - 1)
    rp <- ref_km$pos[fw[hit[use]]]
    #' A clipped end that matches the reference on the read's diagonal
    #' with <= 15% mismatches is SNPs (several within 31 bp remove all
    #' hits), not foreign sequence: not counted as clipped.
    near_ref <- function(seg, from) {
        if (from < 1 || from + nchar(seg) - 1 > length(cseq)) return(FALSE)
        r <- as.character(subseq(cseq, from, from + nchar(seg) - 1))
        mean(strsplit(seg, "")[[1]] != strsplit(r, "")[[1]]) <= 0.15
    }
    if (left_clip >= 40 &&
        near_ref(substr(s, 1, left_clip), min(rp) - left_clip)) left_clip <- 0
    if (right_clip >= 40 &&
        near_ref(substr(s, len - right_clip + 1, len), max(rp) + k))
        right_clip <- 0
    tibble(hits = length(on1), start = min(rp), end = max(rp) + k - 1L,
           win = ref_km$win[fw[on1[1]]],
           left_clip = left_clip, right_clip = right_clip,
           left_bp = if (left_clip >= 40) min(rp) else NA_integer_,
           right_bp = if (right_clip >= 40) max(rp) + k - 1L else NA_integer_,
           shift = shift, shift_pos = shift_pos)
}

reads <- map(pools, \(p) {
    f <- tany_dir(paste0(L$name, "-reads"), paste0(p, ".tsv.gz"))
    stopifnot(file.exists(f))
    x <- read_tsv(f, col_names = c("n1", "s1", "n2", "s2"),
                  col_types = "cccc") |>
        filter(str_detect(s1, "^[ACGTN]+$"), str_detect(s2, "^[ACGTN]+$"))
    #' Pairing check: same read name up to the first space.
    stopifnot(all(str_remove(x$n1, "\\s.*") == str_remove(x$n2, "\\s.*")))
    x <- x |> mutate(pair = row_number())
    bind_rows(
        x |> transmute(pair, mate = 1L, s = s1),
        x |> transmute(pair, mate = 2L, s = s2)) |>
        mutate(pl = map(s, place)) |>
        select(-s) |>
        unnest(pl) |>
        mutate(pool = p)
}) |>
    list_rbind()

anch <- reads |> filter(hits >= 10)

# ---- Junctions ----
clips <- bind_rows(
    anch |> filter(!is.na(left_bp)) |> transmute(pool, bp = left_bp,
                                                 side = "left"),
    anch |> filter(!is.na(right_bp)) |> transmute(pool, bp = right_bp,
                                                  side = "right"))
junc <- clips |>
    group_by(bp, side) |>
    summarize(clipped = n(), n_pools = n_distinct(pool), .groups = "drop") |>
    filter(clipped >= 10, n_pools >= 3,
           map_lgl(bp, \(b) any(map_lgl(wins, \(w) b >= w[1] & b <= w[2]))))
junc_share <- junc |>
    pmap(\(bp, side, clipped, n_pools) {
        span <- anch |>
            filter(start <= bp - 40, end >= bp + 40) |>
            count(pool, name = "spanning")
        clp <- clips |> filter(bp == !!bp, side == !!side) |>
            count(pool, name = "clipped")
        tibble(pool = pools) |>
            left_join(span, by = "pool") |>
            left_join(clp, by = "pool") |>
            mutate(across(c(spanning, clipped), \(v) replace_na(v, 0L)),
                   share = clipped / (clipped + spanning), bp = bp,
                   side = side)
    }) |>
    list_rbind() |>
    left_join(f0, by = "pool")
junc_r <- junc_share |>
    group_by(bp, side) |>
    summarize(total_clipped = sum(clipped), pools_with = sum(clipped > 0),
              mean_share = mean(share, na.rm = TRUE),
              r = {
                  ok <- is.finite(share)
                  if (sum(ok) >= 14 && sd(share[ok]) > 0)
                      cor(share[ok], f0[ok]) else NA_real_
              }, .groups = "drop") |>
    mutate(dist = bp - snp_pos, linked = !is.na(r) & abs(r) >= r_cut)

# ---- Orphan pairs ----
inner <- \(pos, win) map2_lgl(pos, win, \(p, w) {
    ww <- wins[[w]]
    p >= ww[1] + 400 && p <= ww[2] - 400
})
pairs <- reads |>
    select(pool, pair, mate, hits, start, win) |>
    group_by(pool, pair) |>
    filter(n() == 2) |>
    ungroup()
anc_mates <- pairs |>
    filter(hits >= 10) |>
    filter(inner(start, win))
partner <- pairs |> select(pool, pair, mate, p_hits = hits) |>
    mutate(mate = 3L - mate)
orph <- anc_mates |>
    left_join(partner, by = c("pool", "pair", "mate")) |>
    mutate(orphan = p_hits == 0, bin = floor(start / 200) * 200) |>
    group_by(pool, bin) |>
    summarize(n = n(), orphans = sum(orphan), .groups = "drop") |>
    mutate(share = orphans / n) |>
    left_join(f0, by = "pool")
orph_r <- orph |>
    group_by(bin) |>
    summarize(pools = n(), pairs = sum(n), orphans = sum(orphans),
              mean_share = sum(orphans) / sum(n),
              r = if (n() >= 14 && sd(share) > 0) cor(share, f0) else NA_real_,
              .groups = "drop") |>
    mutate(dist = bin - snp_pos, linked = !is.na(r) & abs(r) >= r_cut)

# ---- Small indels ----
ind <- anch |>
    filter(!is.na(shift)) |>
    count(shift_pos, shift, name = "reads") |>
    filter(reads >= 10)
ind_r <- ind |>
    pmap(\(shift_pos, shift, reads) {
        span <- anch |> filter(start <= shift_pos - 20, end >= shift_pos + 20) |>
            count(pool, name = "spanning")
        hit <- anch |> filter(shift_pos == !!shift_pos, shift == !!shift) |>
            count(pool, name = "with")
        x <- tibble(pool = pools) |> left_join(span, by = "pool") |>
            left_join(hit, by = "pool") |>
            mutate(across(c(spanning, with), \(v) replace_na(v, 0L)),
                   share = with / pmax(spanning, 1)) |>
            left_join(f0, by = "pool")
        tibble(shift_pos = shift_pos, shift = shift, reads = reads,
               mean_share = mean(x$share),
               r = {
                   ok <- x$spanning >= 5
                   if (sum(ok) >= 14 && sd(x$share[ok]) > 0)
                       cor(x$share[ok], x$f0[ok]) else NA_real_
               })
    }) |>
    list_rbind() |>
    mutate(dist = shift_pos - snp_pos, linked = !is.na(r) & abs(r) >= r_cut)

# ============================================================================*
# ---- Write ----
# ============================================================================*

fmt <- \(x) mutate(x, across(where(\(v) is.double(v) && any(v != round(v),
                                                           na.rm = TRUE)),
                             \(v) signif(v, 3)))
show <- function(x, n = Inf) {
    if (nrow(x) == 0) cat("  (none)\n") else
        x |> slice_head(n = n) |> fmt() |> as.data.frame() |>
        print(row.names = FALSE)
}
sink(out)
cat("Insertion check at ", L$label, " (focal SNP ", ctg, ":", snp_pos,
    "; `_R/dhc1-insertion.R`, locus ", L$name, ").\n",
    "Post hoc. Read pairs with a reference 31-mer of ",
    paste(names(wins), map_chr(wins, \(w) paste(w, collapse = "-")),
          collapse = " or "),
    "; ", length(pools), " pools.\nRules in the script header.\n", sep = "")
cat("\nReads per pool (mates with >= 10 hits on their main diagonal):\n")
anch |>
    count(pool, win) |>
    pivot_wider(names_from = win, values_from = n) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nAnchored reads with a clipped end (>= 40 bp): ",
    sum(!is.na(anch$left_bp) | !is.na(anch$right_bp)), " of ", nrow(anch),
    ".\n", sep = "")

cat("\n== Junctions (>= 10 clipped reads, >= 3 pools)\n\n")
show(junc_r |> arrange(desc(abs(r))))

cat("\n== Orphan pairs by 200-bp bin of the anchored mate\n\n")
cat("Overall orphan share: ",
    sprintf("%.3f", sum(orph$orphans) / sum(orph$n)), ".\n", sep = "")
show(orph_r |> arrange(bin))

cat("\n== Small indels (second diagonal, >= 10 reads)\n\n")
show(ind_r |> arrange(desc(abs(r))))
sink()
cat(readLines(out), sep = "\n")
