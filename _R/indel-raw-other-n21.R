#'
#' Follow-up of the 21-pool raw-read check (`_R/indel-raw-reads.R`,
#' `pool_set <- "n21"`; 2026-12-30). At some anchors the indel allele is
#' hardly ever called (raw-mapped r < 0.5 or NA). Two explanations:
#' the mapped indel is wrong, or it sits on a haplotype with other
#' differences nearby, which the two-allele call puts under "other".
#' Post hoc, chosen after seeing the check.
#'
#' For each such anchor: the sequences (the longer allele's stretch, next
#' to the anchor) that make up >= 5% of its reads over the 21 pools, with
#' the edits to each allele's stretch, and across pools the r of each
#' sequence's share with the mapped indel frequency and with the
#' covariate. A sequence whose share matches the mapped frequency (in
#' level and r) is what freebayes called as the indel.
#'
#' Sources `_R/indel-raw-reads.R` (cached reads, ~3 min). Writes
#' `_data/indel-raw-other-n21.txt` and, for the report page, `.csv` (the
#' sequence per anchor that best matches the mapped frequency).
#'
pool_set <- "n21"
source("_R/indel-raw-reads.R")

bad <- per_anchor |> filter(is.na(r_raw_map) | r_raw_map < 0.5) |>
    select(id, side)
rd <- map(set_names(time_pools),
          \(p) read_rds(file.path(cache_dir, paste0(p, ".rds")))$reads)
seqs <- pmap(bad, \(id, side) {
    a <- anchors[anchors$id == id & anchors$side == side, ]
    lr <- nchar(a$ref_seg); la <- nchar(a$alt_seg); L <- max(lr, la)
    imap(rd, \(r, p) {
        rr <- c(r[grepl(a$anchor, r, fixed = TRUE)],
                revcomp(r[grepl(revcomp(a$anchor), r, fixed = TRUE)]))
        loc <- as.integer(regexpr(a$anchor, rr, fixed = TRUE))
        w <- if (side == "left") {
            substr(rr, loc + anc_len, loc + anc_len + L - 1)
        } else substr(rr, loc - L, loc - 1)
        tibble(pool = p, seq = w[nchar(w) == L])
    }) |> list_rbind() |>
        (\(x) {
            #' The stretch next to the anchor, at each allele's length.
            cut_to <- \(n) if (side == "left") substr(x$seq, 1, n) else
                substr(x$seq, L - n + 1, L)
            x$d_ref <- as.vector(adist(cut_to(lr), a$ref_seg))
            x$d_alt <- as.vector(adist(cut_to(la), a$alt_seg))
            x$id <- a$id
            x$side <- a$side
            x
        })()
}) |> list_rbind()
tot <- seqs |> count(id, side, pool, name = "n_pool")
sh <- seqs |> count(id, side, seq, d_ref, d_alt) |> group_by(id, side) |>
    mutate(share = n / sum(n)) |> ungroup() |> filter(share >= 0.05)
per <- sh |> select(id, side, seq) |> inner_join(tot, by = c("id", "side"),
                                                 relationship = "many-to-many") |>
    left_join(count(seqs, id, side, seq, pool), by = c("id", "side", "seq", "pool")) |>
    mutate(f = replace_na(n, 0L) / n_pool) |> filter(n_pool >= 5) |>
    left_join(mapped, by = c("id", "pool")) |>
    mutate(map_f = ifelse(m_non + m_indel > 0, m_indel / (m_non + m_indel), NA)) |>
    left_join(select(checks, id, covariate), by = "id",
              relationship = "many-to-many") |>
    left_join(cov_df, by = c("pool", "covariate")) |>
    group_by(id, side, seq) |>
    summarize(mapped = mean(map_f, na.rm = TRUE), r_mapped = safe_cor(f, map_f),
              r_cov = safe_cor(f, cov),
              .groups = "drop")
#' Per anchor, the sequence whose share best matches the mapped frequency
#' across pools (highest r; the covariate isn't used to pick it):
sh |> left_join(per, by = c("id", "side", "seq")) |>
    filter(!is.na(r_mapped)) |>
    group_by(id, side) |> slice_max(r_mapped, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(id, side, share, d_ref, d_alt, mapped, r_mapped, r_cov, seq) |>
    write_csv("_data/indel-raw-other-n21.csv")
o <- "_data/indel-raw-other-n21.txt"
sink(o)
cat("Read sequences at anchors where the raw and mapped indel frequencies",
    "disagree\n(`_R/indel-raw-other-n21.R`, 2026-12-30; post hoc). d_ref,",
    "d_alt: edits to each allele.\n")
sh |> left_join(per, by = c("id", "side", "seq")) |>
    left_join(select(checks, id, covariate, why), by = "id",
              relationship = "many-to-many") |>
    mutate(across(where(is.double), \(x) round(x, 2))) |>
    arrange(id, side, desc(share)) |>
    group_by(id, side, covariate, why) |>
    group_walk(\(d, k) {
        cat("\n", k$id, ", ", k$side, " anchor, ", cov_names[[k$covariate]],
            " ", k$why, " (mapped ", d$mapped[1], ")\n", sep = "")
        pr(select(d, share, d_ref, d_alt, r_mapped, r_cov, seq))
    })
sink()
write_lines(str_remove(read_lines(o), "\\s+$"), o)
