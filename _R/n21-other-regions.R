#'
#' Do any top-10 adult- or larval-abundance regions besides CONTIG39
#' ~3.62 Mb pass every check of the 21-pool scan (owner's question,
#' 2026-12-31)? Joins the repeat screen (all SNPs in `targets` passed),
#' raw-read verdicts, and linkage results, and adds SNPs and indels >= 20 dB
#' within 5 kb. The 5 kb and 20 dB are descriptive, not a preset rule.
#' Writes `_data/n21-other-regions.txt`.
#'
library(tidyverse)
source("_R/data-dir.R")
source("_R/n21-top-snps.R")
options(width = 170)
verd <- read_lines("_data/n21-snp-raw-reads.txt") |>
    str_match("(CONTIG\\d+:\\d+)\\s+(left|right).*\\s(holds|partly|fails)$")
verd <- tibble(id = verd[, 2], raw = verd[, 4]) |> filter(!is.na(id)) |>
    distinct()
stopifnot(!anyDuplicated(verd$id), setequal(verd$id, targets$id))
hap <- read_csv("_data/n21-haplotypes.csv", show_col_types = FALSE) |>
    transmute(covariate, id = paste0(contig, ":", pos), linked, linked_bf20,
              link = call, bf = round(bf_db, 1))
d <- load_n21()
f <- d$a / d$n
snp_bf <- read_rds("_data/baypass-bf-n21.rds") |> filter(bf_db >= 20) |>
    transmute(covariate, contig = as.character(contig), pos, bf_db)
ind <- map(c("nonhp", "hp"), \(s) {
    p <- tany_dir("indels", paste0("indels-mp075n21-", s))
    g <- as.matrix(data.table::fread(paste0(p, ".genobaypass"), header = FALSE))
    det <- data.table::fread(paste0(p, ".details"), header = "auto")
    names(det)[1:2] <- c("contig", "pos")
    stopifnot(nrow(det) == nrow(g))
    e <- seq(2, ncol(g), 2)
    list(det = tibble(set = s, contig = det$contig, pos = as.integer(det$pos)),
         f = g[, e] / (g[, e] + g[, e - 1]))
})
idet <- map(ind, "det") |> list_rbind(); fi <- do.call(rbind, map(ind, "f"))
ibf <- read_rds("_data/baypass-bf-indel-n21.rds") |> filter(bf_db >= 20) |>
    mutate(contig = as.character(contig))
near <- pmap(targets, \(covariate, contig, pos, id, ...) {
    v <- f[which(d$snps$contig == contig & d$snps$pos == pos), ]
    s <- filter(snp_bf, .data$covariate == .env$covariate, .data$contig == .env$contig,
                abs(.data$pos - .env$pos) <= 5000, .data$pos != .env$pos)
    i <- filter(ibf, .data$covariate == .env$covariate, .data$contig == .env$contig,
                abs(.data$pos - .env$pos) <= 5000)
    ri <- map_dbl(i$pos, \(p) {
        k <- which(idet$contig == contig & idet$pos == p)
        max(abs(map_dbl(k, \(j) safe_cor(fi[j, ], v))), na.rm = TRUE)
    })
    rs <- map_dbl(s$pos, \(p) abs(safe_cor(
        f[which(d$snps$contig == contig & d$snps$pos == p), ], v)))
    tibble(id, snps20 = nrow(s), indels20 = nrow(i),
           detail = paste(c(sprintf("S%+d(%.0f dB, r %.2f)", s$pos - pos, s$bf_db, rs) |> head(4),
                            sprintf("I%+d(%.0f dB, r %.2f)", i$pos - pos, i$bf_db, ri)),
                          collapse = "; "))
}) |> list_rbind()
x <- targets |> select(timing, rank, id, covariate) |>
    left_join(hap, by = c("covariate", "id")) |> left_join(verd, by = "id") |>
    left_join(near, by = "id") |> select(-covariate)
out <- "_data/n21-other-regions.txt"
sink(out)
cat("All checks together, 21-pool top-10 SNPs that passed the repeat screen, plus Dhc1",
    "\n(`_R/n21-other-regions.R`). raw: raw-read verdict; link: linkage call; snps20, indels20:",
    "\nothers >= 20 dB within 5 kb; detail: offset in bp (BF, |r| with the top SNP; SNPs: first 4).\n\n")
x |> select(-detail) |> as.data.frame() |> print(row.names = FALSE)
cat("\n")
x |> filter(detail != "") |> with(cat(paste0(id, ": ", detail), sep = "\n"))
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)

#' ---- does one pool drive the correlation? ====
loo <- pmap(targets, \(timing, rank, contig, pos, id, covariate, ...) {
    v <- f[which(d$snps$contig == contig & d$snps$pos == pos), ]
    cv <- covs[[covariate]]
    r <- map_dbl(seq_along(v), \(i) safe_cor(v[-i], cv[-i]))
    k <- which.min(abs(r))
    tibble(timing, rank, id, weakest_r = r[k], r = safe_cor(v, cv), pool = pools[k],
           abund_pctl = round(100 * mean(cv <= cv[k], na.rm = TRUE)))
}) |> list_rbind() |> mutate(across(where(is.numeric), \(z) round(z, 2)))
sink(out, append = TRUE)
cat("\nLeave one pool out: r of frequency with the covariate, and the weakest r after",
    "\ndropping one pool (which pool; percentile of its abundance).\n\n")
loo |> relocate(r, .before = weakest_r) |> as.data.frame() |> print(row.names = FALSE)

#' Codon change of the CONTIG44 ~10.85 Mb SNPs (g_3345, Patched-related;
#' minus strand, its last exon runs to 10,849,320).
cds <- Biostrings::readDNAStringSet("~/_data/midgenomes/cds/Tgraci_cds.fasta.gz")
s <- toupper(as.character(cds[str_detect(names(cds), "^CONTIG44-_anno1\\.g3404\\.t1")]))
stopifnot(length(s) == 1, nchar(s) %% 3 == 0)
comp <- \(b) chartr("ACGT", "TGCA", b)
cat("\nCodon changes in g_3345 (Patched-related), 3'-end exon:\n")
walk(c(10849538, 10849541, 10850214), \(p) {
    sn <- d$snps |> filter(contig == "CONTIG44", pos == p)
    i <- nchar(s) - (p - 10849320)
    #' The inputs' "ref" isn't always the assembly's allele.
    al <- comp(c(sn$ref, sn$alt))
    stopifnot(substr(s, i, i) %in% al)
    st <- 3 * ((i - 1) %/% 3) + 1
    cod <- substr(s, st, st + 2)
    new <- cod
    substr(new, i - st + 1, i - st + 1) <- setdiff(al, substr(s, i, i))
    aa <- \(z) Biostrings::GENETIC_CODE[[z]]
    cat("  ", p, ": codon ", (st + 2) / 3, " of ", nchar(s) / 3, ", ", cod, " > ",
        new, ", ", aa(cod), " > ", aa(new), "\n", sep = "")
})
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
