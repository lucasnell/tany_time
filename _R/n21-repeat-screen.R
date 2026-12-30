#'
#' Repeat screen of the top 21-pool SNPs and indels (owner, 2026-12-29).
#' The CONTIG45 ~3.16 Mb SNPs (`logN_snks` ranks 1 and 6) turned out to be
#' in a tandem repeat that the repeat annotation misses
#' (`_data/c45-gap-repeat.txt`). Which other top hits sit in sequence that
#' occurs more than once, so that reads can't be assigned to one copy?
#'
#' Rules, set before running:
#'   - Tested: per covariate, the 50 SNPs with the highest median BF (ties
#'     by z; relative depth >= 0.5), and per set and covariate the 50 top
#'     indels: the SNPs and indels the top-region tables are made from.
#'   - Background: 1,000 random SNPs (relative depth >= 0.5) and 1,000
#'     random indels (500 per set), from the same tables.
#'   - Query: the 201 bp centred on the position. BLASTN (word size 11,
#'     no low-complexity filter, e <= 1e-5) against the whole assembly.
#'   - Copy: a hit other than the query's own place that covers the
#'     position (query base 101) and is >= 100 bp long at >= 90%
#'     identity. 100 bp at 90% is about where a read (<= 150 bp, or ~250
#'     bp merged) could map to either place. Own place: the hit's
#'     subject interval contains the position.
#'   - Repeated: >= 1 copy. Tandem: >= 1 copy within 10 kb on the same
#'     contig. Copy counts are given, so a stricter cutoff can be read off.
#'   - A region (as in the top-region tables) is flagged if its
#'     highest-BF SNP or indel is repeated.
#'   - Excess over background: Fisher's exact test per group (SNPs of a
#'     region aren't independent, so p-values are rough).
#'
#' Inputs: `_data/baypass-bf-n21.rds`, `_data/baypass-snp-depth-n21.rds`,
#' `_data/baypass-bf-indel-n21.rds`, `_data/baypass-n21-top-regions.csv`,
#' `_data/baypass-n21-indel-top-regions.csv`, the assembly.
#' Writes `_data/n21-repeat-screen.txt`, `_data/n21-repeat-screen.csv` (one
#' row per tested SNP or indel), and `_data/n21-repeat-screen-regions.csv`.
#'

library(Biostrings)
library(tidyverse)
set.seed(20261230)
options(width = 130)

out <- "_data/n21-repeat-screen.txt"
half <- 100L
bin <- "/usr/local/ncbi/blast/bin"

# ---- What to test ----
snp <- read_rds("_data/baypass-bf-n21.rds") |>
    mutate(contig = as.character(contig)) |>
    left_join(read_rds("_data/baypass-snp-depth-n21.rds") |>
                  select(sub, contig, pos, rel_depth),
              by = c("sub", "contig", "pos")) |>
    filter(rel_depth >= 0.5) |>
    transmute(type = "SNP", covariate, contig, pos, bf_db, z)
ind <- read_rds("_data/baypass-bf-indel-n21.rds") |>
    transmute(type = set, covariate, contig, pos, bf_db, z)
top <- bind_rows(snp, ind) |>
    group_by(type, covariate) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    slice_head(n = 50) |>
    ungroup() |>
    mutate(group = "top")
rnd <- bind_rows(
    snp |> filter(covariate == "logN_snks") |> slice_sample(n = 1000),
    ind |> filter(covariate == "logN_snks") |> group_by(type) |>
        slice_sample(n = 500) |> ungroup()) |>
    mutate(group = "random", covariate = "random")
stopifnot(nrow(top) == 300, nrow(rnd) == 2000)
test <- bind_rows(top, rnd)
loci <- test |> distinct(contig, pos) |> mutate(id = paste0("q", row_number()))

# ---- BLAST ----
tmp <- tempfile("rep"); dir.create(tmp)
asm <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(asm) <- str_remove(names(asm), "\\s.*$")
len <- setNames(width(asm), names(asm))
loci <- loci |>
    mutate(from = pmax(1L, pos - half), to = pmin(len[contig], pos + half),
           qpos = pos - from + 1L)
q <- DNAStringSet(pmap_chr(select(loci, contig, from, to), \(contig, from, to)
                           as.character(subseq(asm[[contig]], from, to))))
names(q) <- loci$id
writeXStringSet(q, file.path(tmp, "q.fa"))
writeXStringSet(asm, file.path(tmp, "g.fa"))
rm(asm)
invisible(system2(file.path(bin, "makeblastdb"),
                  c("-in", file.path(tmp, "g.fa"), "-dbtype", "nucl", "-out",
                    file.path(tmp, "g")), stdout = FALSE))
hits <- read_tsv(I(system2(
    file.path(bin, "blastn"),
    c("-task", "blastn", "-word_size", "11", "-dust", "no", "-evalue", "1e-5",
      "-perc_identity", "90", "-max_target_seqs", "5000", "-num_threads", "6",
      "-query", file.path(tmp, "q.fa"), "-db", file.path(tmp, "g"),
      "-outfmt", shQuote("6 qseqid sseqid pident length qstart qend sstart send")),
    stdout = TRUE)),
    col_names = c("id", "sseqid", "pident", "length", "qstart", "qend",
                  "s1", "s2"), col_types = "ccdiiiii") |>
    inner_join(loci, by = "id") |>
    mutate(s_from = pmin(s1, s2), s_to = pmax(s1, s2),
           own = sseqid == contig & s_from <= pos & s_to >= pos,
           copy = !own & length >= 100 & pident >= 90 &
               qstart <= qpos & qend >= qpos,
           near = copy & sseqid == contig & abs(s_from - pos) <= 10000)
unlink(tmp, recursive = TRUE)
#' Each query must find its own place (failing means BLAST or coordinates
#' are wrong).
found <- hits |> group_by(id) |> summarize(own = any(own))
stopifnot(mean(loci$id %in% found$id[found$own]) > 0.99)
copies <- hits |>
    group_by(contig, pos) |>
    summarize(copies = sum(copy), tandem = sum(near),
              max_pident = if (any(copy)) max(pident[copy]) else NA_real_,
              .groups = "drop")
res <- test |>
    left_join(copies, by = c("contig", "pos")) |>
    mutate(across(c(copies, tandem), \(v) replace_na(v, 0L)),
           repeated = copies >= 1)
write_csv(res, "_data/n21-repeat-screen.csv")

# ---- Summaries ----
bg <- res |> filter(group == "random") |>
    group_by(type) |>
    summarize(bg_n = n(), bg_rep = sum(repeated), .groups = "drop")
tab <- res |>
    group_by(type, group = covariate) |>
    summarize(n = n(), repeated = sum(repeated), tandem = sum(tandem >= 1),
              copies_5 = sum(copies >= 5), .groups = "drop") |>
    left_join(bg, by = "type") |>
    mutate(pct = 100 * repeated / n,
           p_vs_random = pmap_dbl(list(group, n, repeated, bg_n, bg_rep),
                                  \(g, n, r, bn, br)
                                  if (g == "random") NA_real_ else
                                      fisher.test(rbind(c(r, n - r),
                                                        c(br, bn - br)))$p.value)) |>
    select(type, group, n, repeated, pct, tandem, copies_5, p_vs_random)

reg <- bind_rows(
    read_csv("_data/baypass-n21-top-regions.csv", show_col_types = FALSE) |>
        mutate(type = "SNP"),
    read_csv("_data/baypass-n21-indel-top-regions.csv",
             show_col_types = FALSE) |> mutate(type = set)) |>
    select(type, covariate, rank, contig, from, to, max_bf)
reg <- reg |>
    inner_join(res |> filter(group == "top") |>
                   select(type, covariate, contig, pos, bf_db, z, copies,
                          tandem, max_pident, repeated),
               by = c("type", "covariate", "contig"),
               relationship = "many-to-many") |>
    filter(pos >= from, pos <= to) |>
    group_by(type, covariate, rank, contig, from, to, max_bf) |>
    arrange(desc(bf_db), desc(z), .by_group = TRUE) |>
    summarize(tested = n(), n_repeated = sum(repeated), top_pos = first(pos),
              top_copies = first(copies), top_tandem = first(tandem),
              max_pident = first(max_pident), flagged = first(repeated),
              .groups = "drop")
stopifnot(nrow(reg) == 60)
write_csv(reg, "_data/n21-repeat-screen-regions.csv")

pr <- \(d) print(as.data.frame(d), row.names = FALSE)
sink(out)
cat("Repeat screen of the top 21-pool SNPs and indels",
    "(_R/n21-repeat-screen.R)\n\n")
cat("Copy: BLASTN hit elsewhere covering the position, >= 100 bp at >= 90%",
    "identity (query\n201 bp). Repeated: >= 1 copy; tandem: >= 1 within 10",
    "kb. Rules set before running.\n")
cat("\n== 1. Top 50 per covariate vs. random (p: Fisher's exact test,",
    "rough)\n")
pr(mutate(tab, pct = round(pct, 1), p_vs_random = signif(p_vs_random, 2)))
cat("\n== 2. Top 10 regions per covariate: copies of the region's highest-BF",
    "SNP or indel\n(n_repeated: of the region's tested SNPs or indels)\n")
for (t in c("SNP", "nonhp", "hp")) for (cv in unique(reg$covariate)) {
    cat("\n", t, ", ", cv, "\n", sep = "")
    pr(reg |> filter(type == t, covariate == cv) |> arrange(rank) |>
           mutate(max_bf = round(max_bf, 1), max_pident = round(max_pident, 1)) |>
           select(-type, -covariate))
}
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
cat(read_lines(out), sep = "\n")
