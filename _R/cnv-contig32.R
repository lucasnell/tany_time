#'
#' Closer look at the one copy-number candidate (owner, 2026-12-02;
#' exploratory): CONTIG32:1,001,000-1,003,000, two 1-kb windows whose read
#' depth tracks logN_lag1 across the 17 SN pools (q 0.079 against Efron's
#' empirical null; `_data/cnv-depth-screen.txt`).
#'
#'   1. Fine-scale depth: per pool, mean depth in 100-bp bins over
#'      CONTIG32:985,000-1,020,000 (`04-bam-cov` bedGraphs), divided by the
#'      pool's median 1-kb window depth (`_data/cnv-windows/`). Where the
#'      association starts and stops (breakpoints of a deletion or
#'      duplication) shows as the bins whose depth correlates with
#'      logN_lag1. Also the share of each bin with zero depth.
#'   2. Copy number: the region's depth relative to its flanks, per pool,
#'      vs. logN_lag1 (a deletion at frequency f lowers relative depth to
#'      1 - f; a duplication raises it). Also in the 18 spatial pools.
#'   3. Context: genes and annotated repeats within 15 kb; GC and AT-run
#'      content of the region; BLAST (blastn) of the 3 kb around it against
#'      the T. gracilentus assembly (a second copy elsewhere, a paralog,
#'      would let reads move between copies) and the other assemblies.
#'   4. The nanopore individual: its SNP calls in the region (a homozygous
#'      deletion would show no calls and, if the assembly lacked it, none
#'      would be expected either; only a weak check).
#'
#' Writes `_data/cnv-contig32.txt` and `_plots/cnv-contig32.pdf`.
#'

library(tidyverse)
library(seqinr)
count <- dplyr::count

source("_R/data-dir.R")

out_file <- "_data/cnv-contig32.txt"
sink(out_file, split = TRUE)

ctg <- "CONTIG32"
lo <- 985000L
hi <- 1020000L
reg_lo <- 1001000L
reg_hi <- 1003000L
bin <- 100L
time_pools <- read_lines("_bash/samples/time-pools.txt")
space_pools <- read_lines("_bash/samples/space-pools.txt")
cov_df <- read_csv("_data/baypass-covariates.csv", col_types = cols())



# =============================================================================*
# ---- 1. fine-scale depth ----
# =============================================================================*


#' Pool's median 1-kb window depth over kept windows, as in
#' `_R/cnv-depth-screen.R` (windows with >= 0.25 median normalized depth
#' aren't recomputed here; the median over all windows with reads is close).
pool_median <- function(p) {
    x <- read_rds(file.path("_data/cnv-windows", paste0(p, ".rds")))
    median(x$depth)
}
bins_of <- function(p) {
    b <- data.table::fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' '$1 == \"%s\" && $3 > %d && $2 < %d'",
                                         tany_dir("bam-cov", paste0(p, "_bwa_cov.bed.gz")),
                                         ctg, lo, hi),
                           col.names = c("contig", "s", "e", "d"))
    pos <- unlist(map2(pmax(b$s, lo), pmin(b$e, hi), \(a, z) if (z > a) a:(z - 1) else integer(0)))
    dd <- rep(b$d, pmax(0, pmin(b$e, hi) - pmax(b$s, lo)))
    tibble(pos = pos, d = dd) |>
        mutate(bin = (pos %/% bin) * bin) |>
        group_by(bin) |>
        summarize(depth = mean(d), zero = mean(d == 0), .groups = "drop") |>
        right_join(tibble(bin = seq(lo, hi - bin, by = bin)), by = "bin") |>
        mutate(depth = replace_na(depth, 0), zero = replace_na(zero, 1),
               pool = p, rel = depth / pool_median(p))
}
fine <- map(c(time_pools, space_pools), bins_of) |> list_rbind()
ft <- fine |>
    filter(pool %in% time_pools) |>
    left_join(cov_df |> select(pool, logN_lag1, hm_logN_6, logN), by = "pool")

bin_r <- ft |>
    group_by(bin) |>
    summarize(med_rel = median(rel), zero = mean(zero),
              r_lag1 = suppressWarnings(cor(log2(rel + 0.01), logN_lag1)),
              .groups = "drop")
cat("== 1. 100-bp bins, ", ctg, ":", lo, "-", hi, " (17 SN pools): median",
    " relative depth, share of bases with zero depth, and r of log2 relative",
    " depth with logN_lag1\n", sep = "")
cat("Bins with |r| >= 0.6 (the region is", reg_lo, "-", reg_hi, "):\n")
bin_r |>
    filter(abs(r_lag1) >= 0.6) |>
    mutate(across(c(med_rel, zero, r_lag1), \(x) round(x, 2))) |>
    as.data.frame() |>
    print()
cat("Summary by stretch:\n")
bin_r |>
    mutate(stretch = case_when(bin < reg_lo - 5000 ~ "left flank (> 5 kb out)",
                               bin < reg_lo ~ "left, within 5 kb",
                               bin < reg_hi ~ "region",
                               bin < reg_hi + 5000 ~ "right, within 5 kb",
                               TRUE ~ "right flank (> 5 kb out)")) |>
    group_by(stretch) |>
    summarize(bins = n(), med_rel = round(median(med_rel), 2),
              zero = round(mean(zero), 3),
              median_r = round(median(r_lag1, na.rm = TRUE), 2),
              max_abs_r = round(max(abs(r_lag1), na.rm = TRUE), 2),
              .groups = "drop") |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 2. copy number ----
# =============================================================================*


cn <- fine |>
    mutate(where = case_when(bin >= reg_lo & bin < reg_hi ~ "region",
                             bin < reg_lo - 2000 | bin >= reg_hi + 2000 ~ "flank",
                             TRUE ~ "gap")) |>
    filter(where != "gap") |>
    group_by(pool, where) |>
    summarize(depth = mean(depth), .groups = "drop") |>
    pivot_wider(names_from = where, values_from = depth) |>
    mutate(ratio = region / flank, set = ifelse(pool %in% time_pools, "SN", "2019")) |>
    left_join(cov_df |> select(pool, logN_lag1), by = "pool")
cat("\n== 2. Region depth / flank depth (flanks: > 2 kb either side within",
    lo, "-", hi, ")\n")
cn |>
    arrange(set, logN_lag1) |>
    mutate(across(c(region, flank, ratio, logN_lag1), \(x) round(x, 2))) |>
    select(set, pool, logN_lag1, region, flank, ratio) |>
    as.data.frame() |>
    print()
x <- cn |> filter(set == "SN")
cat("SN pools: r of ratio with logN_lag1", round(cor(x$ratio, x$logN_lag1), 2),
    "; ratio range", paste(round(range(x$ratio), 2), collapse = "-"), "\n")
cat("2019 pools: ratio range", paste(round(range(cn$ratio[cn$set == "2019"]), 2),
                                     collapse = "-"), "\n")



# =============================================================================*
# ---- 3. context ----
# =============================================================================*


asm <- read.fasta("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz",
                  seqtype = "DNA", as.string = TRUE, forceDNAtolower = FALSE)
s <- toupper(substr(asm[[ctg]][[1]], reg_lo - 500, reg_hi + 500))
rm(asm)
v <- strsplit(s, "")[[1]]
runs <- rle(v %in% c("A", "T"))
cat("\n== 3. Context. ", ctg, ":", reg_lo - 500, "-", reg_hi + 500, ": GC ",
    round(mean(v %in% c("G", "C")), 3), "; longest A/T-only run ",
    max(runs$lengths[runs$values]), " bp; N ", sum(v == "N"), "\n", sep = "")
tx <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz", comment = "#",
               col_types = "ccciicccc",
               col_names = c("contig", "source", "type", "start", "end",
                             "score", "strand", "phase", "attributes")) |>
    filter(contig == ctg, type == "transcript", end >= reg_lo - 15000,
           start <= reg_hi + 15000) |>
    mutate(transcript = str_match(attributes, "ID=([^;]+)")[, 2])
ann <- read_lines("~/_data/midgenomes/go-terms/Tgraci_go-terms.tsv")[-1] |>
    str_split("\t") |>
    map(\(x) tibble(transcript = x[[1]],
                    desc = paste(unique(str_remove(x[startsWith(x, "description:")],
                                                   "^description:")), collapse = "; "))) |>
    list_rbind()
cat("Transcripts within 15 kb:\n")
tx |>
    left_join(ann, by = "transcript") |>
    transmute(transcript, start, end, strand, desc = str_trunc(desc, 70)) |>
    as.data.frame() |>
    print()
reps <- read_tsv("~/_data/midgenomes/repeats/Tgraci_repeats/Tgraci_repeats_locs.gff3",
                 comment = "#", col_types = "cccii-c-c",
                 col_names = c("contig", "source", "type", "start", "end",
                               "strand", "target")) |>
    filter(contig == ctg, end >= reg_lo - 2000, start <= reg_hi + 2000)
cat("Annotated repeats within 2 kb:", nrow(reps), "\n")
if (nrow(reps) > 0) print(as.data.frame(reps |> select(start, end, target)))

tmp <- tempfile()
dir.create(tmp)
q_file <- file.path(tmp, "q.fa")
write.fasta(list(s), "region", q_file)
asms <- list.files("~/_data/midgenomes/assemblies", "_assembly\\.fasta\\.gz$",
                   full.names = TRUE)
hits <- map(asms, \(f) {
    code <- str_remove(basename(f), "_assembly\\.fasta\\.gz$")
    fa <- file.path(tmp, paste0(code, ".fa"))
    system2("sh", c("-c", shQuote(paste("gzip -dc", shQuote(path.expand(f)), ">",
                                        shQuote(fa)))))
    system2("makeblastdb", c("-in", fa, "-dbtype", "nucl", "-out",
                             file.path(tmp, code)), stdout = FALSE)
    out <- system2("blastn", c("-query", q_file, "-db", file.path(tmp, code),
                               "-outfmt", shQuote("6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"),
                               "-evalue", "1e-10", "-max_target_seqs", "20",
                               "-dust", "no", "-soft_masking", "false"),
                   stdout = TRUE)
    file.remove(fa)
    if (length(out) == 0) return(NULL)
    read_tsv(I(out), col_names = c("query", "subject", "pident", "length", "qstart",
                                   "qend", "sstart", "send", "evalue", "bitscore"),
             col_types = "ccdiiiiidd") |>
        mutate(assembly = code, .before = 1)
}) |>
    list_rbind()
cat("\nBLAST of the 3 kb (e <= 1e-10), hits >= 100 bp, best 10 by bit score:\n")
hits |>
    filter(length >= 100) |>
    mutate(self = assembly == "Tgraci" & subject == ctg &
               abs(pmin(sstart, send) - (reg_lo - 500)) < 3500) |>
    slice_max(bitscore, n = 10, with_ties = FALSE) |>
    select(assembly, subject, pident, length, qstart, qend, sstart, self) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 4. nanopore individual ----
# =============================================================================*


vcf <- read_tsv(tany_dir("ont", "ont_variants_dorado-0.9.6_sup.vcf.gz"),
                comment = "#", col_types = "cicccdcccc",
                col_names = c("contig", "pos", "id", "ref", "alt", "qual",
                              "filter", "info", "format", "sample")) |>
    filter(contig == ctg, pos >= reg_lo - 5000, pos <= reg_hi + 5000) |>
    mutate(gt = str_extract(sample, "^[^:]+"),
           in_region = pos >= reg_lo & pos < reg_hi)
cat("\n== 4. Nanopore SNP and indel calls within 5 kb (QUAL >= 30):\n")
vcf |>
    filter(qual >= 30) |>
    count(in_region, gt) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)

dir.create("_plots", showWarnings = FALSE)
pdf("_plots/cnv-contig32.pdf", width = 9, height = 7)
print(ft |>
          ggplot(aes(bin / 1000, rel, group = pool, color = logN_lag1)) +
          geom_line(alpha = 0.7) +
          annotate("rect", xmin = reg_lo / 1000, xmax = reg_hi / 1000,
                   ymin = -Inf, ymax = Inf, alpha = 0.1) +
          scale_color_viridis_c() +
          scale_y_continuous(trans = "log2") +
          labs(x = paste(ctg, "position (kb)"), y = "Depth / pool median (100-bp bins)") +
          theme_classic())
print(bin_r |>
          ggplot(aes(bin / 1000, r_lag1)) +
          geom_line() +
          annotate("rect", xmin = reg_lo / 1000, xmax = reg_hi / 1000,
                   ymin = -Inf, ymax = Inf, alpha = 0.1) +
          labs(x = paste(ctg, "position (kb)"), y = "r of log2 depth with logN_lag1") +
          theme_classic())
print(cn |>
          filter(set == "SN") |>
          ggplot(aes(logN_lag1, ratio)) +
          geom_point() +
          labs(y = "Region depth / flank depth") +
          theme_classic())
invisible(dev.off())
