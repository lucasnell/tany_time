#'
#' Are the CONTIG45 ~3.163-3.164 Mb SNPs in a local tandem repeat?
#' (2026-12-29.) `_R/c45-gap-blast.R` counted only copies outside the
#' 34.3-kb gene-free stretch, so repeats within it were missed; the indel
#' raw-read check (`TODO.md`, 2026-12-16) had placed 3,164,341-3,164,371
#' in a ~180-bp tandem repeat. BLASTN of the 201 bp centred on each SNP
#' (no low-complexity filter) against CONTIG45:3,151,900-3,186,178.
#' Writes `_data/c45-gap-repeat.txt`.
#'
library(Biostrings)
library(tidyverse)
gap <- c(3151900L, 3186178L)
snps <- c(3163085L, 3164371L)
a <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(a) <- str_remove(names(a), "\\s.*$")
s <- a[["CONTIG45"]]
d <- tempfile(); dir.create(d)
writeXStringSet(DNAStringSet(setNames(as.character(
    Views(s, start = snps - 100L, end = snps + 100L)), snps)), file.path(d, "q.fa"))
writeXStringSet(DNAStringSet(c(gap = as.character(subseq(s, gap[1], gap[2])))),
                file.path(d, "s.fa"))
h <- read_tsv(I(system2("/usr/local/ncbi/blast/bin/blastn",
    c("-query", file.path(d, "q.fa"), "-subject", file.path(d, "s.fa"),
      "-dust", "no", "-evalue", "1e-10", "-outfmt",
      shQuote("6 qseqid pident length qstart qend sstart send")), stdout = TRUE)),
    col_names = c("snp", "pident", "length", "qstart", "qend", "s1", "s2"),
    col_types = "idiiiii") |>
    mutate(from = pmin(s1, s2) + gap[1] - 1L, to = pmax(s1, s2) + gap[1] - 1L,
           self = from <= snp & to >= snp, covers_snp = qstart <= 101 & qend >= 101)
unlink(d, recursive = TRUE)
out <- "_data/c45-gap-repeat.txt"
sink(out)
cat("Copies of the 201 bp around each CONTIG45 SNP within the stretch",
    "(`_R/c45-gap-repeat.R`, 2026-12-29)\n\n")
h |> filter(!self) |> group_by(snp) |>
    summarize(other_copies = n(), covering_snp = sum(covers_snp),
              pident_min = min(pident), pident_max = max(pident),
              median_spacing = median(diff(sort(from[covers_snp]))),
              from = min(from), to = max(to)) |>
    as.data.frame() |> print(row.names = FALSE)
sink()
cat(read_lines(out), sep = "\n")
