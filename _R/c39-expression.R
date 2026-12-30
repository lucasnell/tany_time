#'
#' Are the CONTIG39 ~3.62 Mb genes (g_7010-7012, CRAL-TRIO; top 21-pool
#' region for adult abundance) expressed in adults, juveniles, or both?
#' (owner, 2026-12-30.) One RNA-seq library per stage and no replicates, so
#' differences are described, not tested. The adults are all males (owner,
#' 2026-12-30), whole bodies: nothing here speaks to females or eggs.
#'
#' Rules, set before running:
#'   - Genes: every T. gracilentus gene whose best fly hit is CG3823
#'     (`_data/sexsel-orthologs.csv`, 19 genes), and 1,000 random other
#'     genes as controls.
#'   - Reads are assigned by 31-mers of the coding sequence that occur in no
#'     other gene's CDS and at most once in the genome (0 = spans an exon
#'     junction), so the copies can't be confused.
#'   - Rate: reads per 1,000 such 31-mer positions per million reads.
#'     Stages are put on one scale by the median ratio over controls with
#'     >= 50 reads in both.
#'   - Expressed: >= 10 reads. Percentile: among all controls, per stage.
#'   - Stage-biased: >= 4-fold (|log2| >= 2) with >= 50 reads in the higher
#'     stage; the share of controls passing that is shown for scale.
#'
#' Runs `_R/c39-expression.sh` (R1 reads; counts cached in
#' `tany_dir("c39-expression")`). Writes `_data/c39-expression.{txt,csv}`.
#'
library(tidyverse)
source("_R/data-dir.R")
set.seed(20261230)
options(width = 150)
k <- 31L
dir <- tany_dir("c39-expression")
dir.create(dir, showWarnings = FALSE)
kf <- file.path(dir, "kmers.tsv")
nf <- file.path(dir, "genes.tsv")
rc <- \(x) chartr("ACGT", "TGCA", stringi::stri_reverse(x))

if (!file.exists(kf)) {
    cds <- Biostrings::readDNAStringSet(
        "~/_data/midgenomes/cds/Tgraci_cds.fasta.gz")
    tx <- str_remove(names(cds), "\\s.*$")
    cds <- toupper(as.character(cds))
    g <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#", col_names = FALSE,
                  col_types = "ccciicccc") |>
        transmute(tx = str_extract(X9, "(?<=ID=)[^;]+"),
                  gene = str_extract(X9, "(?<=geneID=)[^;]+"))
    gene <- g$gene[match(tx, g$tx)]
    stopifnot(!anyNA(gene))
    fam <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE) |>
        filter(dmel_gene == "CG3823") |> pull(tg_gene) |> unique()
    stopifnot(length(fam) == 19)
    ctl <- sample(setdiff(unique(gene), fam), 1000)
    kmers <- \(s) if (nchar(s) < k) character() else
        substring(s, 1:(nchar(s) - k + 1), k:nchar(s))
    use <- which(gene %in% c(fam, ctl))
    km <- tibble(gene = gene[use], km = map(cds[use], kmers)) |>
        unnest(km) |> filter(!str_detect(km, "[^ACGT]")) |> distinct()
    #' Count each in all CDS (genes holding it) and in the genome, either
    #' strand, with one Perl pass over both.
    q <- tempfile(); a <- tempfile(); b <- tempfile()
    write_lines(unique(km$km), q)
    write_tsv(tibble(gene, cds), a, col_names = FALSE)
    asm <- Biostrings::readDNAStringSet(
        "~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
    write_lines(toupper(as.character(asm)), b)
    n <- system2("perl", c("-e", shQuote(paste(
        'open F, $ARGV[0]; while (<F>) { chomp; $o = $_; $h{$o} = $o;',
        '$y = reverse $o; $y =~ tr/ACGT/TGCA/; $h{$y} = $o unless exists $h{$y} }',
        'open F, $ARGV[1]; while (<F>) { chomp; ($g, $s) = split /\\t/;',
        'for ($i = 0; $i + 31 <= length $s; $i++) { $x = $h{substr($s, $i, 31)};',
        '$c{$x}{$g} = 1 if defined $x } }',
        'open F, $ARGV[2]; while (<F>) { chomp;',
        'for ($i = 0; $i + 31 <= length; $i++) { $x = $h{substr($_, $i, 31)};',
        '$n{$x}++ if defined $x } }',
        'print "$_\\t", scalar(keys %{$c{$_}}), "\\t", $n{$_} + 0, "\\n" for keys %c')),
        q, a, b), stdout = TRUE) |> I() |>
        read_tsv(col_names = c("km", "n_gene", "n_genome"), col_types = "cii")
    km <- km |> inner_join(n, by = "km") |> filter(n_gene == 1, n_genome <= 1)
    tibble(gene = c(fam, ctl), set = rep(c("family", "control"), c(19, 1000))) |>
        left_join(count(km, gene, name = "positions"), by = "gene") |>
        mutate(positions = replace_na(positions, 0L)) |> write_tsv(nf)
    bind_rows(select(km, km, gene), transmute(km, km = rc(km), gene)) |>
        distinct(km, .keep_all = TRUE) |> write_tsv(kf, col_names = FALSE)
}
samples <- c(adult = "TanyAdult_S1", juvenile = "TanyJuven_S2")
cf <- file.path(dir, paste0(samples, ".tsv"))
invisible(parallel::mclapply(which(!file.exists(cf)), \(i) system2(
    "bash", c("_R/c39-expression.sh", shQuote(kf), samples[i], shQuote(cf[i])))
    , mc.cores = 2))
stopifnot(all(file.exists(cf)))

cnt <- map2(cf, names(samples), \(f, s) read_tsv(
    f, col_names = c("gene", "n"), col_types = "ci", comment = "") |>
        mutate(stage = s)) |> list_rbind()
tot <- cnt |> filter(gene == "#total") |> select(stage, n) |> deframe()
x <- read_tsv(nf, show_col_types = FALSE) |>
    left_join(cnt |> filter(!str_starts(gene, "#")) |>
                  pivot_wider(names_from = stage, values_from = n), by = "gene") |>
    mutate(across(c(adult, juvenile), \(v) replace_na(v, 0L))) |>
    filter(positions >= 100) |>
    mutate(rate_a = adult / positions * 1e9 / tot[["adult"]],
           rate_j = juvenile / positions * 1e9 / tot[["juvenile"]])
ctl <- filter(x, set == "control")
sf <- with(filter(ctl, adult >= 50, juvenile >= 50), median(rate_a / rate_j))
x <- x |>
    mutate(rate_j = rate_j * sf,
           log2_aj = log2((rate_a + 0.01) / (rate_j + 0.01)),
           pct_a = 100 * map_dbl(rate_a, \(v) mean(ctl$adult / ctl$positions * 1e9 /
                                                      tot[["adult"]] < v)),
           pct_j = 100 * map_dbl(rate_j / sf, \(v) mean(ctl$rate_j < v)),
           bias = case_when(pmax(adult, juvenile) < 10 ~ "not expressed",
                            log2_aj >= 2 & adult >= 50 ~ "adult",
                            log2_aj <= -2 & juvenile >= 50 ~ "juvenile",
                            TRUE ~ "no strong bias"))
write_csv(x, "_data/c39-expression.csv")
sh <- \(b) sprintf("%.0f%%", 100 * mean(x$bias[x$set == "control"] == b))
out <- "_data/c39-expression.txt"
sink(out)
cat("Expression of the CG3823-related CRAL-TRIO genes, adult vs. juvenile",
    "RNA-seq\n(`_R/c39-expression.R`, 2026-12-30). One library per stage: not",
    "a test. Rules in the header.\n\n")
cat("R1 reads: adult ", format(tot[["adult"]], big.mark = ","), ", juvenile ",
    format(tot[["juvenile"]], big.mark = ","), "; juvenile rates scaled by ",
    round(sf, 2), " (", nrow(ctl), " controls).\n", sep = "")
cat("rate: reads per kb of unique positions per million; pct: percentile",
    "among controls.\nCONTIG39 ~3.62 Mb region: g_7010, g_7011, g_7012.\n\n")
x |> filter(set == "family") |>
    transmute(gene, positions, adult, juvenile, rate_a = round(rate_a, 2),
              rate_j = round(rate_j, 2), pct_a = round(pct_a), pct_j = round(pct_j),
              log2_aj = round(log2_aj, 1), bias,
              region = if_else(str_detect(gene, "_g_701[0-2]$"), "<-", "")) |>
    arrange(gene) |> as.data.frame() |> print(row.names = FALSE)
cat("\nControls: adult-biased ", sh("adult"), ", juvenile-biased ",
    sh("juvenile"), ", no strong bias ", sh("no strong bias"),
    ", not expressed ", sh("not expressed"), ".\n", sep = "")
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
cat(read_lines(out), sep = "\n")
