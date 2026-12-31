#'
#' Are the counterparts of g_7011 and g_7012 (CONTIG39 ~3.62 Mb, adult
#' abundance) expressed in females and eggs of other chironomids?
#' Polypedilum vanderplanki (DRP002405) and Chironomus dilutus (SRP153591),
#' whole bodies (owner, 2026-12-30). One library per stage or sex, no
#' replicates: described, not tested.
#'
#' Rules, set before running:
#'   - Counterparts from OrthoFinder (`_data/c39-agam-orthologs.txt`):
#'     Pvan011991 and Cten018468, Cten018469 (g_7011/g_7012); Pvan013115
#'     and Cten013898 (g_7010; for context, it carries no signal).
#'   - C. dilutus reads are counted against C. tentans genes (10,000 reads:
#'     80% match, median 99.2% identical). Diverged genes lose reads in every
#'     library alike, so compare libraries within a gene, not genes.
#'   - Reads are assigned by 25-mers of the coding sequence found in no other
#'     gene and at most once in the genome. Read 1 only.
#'   - Libraries are scaled by the median ratio to the geometric mean over
#'     1,000 random control genes with >= 50 reads in every library.
#'   - Expressed: >= 10 reads. Different between two libraries: >= 4-fold,
#'     >= 50 reads in the higher; the share of controls that pass is shown.
#'   - Library labels are checked with known genes: vitellogenin (female
#'     over male), tektins (sperm tails; male over female), and hemoglobins
#'     (larva over adult male), each by the group's summed scaled reads. If
#'     one isn't >= 4-fold the expected way, that is reported as a doubt.
#'
#' Reads: `_R/chironomid-expr-download.sh`; counts:
#' `_R/chironomid-expr-count.sh`; both in `tany_dir("chironomid-expr")`.
#' Writes `_data/chironomid-expr.{txt,csv}`.
#'
library(tidyverse)
source("_R/data-dir.R")
set.seed(20261230)
options(width = 150)
k <- 25L
dir <- tany_dir("chironomid-expr")
rc <- \(x) chartr("ACGT", "TGCA", stringi::stri_reverse(x))
libs <- tribble(
    ~sp, ~lib, ~run,
    "Pvande", "egg", "DRR024752", "Pvande", "larva", "DRR024753",
    "Pvande", "pupa", "DRR024754", "Pvande", "male", "DRR024755",
    "Pvande", "female", "DRR024756",
    "Ctenta", "larva1", "SRR7522675", "Ctenta", "larva2", "SRR7522676",
    "Ctenta", "larva3", "SRR7522673", "Ctenta", "larva4", "SRR7522674",
    "Ctenta", "pupa", "SRR7522671", "Ctenta", "male", "SRR7522672",
    "Ctenta", "female", "SRR7522670")
targets <- tribble(
    ~gene, ~set,
    "Pvan011991", "g_7011/7012", "Pvan013115", "g_7010",
    "Cten018468", "g_7011/7012", "Cten018469", "g_7011/7012",
    "Cten013898", "g_7010")

#' ---- k-mer tables ====
make_kmers <- function(sp) {
    kf <- file.path(dir, paste0(sp, "-kmers.tsv"))
    if (file.exists(kf)) return(invisible())
    p <- "~/_data/midgenomes"
    cds <- Biostrings::readDNAStringSet(sprintf("%s/cds/%s_cds.fasta.gz", p, sp))
    gene <- str_remove(names(cds), "\\.\\d+(\\s.*)?$")
    cds <- toupper(as.character(cds))
    ann <- names(Biostrings::readAAStringSet(
        sprintf("%s/proteins/%s_proteins.faa.gz", p, sp)))
    mk <- tibble(gene = str_remove(ann, "\\.\\d+\\s.*$"),
                 set = case_when(str_detect(ann, "Vitellogenin-A1") ~ "vitellogenin",
                                 str_detect(ann, "Tektin") ~ "tektin",
                                 str_detect(ann, "Globin CTT") ~ "hemoglobin")) |>
        filter(!is.na(set)) |> distinct()
    tg <- filter(targets, gene %in% !!gene)
    ctl <- tibble(gene = sample(setdiff(unique(gene), c(tg$gene, mk$gene)), 1000),
                  set = "control")
    g <- bind_rows(tg, mk, ctl)
    stopifnot(nrow(tg) == sum(str_starts(targets$gene, str_sub(sp, 1, 4))),
              !anyDuplicated(g$gene), all(g$gene %in% gene))
    use <- which(gene %in% g$gene & nchar(cds) >= k)
    km <- tibble(gene = gene[use], km = map(cds[use], \(s)
        substring(s, 1:(nchar(s) - k + 1), k:nchar(s)))) |>
        unnest(km) |> filter(!str_detect(km, "[^ACGT]")) |> distinct()
    q <- tempfile(); a <- tempfile(); b <- tempfile()
    write_lines(unique(km$km), q)
    write_tsv(tibble(gene, cds), a, col_names = FALSE)
    write_lines(toupper(as.character(Biostrings::readDNAStringSet(
        sprintf("%s/assemblies/%s_assembly.fasta.gz", p, sp)))), b)
    n <- system2("perl", c("-e", shQuote(paste(
        'open F, $ARGV[0]; while (<F>) { chomp; $o = $_; $h{$o} = $o;',
        '$y = reverse $o; $y =~ tr/ACGT/TGCA/; $h{$y} = $o unless exists $h{$y} }',
        'open F, $ARGV[1]; while (<F>) { chomp; ($g, $s) = split /\\t/;',
        'for ($i = 0; $i + 25 <= length $s; $i++) { $x = $h{substr($s, $i, 25)};',
        '$c{$x}{$g} = 1 if defined $x } }',
        'open F, $ARGV[2]; while (<F>) { chomp;',
        'for ($i = 0; $i + 25 <= length; $i++) { $x = $h{substr($_, $i, 25)};',
        '$n{$x}++ if defined $x } }',
        'print "$_\\t", scalar(keys %{$c{$_}}), "\\t", $n{$_} + 0, "\\n" for keys %c')),
        q, a, b), stdout = TRUE) |> I() |>
        read_tsv(col_names = c("km", "n_gene", "n_genome"), col_types = "cii")
    km <- km |> inner_join(n, by = "km") |> filter(n_gene == 1, n_genome <= 1)
    g |> left_join(count(km, gene, name = "positions"), by = "gene") |>
        mutate(positions = replace_na(positions, 0L)) |>
        write_tsv(file.path(dir, paste0(sp, "-genes.tsv")))
    bind_rows(select(km, km, gene), transmute(km, km = rc(km), gene)) |>
        distinct(km, .keep_all = TRUE) |> write_tsv(kf, col_names = FALSE)
}
invisible(parallel::mclapply(c("Pvande", "Ctenta"), make_kmers, mc.cores = 2,
                             mc.set.seed = FALSE))
stopifnot(all(file.exists(file.path(dir, c("Pvande-kmers.tsv", "Ctenta-kmers.tsv")))))
if ("--kmers-only" %in% commandArgs(TRUE)) quit()

#' ---- counts ====
libs <- libs |> mutate(reads = file.path(dir, "reads", paste0(run, "_1.fastq.gz")),
                       out = file.path(dir, paste0(run, ".tsv")))
todo <- which(!file.exists(libs$out))
stopifnot(all(file.exists(libs$reads[todo])))
invisible(parallel::mclapply(todo, \(i) system2(
    "bash", c("_R/chironomid-expr-count.sh",
              shQuote(file.path(dir, paste0(libs$sp[i], "-kmers.tsv"))),
              shQuote(libs$reads[i]), shQuote(libs$out[i]))),
    mc.cores = 4, mc.preschedule = FALSE))
stopifnot(all(file.exists(libs$out)))
cnt <- pmap(libs, \(sp, lib, out, ...) read_tsv(
    out, col_names = c("gene", "n"), col_types = "ci", comment = "") |>
        mutate(sp = sp, lib = lib)) |> list_rbind()

#' ---- scaling and output ====
out <- "_data/chironomid-expr.txt"
sink(out)
cat("Counterparts of the CONTIG39 ~3.62 Mb genes in two other chironomids",
    "(`_R/chironomid-expr.R`, 2026-12-30)\nOne whole-body library per stage or",
    "sex: not a test. Rules in the script header.\n")
all <- map(c("Pvande", "Ctenta"), \(s) {
    l <- libs$lib[libs$sp == s]
    g <- read_tsv(file.path(dir, paste0(s, "-genes.tsv")), show_col_types = FALSE)
    m <- g |> left_join(cnt |> filter(sp == s, !str_starts(gene, "#")) |>
                            select(gene, lib, n) |>
                            pivot_wider(names_from = lib, values_from = n), by = "gene")
    r <- as.matrix(m[, l]); r[is.na(r)] <- 0
    use <- m$set == "control" & rowSums(r >= 50) == length(l)
    lg <- log(r[use, ])
    sf <- exp(apply(lg - rowMeans(lg), 2, median))
    z <- sweep(r, 2, sf, "/")
    ctl <- m$set == "control" & m$positions >= 100
    pct <- apply(z / m$positions, 2, \(v) 100 * map_dbl(v, \(a) mean(v[ctl] < a)))
    diff4 <- \(a, b) (z[, a] + 1) / (z[, b] + 1) >= 4 & r[, a] >= 50
    cat("\n==== ", c(Pvande = "Polypedilum vanderplanki",
                     Ctenta = "Chironomus dilutus (C. tentans genes)")[[s]], "\n\n", sep = "")
    tot <- cnt |> filter(sp == s, gene == "#total")
    cat("Million reads:", paste(tot$lib, round(tot$n / 1e6, 1), collapse = ", "),
        "\nReads assigned to controls (thousands):",
        paste(l, round(colSums(r[m$set == "control", ]) / 1e3), collapse = ", "),
        "\nScale factors:", paste(l, round(sf, 2), collapse = ", "),
        "\nControls used for scaling:", sum(use), "\n")
    i <- which(m$set %in% c("g_7011/7012", "g_7010"))
    show <- \(x, d) bind_cols(m[i, c("gene", "set", "positions")],
                              as_tibble(round(x[i, , drop = FALSE], d))) |>
        as.data.frame() |> print(row.names = FALSE)
    cat("\nReads:\n"); show(r, 0)
    cat("\nScaled reads:\n"); show(z, 1)
    cat("\nPercentile among controls (reads per position):\n"); show(pct, 0)
    lv <- if (s == "Pvande") "larva" else "larva4"
    prs <- list(c("female", "male"), c("male", "female"), c("male", lv), c(lv, "male"),
                c("female", lv), c(lv, "female"))
    if (s == "Pvande") prs <- c(prs, list(c("egg", "female"), c("female", "egg")))
    cat("\n>= 4-fold higher in the first (>= 50 reads); % of controls that pass:\n")
    map(prs, \(p) {
        d <- diff4(p[1], p[2])
        as_tibble(c(list(first = p[1], second = p[2]),
                    set_names(as.list(ifelse(d[i], "yes", "-")), m$gene[i]),
                    list(controls = sprintf("%.0f%%", 100 * mean(d[ctl])))))
    }) |> list_rbind() |> as.data.frame() |> print(row.names = FALSE)
    cat("\nLabel checks (summed scaled reads):\n")
    map(list(c("vitellogenin", "female", "male"), c("tektin", "male", "female"),
             c("hemoglobin", lv, "male")), \(p) {
        v <- colSums(z[m$set == p[1], , drop = FALSE])
        bind_cols(tibble(marker = p[1], genes = sum(m$set == p[1]),
                         expected = paste(p[2], ">", p[3]),
                         fold = round((v[[p[2]]] + 1) / (v[[p[3]]] + 1), 1),
                         ok = fold >= 4), as_tibble(as.list(round(v))))
    }) |> list_rbind() |> as.data.frame() |> print(row.names = FALSE)
    colnames(z) <- paste0("scaled_", l)
    bind_cols(species = s, m[, c("gene", "set", "positions")], as_tibble(r),
              as_tibble(round(z, 2)))
}) |> list_rbind()
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
write_csv(all, "_data/chironomid-expr.csv", na = "")
