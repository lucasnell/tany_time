#'
#' Two checks of the Dhc1 SNP (CONTIG39:4,267,464; `_R/plot-dhc1.R`),
#' owner's request 2026-12-19. Post hoc, after the association was seen.
#'
#' 1. Pool size. Pools from low-abundance generations hold fewer males,
#'    so their frequencies are noisier and a few individuals can
#'    dominate. Does the association with larval abundance (`logN`,
#'    SN trap, the pool's own generation; as in BayPass) survive
#'      a. using only the pools of 40 males, and
#'      b. adding log(males per pool) as a covariate (Freedman–Lane
#'         permutation, as in `_R/kraken-load-check.R`)?
#'    Also: leave-one-pool-out correlations. Frequencies are the mapped
#'    mp075 BayPass input counts; the raw-read counts
#'    (`_data/regions-raw-reads.csv`) are repeated as a check.
#' 2. Coding effect. Is the SNP synonymous or missense, which residue
#'    does it hit, and where is that residue in the protein? The CDS is
#'    rebuilt from `Tgraci_features.gff3.gz` and the assembly and checked
#'    against `Tgraci_proteins.faa`; the protein is aligned (local
#'    BLASTP) to D. melanogaster Dhc1 isoform F (UniProt A0A0B4K648)
#'    and human DNAH5 (Q8TE73), whose UniProt regions (stem, AAA1-6,
#'    stalk) place the residue. UniProt files in `_data/uniprot/`
#'    (downloaded 2026-12-19 from rest.uniprot.org).
#'
#' Writes `_data/dhc1-checks.txt`.
#'

library(Biostrings)
library(tidyverse)
source("_R/data-dir.R")
set.seed(20261219)

out <- "_data/dhc1-checks.txt"
ctg <- "CONTIG39"
snp_pos <- 4267464L
#' SNP 72 bp away whose pool frequencies track the focal SNP's (r = 0.96;
#' `_data/dhc1-haplotype.txt`); its coding effect is reported too.
nb_pos <- 4267536L
pools <- read_lines("_bash/samples/time-pools.txt")
n_perm <- 10000

# ============================================================================*
# ---- 1. Pool size ----
# ============================================================================*

nb_alleles <- NULL
tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
mapped <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    i_nb <- which(det$contig == ctg & det$pos == nb_pos)
    if (length(i_nb) == 1) nb_alleles <<- c(det$ref[i_nb], det$alt[i_nb])
    i <- which(det$contig == ctg & det$pos == snp_pos)
    if (length(i) == 0) return(NULL)
    g <- as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE))[i, ]
    tibble(sub = k, pool = pools, ref = det$ref[i], alt = det$alt[i],
           m_ref = g[seq(1, length(g), 2)], m_alt = g[seq(2, length(g), 2)])
}) |>
    list_rbind()
unlink(tmp, recursive = TRUE)
stopifnot(nrow(mapped) == length(pools))
snp_ref <- mapped$ref[1]
snp_alt <- mapped$alt[1]

raw <- read_csv("_data/regions-raw-reads.csv", show_col_types = FALSE) |>
    filter(contig == ctg, pos == snp_pos, pool %in% pools)
stopifnot(all(raw$ref == snp_ref), all(raw$alt == snp_alt))

qc <- read_csv("_data/pool-qc.csv", show_col_types = FALSE) |>
    filter(set == "time") |>
    distinct(pool, n_haps)
cov <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    select(pool, year, gen, logN)

freqs <- bind_rows(
    mapped |> transmute(pool, source = "mapped", n_ref = m_ref,
                        n_alt = m_alt),
    raw |> transmute(pool, source = paste0("raw_", side), n_ref = r_ref,
                     n_alt = r_alt)) |>
    mutate(depth = n_ref + n_alt, f = n_alt / depth) |>
    filter(depth > 0) |>
    left_join(cov, by = "pool") |>
    left_join(qc, by = "pool") |>
    mutate(n_males = n_haps / 2)
stopifnot(!anyNA(freqs$logN), !anyNA(freqs$n_males))

#' Freedman–Lane permutation test of the slope of y on x given z.
fl_test <- function(y, x, z) {
    n <- length(y)
    Z <- cbind(rep(1, n), z)
    X <- cbind(Z, x)
    red <- lm.fit(Z, y)
    fit_r <- y - red$residuals
    XtXi <- solve(crossprod(X))
    k <- ncol(X)
    c_obs <- (XtXi %*% crossprod(X, y))[k, 1]
    perm <- replicate(n_perm, sample.int(n))
    Ystar <- fit_r + matrix(red$residuals[perm], nrow = n)
    c_perm <- (XtXi %*% crossprod(X, Ystar))[k, ]
    c(b = unname(c_obs),
      p = (1 + sum(abs(c_perm) >= abs(c_obs) - 1e-12)) / (1 + n_perm))
}
#' Permutation p for a Pearson correlation.
perm_r <- function(y, x) {
    r <- cor(y, x)
    rp <- replicate(n_perm, cor(sample(y), x))
    c(r = r, p = (1 + sum(abs(rp) >= abs(r) - 1e-12)) / (1 + n_perm))
}

tests <- freqs |>
    group_by(source) |>
    group_modify(\(g, k) {
        all17 <- perm_r(g$f, g$logN)
        big <- filter(g, n_males == 40)
        b40 <- perm_r(big$f, big$logN)
        fl <- fl_test(g$f, g$logN, log(g$n_males))
        slope_all <- unname(coef(lm(f ~ logN, g))[2])
        tibble(pools = nrow(g), r_all = all17[["r"]], p_all = all17[["p"]],
               slope_all = slope_all,
               pools_40 = nrow(big), r_40 = b40[["r"]], p_40 = b40[["p"]],
               slope_40 = unname(coef(lm(f ~ logN, big))[2]),
               slope_given_males = fl[["b"]], p_given_males = fl[["p"]],
               r_males_logN = cor(log(g$n_males), g$logN),
               r_males_f = cor(log(g$n_males), g$f))
    }) |>
    ungroup()

mp <- freqs |> filter(source == "mapped") |> arrange(logN)
loo <- map_dbl(seq_len(nrow(mp)), \(i) cor(mp$f[-i], mp$logN[-i]))
mp <- mp |> mutate(r_without = loo)

# ============================================================================*
# ---- 2. Coding effect ----
# ============================================================================*

asm <- readDNAStringSet("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz")
names(asm) <- str_remove(names(asm), "\\s.*$")
contig_seq <- asm[[ctg]]
rm(asm)
asm_base <- as.character(subseq(contig_seq, snp_pos, snp_pos))

feat <- read_tsv("~/_data/midgenomes/features/Tgraci_features.gff3.gz",
                 comment = "#", col_names = FALSE, col_types = "ccciicccc") |>
    set_names(c("contig", "src", "type", "start", "end", "score", "strand",
                "phase", "attr")) |>
    filter(contig == ctg, type == "CDS",
           str_detect(attr, "g7240\\.t1|anno2\\.g7581\\.t1")) |>
    mutate(tx = str_extract(attr, "CONTIG39-_anno[12]\\.g[0-9]+\\.t1"))
stopifnot(!anyNA(feat$tx))

prot <- readAAStringSet("~/_data/_tany-time/blast/Tgraci_proteins.faa")
names(prot) <- str_remove(names(prot), "\\s.*$")

blosum <- get(data("BLOSUM62", package = "Biostrings", envir = environment()))
uni <- c(fly = "A0A0B4K648", human = "Q8TE73")
human_regions <- read_tsv("_data/uniprot/Q8TE73.tsv", show_col_types = FALSE) |>
    pull(Region) |>
    str_match_all("REGION (\\d+)\\.\\.(\\d+); /note=\"([^\"]+)\"") |>
    pluck(1)
human_regions <- tibble(start = as.integer(human_regions[, 2]),
                        end = as.integer(human_regions[, 3]),
                        region = human_regions[, 4])

#' Residue in the UniProt protein `acc` aligned to residue `i` of `query`,
#' from local BLASTP (pwalign isn't installed): the highest-scoring HSP
#' covering residue i, with a window of the two aligned sequences.
map_residue <- function(query, acc, i, flank = 10) {
    qf <- tempfile(fileext = ".faa")
    writeXStringSet(AAStringSet(c(q = as.character(query))), qf)
    hsp <- system2("/usr/local/ncbi/blast/bin/blastp",
                   c("-query", qf, "-subject",
                     file.path("_data/uniprot", paste0(acc, ".fasta")),
                     "-outfmt", shQuote("6 qstart qend sstart send pident bitscore qseq sseq"),
                     "-evalue", "1e-5"),
                   stdout = TRUE)
    unlink(qf)
    hsp <- read_tsv(I(hsp), col_names = c("qstart", "qend", "sstart", "send",
                                          "pident", "bits", "qseq", "sseq"),
                    col_types = "iiiiddcc") |>
        filter(qstart <= i, qend >= i) |>
        slice_max(bits, n = 1, with_ties = FALSE)
    if (nrow(hsp) == 0) return(tibble(target_pos = NA_integer_))
    q <- strsplit(hsp$qseq, "")[[1]]
    t <- strsplit(hsp$sseq, "")[[1]]
    qi <- hsp$qstart - 1 + cumsum(q != "-")
    ti <- hsp$sstart - 1 + cumsum(t != "-")
    col <- which(qi == i & q != "-")
    w <- max(1, col - flank):min(length(q), col + flank)
    tibble(target_pos = if (t[col] == "-") NA_integer_ else ti[col],
           target_aa = t[col],
           hsp_range = sprintf("q %d-%d / s %d-%d", hsp$qstart, hsp$qend,
                         hsp$sstart, hsp$send),
           hsp_identity = hsp$pident,
           query_window = paste(q[w], collapse = ""),
           target_window = paste(t[w], collapse = ""))
}

codon_effect <- function(snp_pos, snp_ref, snp_alt) feat |>
    group_by(tx) |>
    group_modify(\(g, k) {
        strand <- unique(g$strand)
        stopifnot(length(strand) == 1)
        g <- arrange(g, start)
        pieces <- map2(g$start, g$end, \(s, e) subseq(contig_seq, s, e))
        cds <- do.call(xscat, pieces)
        #' Genomic position -> CDS position (1-based, + strand order).
        gpos <- unlist(map2(g$start, g$end, seq))
        j <- which(gpos == snp_pos)
        stopifnot(length(j) == 1)
        if (strand == "-") {
            cds <- reverseComplement(cds)
            j <- length(gpos) - j + 1
        }
        aa <- as.character(translate(cds, if.fuzzy.codon = "X"))
        p_ref <- as.character(prot[[k$tx]])
        match_faa <- str_remove(aa, "\\*$") == str_remove(p_ref, "\\*$")
        codon_i <- (j - 1) %/% 3 + 1
        pos_in_codon <- (j - 1) %% 3 + 1
        codon <- as.character(subseq(cds, 3 * codon_i - 2, 3 * codon_i))
        comp <- \(b) if (strand == "-") as.character(
            reverseComplement(DNAString(b))) else b
        #' BayPass ref/alt are not the assembly's alleles (the assembly
        #' may carry either), so both codons are built by substitution.
        stopifnot(substr(codon, pos_in_codon, pos_in_codon) %in%
                      c(comp(snp_ref), comp(snp_alt)))
        codon_alt <- codon
        substr(codon_alt, pos_in_codon, pos_in_codon) <- comp(snp_alt)
        substr(codon, pos_in_codon, pos_in_codon) <- comp(snp_ref)
        aa_ref <- as.character(translate(DNAString(codon)))
        aa_alt <- as.character(translate(DNAString(codon_alt)))
        tibble(strand = strand, cds_bp = length(cds),
               protein_aa = nchar(str_remove(aa, "\\*$")),
               matches_proteins_faa = match_faa, cds_pos = j,
               codon_number = codon_i, pos_in_codon = pos_in_codon,
               codon_ref = codon, codon_alt = codon_alt,
               aa_ref = aa_ref, aa_alt = aa_alt,
               blosum62 = blosum[aa_ref, aa_alt],
               protein = aa)
    }) |>
    ungroup()
coding <- codon_effect(snp_pos, snp_ref, snp_alt)
stopifnot(length(nb_alleles) == 2)
coding_nb <- codon_effect(nb_pos, nb_alleles[1], nb_alleles[2])

#' Both annotations give the same protein? Map from the first.
same_protein <- n_distinct(coding$protein) == 1
q_prot <- AAString(str_remove(coding$protein[1], "\\*$"))
res_i <- coding$codon_number[1]
maps <- imap(uni, \(a, nm) map_residue(q_prot, a, res_i) |>
                 mutate(target = nm, .before = 1)) |>
    list_rbind()
maps_nb <- imap(uni, \(a, nm) map_residue(q_prot, a,
                                          coding_nb$codon_number[1]) |>
                    mutate(target = nm, .before = 1)) |>
    list_rbind()
h_pos <- maps$target_pos[maps$target == "human"]
h_region <- human_regions |> filter(start <= h_pos, end >= h_pos) |>
    pull(region)
if (length(h_region) == 0) {
    prev <- human_regions |> filter(end < h_pos) |> slice_max(end)
    nxt <- human_regions |> filter(start > h_pos) |> slice_min(start)
    h_region <- sprintf("between %s (ends %d) and %s (starts %d)",
                        prev$region, prev$end, nxt$region, nxt$start)
}

# ============================================================================*
# ---- Write ----
# ============================================================================*

fmt <- \(x) mutate(x, across(where(\(v) is.double(v) && any(v != round(v))),
                               \(v) signif(v, 3)))
sink(out)
cat("Checks of the Dhc1 SNP, CONTIG39:4,267,464 (`_R/dhc1-checks.R`, ",
    "2026-12-19).\nPost hoc. Alleles: ref ", snp_ref, ", alt ", snp_alt,
    " (BayPass labels; the assembly carries ", asm_base, ").\n",
    "Frequency = alt allele.\n",
    "Covariate: logN = log(1 + N), SN trap, pool's own generation ",
    "(as in BayPass).\n",
    "Permutation p from ", n_perm, " permutations.\n", sep = "")
cat("\n== 1. Pool size\n\n")
cat("Pools (mapped counts, mp075), by logN:\n")
mp |>
    select(pool, year, gen, n_males, logN, depth, f, r_without) |>
    fmt() |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nr_without: Pearson r of f with logN with that pool left out",
    " (all 17: ", sprintf("%.3f", cor(mp$f, mp$logN)), ").\n", sep = "")
cat("\nTests by count source (mapped; raw reads by anchor side):\n")
cat("  r_all, p_all: Pearson r and permutation p, all pools.\n",
    "  r_40, p_40: the same in pools of 40 males only.\n",
    "  slope_given_males, p_given_males: slope of f on logN with ",
    "log(males) as a covariate\n  (Freedman–Lane). ",
    "r_males_logN, r_males_f: r of log(males) with logN and with f.\n\n",
    sep = "")
tests |>
    fmt() |>
    pivot_longer(-source, names_to = "stat") |>
    pivot_wider(names_from = source) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\n== 2. Coding effect\n\n")
coding |>
    select(-protein) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nThe two annotations give the same protein: ", same_protein,
    " (they differ in length, 4,651 vs. 4,663 aa; same codon change)\n",
    sep = "")
cat("\nAligned residue (local BLASTP HSP covering it) for T. gracilentus ",
    "residue ", res_i, " (anno1):\n", sep = "")
maps |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nHuman DNAH5 region at residue ", h_pos, ": ", h_region, "\n",
    "(UniProt Q8TE73 regions, by similarity: ",
    paste(sprintf("%s %d-%d", human_regions$region, human_regions$start,
                  human_regions$end), collapse = "; "), ")\n", sep = "")

cat("\n== 3. The SNP 72 bp away (CONTIG39:", nb_pos, "; BayPass ref ",
    nb_alleles[1], ", alt ", nb_alleles[2], ")\n\n", sep = "")
coding_nb |>
    select(tx, cds_pos, codon_number, pos_in_codon, codon_ref, codon_alt,
           aa_ref, aa_alt, blosum62) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\n")
maps_nb |>
    as.data.frame() |>
    print(row.names = FALSE)
sink()
cat(readLines(out), sep = "\n")
