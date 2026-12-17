#'
#' How often would the genes nearest the 10 top `logN_larval1` regions
#' include as many neural or cytoskeletal genes as observed, by chance?
#' (Owner, 2026-12-17.) The categories were named after seeing these 10
#' genes, so the probabilities here are optimistic: they don't count the
#' other categories that could have been noticed instead.
#'
#' Regions and genes as in `_R/baypass-env-summary.R` and
#' `_R/baypass-env-top-genes.R`: mp075, `logN` (= `logN_larval1`), median
#' BF over 10 runs, SNPs with median relative depth >= 0.5; the 50
#' highest-BF SNPs (ties by z) merged within 1,000 bp; the 10 regions with
#' the highest BF; genes overlapping a region, or the nearest within 10 kb
#' (all tied nearest).
#'
#' Sets (`_R/neurocyto-design.md`, section 3): FlyBase FB2026_03 GO
#' annotations (no `NOT`, no `ND`), extended to ancestors with GO.db,
#' mapped to T. gracilentus genes through one-way best hits
#' (`_data/sexsel-orthologs.csv`), UniProt to FBgn with FlyBase's table,
#' falling back to the current FlyBase symbol where the UniProt entry
#' isn't in it (rule applied to every gene). Neural: nervous system
#' development (GO:0007399) or synapse (GO:0045202). Cytoskeletal:
#' cytoskeleton organization (GO:0007010) or microtubule-based process
#' (GO:0007017). Control: RNA splicing (GO:0008380).
#'
#' Two nulls, both counting the top-10 regions whose genes include a set
#' gene:
#'   1. Random genes: 10 genes drawn at random from all annotated genes
#'      (hypergeometric). Ignores that top regions favour genes with
#'      more SNPs (long genes, which neural genes often are).
#'   2. Circular permutation: the SNP statistics (BF and z together) are
#'      shifted along the genome (contigs in order, subsamples stacked)
#'      by a random offset, and the top 10 regions and their genes are
#'      found again. Keeps linkage, SNP density, and which genes have
#'      many SNPs. 2,000 permutations.
#'
#' Writes `_data/top10-category-check.txt`.
#'

#' GO.db first: it attaches AnnotationDbi and S4Vectors, whose `select`,
#' `rename`, and `first` would otherwise mask dplyr's.
suppressPackageStartupMessages({
    library(GO.db)
    library(tidyverse)
})
options(width = 120)
set.seed(20261217)
n_perm <- 2000
out_txt <- "_data/top10-category-check.txt"
gene_flank <- 10000

# ---- gene sets ----

gaf <- read_tsv("~/_data/flybase/gene_association_fb_2026_03.gaf.gz",
                comment = "!", col_names = FALSE, quote = "",
                col_types = cols(.default = "c")) |>
    transmute(fbgn = X2, qual = X4, go = X5, ev = X7) |>
    filter(!str_detect(qual, "NOT"), ev != "ND") |>
    distinct(fbgn, go)
fb_lines <- read_lines("~/_data/flybase/fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz")
fb_lines <- fb_lines[!str_starts(fb_lines, "#") & fb_lines != ""]
uni <- read_tsv(I(fb_lines), col_names = FALSE, col_select = 1:6,
                col_types = cols(.default = "c"), quote = "") |>
    set_names(c("sym", "org", "fbgn", "na", "nap", "uniprot")) |>
    filter(org == "Dmel")
by_uni <- uni |> filter(!is.na(uniprot)) |> distinct(uniprot, fbgn)
#' Current symbols: FlyBase synonym table (current symbol per FBgn).
syn_lines <- read_lines("~/_data/flybase/fb_synonym_fb_2026_03.tsv.gz")
syn_lines <- syn_lines[!str_starts(syn_lines, "#") & syn_lines != ""]
by_sym <- read_tsv(I(syn_lines), col_names = FALSE, col_select = 1:3,
                   col_types = cols(.default = "c"), quote = "") |>
    set_names(c("fbgn", "org", "sym")) |>
    filter(org == "Dmel", str_starts(fbgn, "FBgn")) |>
    distinct(sym, fbgn) |>
    group_by(sym) |>
    filter(n() == 1) |>
    ungroup()
orth <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE) |>
    left_join(by_uni, by = "uniprot", relationship = "many-to-many") |>
    arrange(tg_gene, fbgn) |>
    distinct(tg_gene, .keep_all = TRUE) |>
    left_join(rename(by_sym, fbgn_sym = fbgn), by = c("dmel_gene" = "sym")) |>
    mutate(via = case_when(!is.na(fbgn) ~ "uniprot",
                           !is.na(fbgn_sym) ~ "symbol", TRUE ~ "none"),
           fbgn = coalesce(fbgn, fbgn_sym)) |>
    select(tg_gene, dmel_gene, fbgn, via)

anc <- c(as.list(GOBPANCESTOR), as.list(GOCCANCESTOR), as.list(GOMFANCESTOR))
in_term <- function(t) {
    gaf |>
        filter(go == t | map_lgl(go, \(g) t %in% anc[[g]])) |>
        pull(fbgn) |>
        unique()
}
terms <- c(nsdev = "GO:0007399", synapse = "GO:0045202",
           cytoorg = "GO:0007010", mtproc = "GO:0007017",
           splicing = "GO:0008380")
fb_sets <- map(terms, in_term)
fb_sets <- list(neural = union(fb_sets$nsdev, fb_sets$synapse),
                cyto = union(fb_sets$cytoorg, fb_sets$mtproc),
                control = fb_sets$splicing)
fb_sets$neural_or_cyto <- union(fb_sets$neural, fb_sets$cyto)
set_names_v <- names(fb_sets)
annot <- orth |> filter(fbgn %in% gaf$fbgn)
memb <- map(fb_sets, \(s) annot$tg_gene[annot$fbgn %in% s])

# ---- genes and SNPs ----

gff <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#",
                col_names = c("contig", "source", "type", "start", "end",
                              "score", "strand", "phase", "attributes"),
                col_types = "ccciicccc") |>
    filter(type == "transcript") |>
    mutate(tg_gene = str_match(attributes, "geneID=([^;]+)")[, 2]) |>
    group_by(contig, tg_gene) |>
    summarize(start = min(start), end = max(end), .groups = "drop")
genes_by_ctg <- split(gff, gff$contig)

depth <- read_rds("_data/baypass-snp-depth.rds") |>
    filter(tag == "mp075") |>
    select(sub, contig, pos, rel_depth)
snps <- read_rds("_data/baypass-bf.rds") |>
    filter(tag == "mp075", covariate == "logN") |>
    mutate(contig = as.character(contig)) |>
    left_join(depth, by = c("sub", "contig", "pos")) |>
    filter(rel_depth >= 0.5) |>
    mutate(ci = as.integer(str_remove(contig, "CONTIG"))) |>
    arrange(ci, pos) |>
    select(contig, pos, bf = bf_db, z)
stopifnot(nrow(snps) == 949012)

#' Top 10 regions (as `_R/baypass-env-summary.R`) and the genes of each
#' (as `_R/baypass-env-top-genes.R`); returns a list of gene vectors.
top10_genes <- function(bf, z) {
    o <- order(-bf, -z)[1:50]
    t50 <- snps[o, c("contig", "pos")] |>
        mutate(bf = bf[o], z = z[o],
               ci = as.integer(str_remove(contig, "CONTIG"))) |>
        arrange(ci, pos) |>
        mutate(region = cumsum(contig != lag(contig, default = "") |
                                   pos - lag(pos, default = -Inf) > 1000))
    reg <- t50 |>
        group_by(region) |>
        summarize(contig = first(contig), from = min(pos), to = max(pos),
                  max_bf = max(bf), max_z = max(z), .groups = "drop") |>
        arrange(desc(max_bf), desc(max_z)) |>
        slice_head(n = 10)
    pmap(list(reg$contig, reg$from, reg$to), \(ctg, lo, hi) {
        x <- genes_by_ctg[[ctg]]
        if (is.null(x)) return(character())
        x <- x[x$end >= lo - gene_flank & x$start <= hi + gene_flank, ]
        if (nrow(x) == 0) return(character())
        d <- pmax(0L, x$start - hi, lo - x$end)
        unique(x$tg_gene[d == min(d)])
    })
}
count_hits <- \(gl) map_int(memb, \(m) sum(map_lgl(gl, \(g) any(g %in% m))))

obs_genes <- top10_genes(snps$bf, snps$z)
obs <- count_hits(obs_genes)
#' Check against the report's genes:
rep_genes <- read_csv("_data/baypass-env-top-genes.csv",
                      show_col_types = FALSE) |>
    filter(covariate == "logN", !is.na(tg_gene))
stopifnot(setequal(unlist(obs_genes), rep_genes$tg_gene))

# ---- nulls ----

#' 1. Random genes (hypergeometric): population = genes in the GO
#'    annotation background or not; a region counts as one gene.
N_all <- nrow(gff)
hyper <- map_dbl(set_names_v, \(s) {
    phyper(obs[[s]] - 1, length(memb[[s]]), N_all - length(memb[[s]]), 10,
           lower.tail = FALSE)
}) |> set_names(set_names_v)
exp_random <- map_dbl(memb, \(m) 10 * length(m) / N_all)

#' 2. Circular permutation.
n <- nrow(snps)
offs <- sample.int(n - 1, n_perm)
perm <- map(offs, \(k) {
    i <- c((k + 1):n, 1:k)
    count_hits(top10_genes(snps$bf[i], snps$z[i]))
}) |>
    do.call(what = rbind)
p_perm <- map_dbl(set_names_v, \(s) (1 + sum(perm[, s] >= obs[[s]])) /
                      (1 + n_perm)) |> set_names(set_names_v)

# ---- report ----

sink(out_txt)
cat("Neural and cytoskeletal genes among the genes of the 10 top",
    "logN_larval1 regions:\nhow often by chance?",
    "(_R/top10-category-check.R)\n\n")
cat("Caution: the categories were named after seeing these genes, so",
    "these probabilities are\noptimistic; they don't count the other",
    "categories that could have been noticed instead.\n\n")
cat("T. gracilentus genes:", N_all, "; with a fly best hit:", nrow(orth),
    "(FBgn via UniProt", sum(orth$via == "uniprot"), ", via symbol",
    sum(orth$via == "symbol"), "); with GO:", nrow(annot), "\n")
cat("Set sizes (T. gracilentus genes):",
    paste(names(memb), lengths(memb), sep = " ", collapse = "; "), "\n\n")
cat("Genes of the 10 top regions and their sets:\n")
tibble(rank = rep(1:10, lengths(obs_genes)),
       tg_gene = unlist(obs_genes)) |>
    left_join(orth, by = "tg_gene") |>
    mutate(neural = tg_gene %in% memb$neural,
           cyto = tg_gene %in% memb$cyto,
           control = tg_gene %in% memb$control,
           has_go = tg_gene %in% annot$tg_gene) |>
    select(rank, tg_gene, dmel_gene, via, has_go, neural, cyto, control) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nRegions (of 10) with a set gene: observed, expected, and",
    "P(as many or more)\n")
cat("random genes: hypergeometric; permutation:", n_perm,
    "circular shifts of the SNP statistics\n")
tibble(set = set_names_v, observed = obs[set_names_v],
       expected_random = round(exp_random[set_names_v], 2),
       p_random = signif(hyper[set_names_v], 3),
       expected_perm = round(colMeans(perm)[set_names_v], 2),
       p_perm = signif(p_perm[set_names_v], 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nPermutation distribution (regions with a set gene: share of",
    "permutations)\n")
for (s in set_names_v) {
    tb <- table(factor(perm[, s], levels = 0:10)) / n_perm
    tb <- tb[tb > 0]
    cat(sprintf("  %-15s %s\n", s,
                paste(names(tb), sprintf("%.3f", tb), sep = ": ",
                      collapse = "  ")))
}
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
