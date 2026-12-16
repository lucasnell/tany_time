#'
#' Genes at the top regions of the BayPass covariates timed by mechanism
#' (`_data/baypass-env-top-regions.csv`, from `_R/baypass-env-summary.R`),
#' with each gene's best *D. melanogaster* BLASTP hit and its FlyBase gene.
#' For the report page (`_R/baypass-env-report-data.R`); not a ranking of
#' genes (these BFs are uncalibrated; `_R/env-design.md`, section 6).
#'
#' Genes: *T. gracilentus* transcripts overlapping the region, or the
#' nearest within 10 kb (as in `_R/beyond-null-regions.R`), grouped by the
#' `geneID` attribute of `~/_data/Tgraci_genes.gff3`.
#' Fly hits: genome-wide one-way best hits, BLASTP e ≤ 1e-10 against the
#' D. melanogaster UniProt proteome (`_data/sexsel-orthologs.csv`, from
#' `_R/sexsel-orthologs.R`; RBH = reciprocal best hit). UniProt → FlyBase
#' gene (FBgn, current symbol): FlyBase FB2026_03
#' `fbgn_NAseq_Uniprot` (`~/_data/flybase/`); where a UniProt entry maps to
#' several FBgn, the lowest FBgn ID is kept, as in `_R/sexsel-gene-sets.R`.
#' Full gene names: FlyBase FB2026_03 `fb_synonym` (`current_fullname`;
#' downloaded 2026-12-08 from s3ftp.flybase.org, owner approved).
#'
#' Output: `_data/baypass-env-top-genes.csv` (one row per region and gene;
#' regions with no gene within 10 kb have one row with no gene).
#'
#' For the indel runs, set before sourcing (as `_R/baypass-indel-report-data.R`):
#'   top_regions_file <- "_data/baypass-indel-top-regions.csv"
#'   top_genes_file <- "_data/baypass-indel-top-genes.csv"
#' (regions then also have a `set` column, kept in the output).
#'

library(tidyverse)

gene_flank <- 10000

if (!exists("top_regions_file")) {
    top_regions_file <- "_data/baypass-env-top-regions.csv"
}
if (!exists("top_genes_file")) {
    top_genes_file <- "_data/baypass-env-top-genes.csv"
}
regions <- read_csv(top_regions_file, show_col_types = FALSE)

gff <- read_tsv("~/_data/Tgraci_genes.gff3", comment = "#",
                col_names = c("contig", "source", "type", "start", "end",
                              "score", "strand", "phase", "attributes"),
                col_types = "ccciicccc") |>
    filter(type == "transcript") |>
    mutate(tg_gene = str_match(attributes, "geneID=([^;]+)")[, 2])
stopifnot(!anyNA(gff$tg_gene))

fb_lines <- read_lines("~/_data/flybase/fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz")
fb_lines <- fb_lines[!str_starts(fb_lines, "#") & fb_lines != ""]
uni <- read_tsv(I(fb_lines), col_names = FALSE, col_select = 1:6,
                col_types = cols(.default = "c"), quote = "") |>
    set_names(c("fb_symbol", "org", "fbgn", "na", "na_prot", "uniprot")) |>
    filter(org == "Dmel", !is.na(uniprot)) |>
    distinct(uniprot, fbgn, fb_symbol)

syn_lines <- read_lines("~/_data/flybase/fb_synonym_fb_2026_03.tsv.gz")
syn_lines <- syn_lines[!str_starts(syn_lines, "#") & syn_lines != ""]
fullname <- read_tsv(I(syn_lines), col_names = FALSE, col_select = 1:4,
                     col_types = cols(.default = "c"), quote = "") |>
    set_names(c("fbgn", "org", "symbol", "fb_fullname")) |>
    filter(org == "Dmel", str_starts(fbgn, "FBgn")) |>
    distinct(fbgn, fb_fullname)
stopifnot(!anyDuplicated(fullname$fbgn))

orth <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE) |>
    left_join(uni, by = "uniprot", relationship = "many-to-many") |>
    arrange(tg_gene, fbgn) |>
    distinct(tg_gene, .keep_all = TRUE) |>
    left_join(fullname, by = "fbgn") |>
    select(tg_gene, dmel_gene, uniprot, fbgn, fb_symbol, fb_fullname,
           pident, evalue, bitscore, rbh)

genes <- regions |>
    mutate(g = pmap(list(contig, from, to), \(ctg, lo, hi) {
        x <- gff |>
            filter(contig == ctg, end >= lo - gene_flank,
                   start <= hi + gene_flank) |>
            mutate(dist = pmax(0L, start - hi, lo - end))
        if (nrow(x) == 0) return(tibble(tg_gene = NA_character_,
                                        dist = NA_integer_))
        x |>
            filter(dist == min(dist)) |>
            group_by(tg_gene) |>
            summarize(dist = min(dist), .groups = "drop")
    })) |>
    unnest(g) |>
    left_join(orth, by = "tg_gene") |>
    select(any_of("set"), covariate, rank, contig, from, to, tg_gene, dist,
           dmel_gene,
           fb_symbol, fb_fullname, fbgn, uniprot, pident, evalue, bitscore,
           rbh)

write_csv(genes, top_genes_file)

cat("Regions:", nrow(regions), "; with a gene within 10 kb:",
    nrow(distinct(filter(genes, !is.na(tg_gene)),
                  across(any_of(c("set", "covariate", "rank"))))),
    "; genes with a fly hit:", sum(!is.na(genes$dmel_gene)),
    "of", sum(!is.na(genes$tg_gene)), "\n")
