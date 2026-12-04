#'
#' Gene sets for the test of density-dependent sexual selection
#' (`_R/sexsel-design.md`, sections 3–4). Uses no BayPass statistics; SNP
#' positions only, to count genes with SNPs.
#'
#' A *T. gracilentus* gene is in a set when its best *D. melanogaster* hit
#' (`_data/sexsel-orthologs.csv`, from `_R/sexsel-orthologs.R`) is.
#'
#' Fly gene sets (inputs in `~/_data/flybase/`, FlyBase release FB2026_03):
#'   - male fertility: any genotype with phenotype "male sterile" or "male
#'     semi-sterile", or "sterile"/"semi-sterile" qualified "male" or "male
#'     limited" (`genotype_phenotype_data_fb_2026_03.tsv.gz`);
#'   - female fertility: same for "female sterile", "female semi-sterile",
#'     "female sterile germline-dependent", or qualified "female"/"female
#'     limited", minus genes in the male set;
#'   - bristle shaft: Mummery-Widmer et al. 2009 (Nature 458:987) Suppl.
#'     Table 2, genes with `Bristle_morphology_defects`, `Loss_of_bristles`,
#'     or `Hair_cell_duplication` in >= 5 flies in >= 1 line (sensitivity:
#'     in every scored line). Background: genes with >= 1 scored line.
#'   - rival exposure: Mohorianu et al. 2017 (RNA 23:1048) Tables S3A
#'     (head-thorax) and S3B (abdomen), genes differentially expressed
#'     (|offset fold change| > 0.5) between males with and without rivals
#'     in the same direction in both replicates (UU or DD) at any of 2, 26,
#'     or 50 h, in either body part (sensitivity, `rival_any`: every listed
#'     gene, including DE in one replicate only). The tables list only DE
#'     genes, so the background is all genes with a fly hit. 2017 FBgn IDs
#'     map to current genes through current and secondary FBgn IDs.
#' Alleles → genes: `dmel_classical_and_insertion_allele_descriptions`,
#' else the gene symbol before "[" in the allele symbol (RNAi and other
#' transgenic alleles are missing from that table). Alleles from cDNA
#' overexpression constructs (superscript containing "UAS.c") are dropped:
#' an overexpression phenotype says little about the gene's normal role.
#' Non-*Dmel* alleles (e.g. `Scer\GAL4[...]`) match no fly gene.
#' Screen CG numbers (release 5.7) → current genes through current and
#' secondary annotation IDs (`fbgn_annotation_ID_fb_2026_03.tsv.gz`).
#' UniProt → FBgn: `fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz`.
#'
#' Output: `_data/sexsel-gene-sets.csv` (tg_gene, set) and
#' `_data/sexsel-gene-sets.txt` (sizes, overlaps, genes with SNPs, base
#' rate beside the region genes).
#'

library(tidyverse)
library(readxl)

fb_dir <- path.expand("~/_data/flybase")
fb_rel <- "fb_2026_03"
fb_file <- \(x) file.path(fb_dir, sprintf("%s_%s.tsv.gz", x, fb_rel))
window_bp <- 2000
min_genes <- 30

# Comment lines start with "#"; "#" also occurs inside some fields, so
# readr's `comment` (which cuts lines at any "#") is not used.
read_fb <- function(x, col_names, n_cols = length(col_names)) {
    l <- read_lines(fb_file(x))
    l <- l[!str_starts(l, "#") & l != ""]
    read_tsv(I(l), col_names = FALSE, col_select = seq_len(n_cols),
             col_types = cols(.default = "c"), quote = "") |>
        set_names(col_names)
}


# ============================================================================*
# ---- FlyBase ID tables ----
# ============================================================================*

anno <- read_fb("fbgn_annotation_ID",
                c("symbol", "org", "fbgn", "fbgn2", "cg", "cg2")) |>
    filter(org == "Dmel")
uni <- read_fb("fbgn_NAseq_Uniprot",
               c("symbol", "org", "fbgn", "na", "na_prot", "uniprot",
                 "entrez", "rs_tx", "rs_prot")) |>
    filter(org == "Dmel", !is.na(uniprot)) |>
    distinct(uniprot, fbgn)

orth <- read_csv("_data/sexsel-orthologs.csv", show_col_types = FALSE) |>
    left_join(uni, by = "uniprot", relationship = "many-to-many")
# UniProt entries mapping to several FBgn: keep one, by FBgn ID.
orth <- orth |>
    arrange(tg_gene, fbgn) |>
    distinct(tg_gene, .keep_all = TRUE)
n_no_fbgn <- sum(is.na(orth$fbgn))


# ============================================================================*
# ---- Fertility sets from phenotypes ----
# ============================================================================*

alle <- read_fb("dmel_classical_and_insertion_allele_descriptions",
                c("allele_sym", "fbal", "gene_sym", "fbgn")) |>
    distinct(fbal, fbgn) |>
    filter(!is.na(fbgn))

ph <- read_fb("genotype_phenotype_data",
              c("geno_sym", "geno_ids", "phenotype", "phen_id", "qual",
                "qual_ids", "ref")) |>
    mutate(qual = replace_na(qual, ""),
           sex = case_when(
               phenotype %in% c("male sterile", "male semi-sterile") ~ "male",
               phenotype %in% c("female sterile", "female semi-sterile",
                                "female sterile germline-dependent") ~
                   "female",
               phenotype %in% c("sterile", "semi-sterile") &
                   str_detect(qual, "(^|\\|)male( limited)?($|\\|)") ~ "male",
               phenotype %in% c("sterile", "semi-sterile") &
                   str_detect(qual, "(^|\\|)female( limited)?($|\\|)") ~
                   "female",
               .default = NA_character_)) |>
    filter(!is.na(sex))

# One row per allele in each genotype.
ph_alleles <- ph |>
    mutate(row = row_number(),
           # Alleles are separated by " " (loci) and "/" (homologs).
           sym = str_split(geno_sym, "[ /]"),
           fbal = str_split(geno_ids, "[ /]")) |>
    filter(lengths(sym) == lengths(fbal)) |>
    select(row, sex, sym, fbal) |>
    unnest(c(sym, fbal)) |>
    filter(!str_detect(sym, "\\[[^]]*UAS\\.c")) |>
    left_join(alle, by = "fbal") |>
    mutate(sym_gene = str_remove(sym, "\\[.*$")) |>
    left_join(select(anno, sym_gene = symbol, fbgn_sym = fbgn),
              by = "sym_gene") |>
    mutate(fbgn = coalesce(fbgn, fbgn_sym))
n_geno_mismatch <- nrow(ph) - n_distinct(ph_alleles$row)

male_fb <- unique(na.omit(ph_alleles$fbgn[ph_alleles$sex == "male"]))
female_fb <- setdiff(unique(na.omit(ph_alleles$fbgn[ph_alleles$sex ==
                                                         "female"])),
                     male_fb)


# ============================================================================*
# ---- Bristle-shaft set from the 2009 RNAi screen ----
# ============================================================================*

bcols <- c("Bristle_morphology_defects", "Loss_of_bristles",
           "Hair_cell_duplication")
screen <- read_excel(file.path(fb_dir,
                               "41586_2009_BFnature07936_MOESM305_ESM.xls")) |>
    select(line = `Transformant ID`, cg = CG_Number_5.7, all_of(bcols)) |>
    mutate(across(all_of(bcols), \(x) suppressWarnings(as.numeric(x))))
stopifnot(nrow(screen) == 20262)

# CG (5.7) → current FBgn: current annotation ID first, then secondary.
cg_map <- bind_rows(
    select(anno, cg, fbgn) |> mutate(pri = 1L),
    select(anno, cg = cg2, fbgn) |>
        separate_longer_delim(cg, ",") |>
        mutate(pri = 2L)) |>
    filter(!is.na(cg), cg != "") |>
    arrange(cg, pri) |>
    group_by(cg) |>
    filter(pri == min(pri)) |>
    ungroup() |>
    distinct(cg, fbgn)

screen_g <- screen |>
    mutate(scored = if_any(all_of(bcols), \(x) !is.na(x)),
           hit = if_any(all_of(bcols), \(x) !is.na(x) & x >= 5)) |>
    filter(scored) |>
    inner_join(cg_map, by = "cg", relationship = "many-to-many") |>
    group_by(fbgn) |>
    summarize(any_line = any(hit), all_lines = all(hit), .groups = "drop")
n_screen_cg_unmapped <- n_distinct(setdiff(screen$cg, cg_map$cg))

bristle_fb <- screen_g$fbgn[screen_g$any_line]
bristle_all_fb <- screen_g$fbgn[screen_g$all_lines]


# ============================================================================*
# ---- Rival-exposure sets (Mohorianu et al. 2017) ----
# ============================================================================*

fbgn_map <- bind_rows(
    transmute(anno, old = fbgn, fbgn, pri = 1L),
    select(anno, old = fbgn2, fbgn) |>
        separate_longer_delim(old, ",") |>
        mutate(pri = 2L)) |>
    filter(!is.na(old), old != "") |>
    group_by(old) |>
    filter(pri == min(pri)) |>
    ungroup() |>
    distinct(old, fbgn)

riv_file <- file.path(fb_dir, "Mohorianu-Supplemental_Tables.xlsx")
rival <- map_dfr(c(HT = "S3A", A = "S3B"), \(sh) {
    x <- suppressMessages(read_excel(riv_file, sheet = sh, col_names = FALSE,
                                     skip = 7, col_types = "text"))
    # Blocks of 11 columns per time point: direction in 7, FBgn in 8.
    map_dfr(c(`2` = 0, `26` = 11, `50` = 22), \(o) {
        tibble(dir = x[[7 + o]], old = x[[8 + o]])
    }, .id = "hours")
}, .id = "part") |>
    filter(!is.na(old), str_starts(old, "FBgn")) |>
    left_join(fbgn_map, by = "old")
stopifnot(all(rival$dir %in% c("UU", "DD", "UD", "DU", "US", "SU", "DS",
                               "SD")))
n_rival_unmapped <- n_distinct(rival$old[is.na(rival$fbgn)])
rival_fb <- unique(na.omit(rival$fbgn[rival$dir %in% c("UU", "DD")]))
rival_any_fb <- unique(na.omit(rival$fbgn))


# ============================================================================*
# ---- T. gracilentus sets ----
# ============================================================================*

sets <- bind_rows(
    tibble(set = "male_fertility", fbgn = male_fb),
    tibble(set = "female_fertility", fbgn = female_fb),
    tibble(set = "bristle", fbgn = bristle_fb),
    tibble(set = "bristle_all_lines", fbgn = bristle_all_fb),
    tibble(set = "bristle_background", fbgn = screen_g$fbgn),
    tibble(set = "rival", fbgn = rival_fb),
    tibble(set = "rival_any", fbgn = rival_any_fb)) |>
    inner_join(select(orth, tg_gene, fbgn, dmel_gene), by = "fbgn",
               relationship = "many-to-many") |>
    distinct(set, tg_gene, dmel_gene, fbgn) |>
    arrange(set, tg_gene)

write_csv(sets, "_data/sexsel-gene-sets.csv")


# ============================================================================*
# ---- Genes with SNPs (positions only) ----
# ============================================================================*

gff <- read_tsv(path.expand("~/_data/Tgraci_genes.gff3"), comment = "#",
                col_names = c("contig", "src", "type", "start", "end",
                              "score", "strand", "phase", "attr"),
                col_types = "cccddcccc") |>
    filter(type == "transcript") |>
    mutate(tg_gene = str_match(attr, "geneID=([^;]+)")[,2]) |>
    group_by(tg_gene, contig) |>
    summarize(start = min(start) - window_bp, end = max(end) + window_bp,
              .groups = "drop")
stopifnot(!anyDuplicated(gff$tg_gene))

snps <- readRDS("_data/baypass-qvalues.rds") |>
    distinct(tag, contig, pos)

genes_with_snps <- map_dfr(split(snps, snps$tag), \(s) {
    hits <- map_dfr(split(gff, gff$contig), \(g) {
        p <- sort(s$pos[s$contig == g$contig[1]])
        tibble(tg_gene = g$tg_gene,
               n_snps = findInterval(g$end, p) -
                   findInterval(g$start - 1, p))
    })
    mutate(hits, tag = s$tag[1])
})

set_sizes <- bind_rows(
    tibble(set = "all_orthologs", tg_gene = orth$tg_gene),
    select(sets, set, tg_gene)) |>
    left_join(genes_with_snps, by = "tg_gene",
              relationship = "many-to-many") |>
    group_by(set) |>
    summarize(tg_genes = n_distinct(tg_gene),
              fly_genes = n_distinct(orth$dmel_gene[orth$tg_gene %in%
                                                        tg_gene]),
              snps_mp050 = n_distinct(tg_gene[tag == "mp050" & n_snps > 0]),
              snps_mp075 = n_distinct(tg_gene[tag == "mp075" & n_snps > 0]),
              snps_mp100 = n_distinct(tg_gene[tag == "mp100" & n_snps > 0]),
              .groups = "drop") |>
    mutate(tested = pmin(snps_mp050, snps_mp075, snps_mp100) >= min_genes |
               set %in% c("all_orthologs", "bristle_background"))


# ============================================================================*
# ---- Base rate and region genes ----
# ============================================================================*

n_orth <- nrow(orth)
n_bg_bristle <- sum(sets$set == "bristle_background")
base <- tibble(
    set = c("male_fertility", "female_fertility", "bristle",
            "bristle_all_lines", "rival", "rival_any", "any_of_these"),
    share = c(mean(orth$tg_gene %in% sets$tg_gene[sets$set ==
                                                      "male_fertility"]),
              mean(orth$tg_gene %in% sets$tg_gene[sets$set ==
                                                      "female_fertility"]),
              sum(sets$set == "bristle") / n_bg_bristle,
              sum(sets$set == "bristle_all_lines") / n_bg_bristle,
              mean(orth$tg_gene %in% sets$tg_gene[sets$set == "rival"]),
              mean(orth$tg_gene %in% sets$tg_gene[sets$set == "rival_any"]),
              mean(orth$tg_gene %in%
                       sets$tg_gene[sets$set %in% c("male_fertility",
                                                    "female_fertility",
                                                    "bristle", "rival")])),
    of = c(rep("all genes with a fly hit", 2),
           rep("genes with a hit tested in the screen", 2),
           rep("all genes with a fly hit", 3)))

region_genes <- c("CG1105", "CG3823", "Dhc1", "pippin", "mRpL46", "FASN3")
region_tg <- c(CG1105 = "CONTIG27+_g_14091", CG3823 = "CONTIG39-_g_7012",
               Dhc1 = "CONTIG39-_g_7105", pippin = "CONTIG43+_g_5158",
               mRpL46 = "CONTIG43-_g_5934", FASN3 = "CONTIG44+_g_2694")
region_tab <- tibble(gene = region_genes, tg_gene = region_tg[region_genes]) |>
    left_join(select(orth, tg_gene, fbgn), by = "tg_gene") |>
    mutate(male_fertility = tg_gene %in% sets$tg_gene[sets$set ==
                                                          "male_fertility"],
           female_fertility = tg_gene %in% sets$tg_gene[sets$set ==
                                                            "female_fertility"],
           in_screen = tg_gene %in% sets$tg_gene[sets$set ==
                                                     "bristle_background"],
           bristle = tg_gene %in% sets$tg_gene[sets$set == "bristle"],
           bristle_all_lines = tg_gene %in%
               sets$tg_gene[sets$set == "bristle_all_lines"],
           rival = tg_gene %in% sets$tg_gene[sets$set == "rival"],
           rival_any = tg_gene %in% sets$tg_gene[sets$set == "rival_any"])

overlap <- sets |>
    filter(set %in% c("male_fertility", "female_fertility", "bristle",
                      "rival")) |>
    distinct(set, tg_gene) |>
    mutate(v = TRUE) |>
    pivot_wider(names_from = set, values_from = v, values_fill = FALSE) |>
    count(male_fertility, female_fertility, bristle, rival)


sink("_data/sexsel-gene-sets.txt")
cat("Gene sets for the sexual-selection test (_R/sexsel-gene-sets.R;",
    "FlyBase FB2026_03; design _R/sexsel-design.md)\n\n")
cat(sprintf("T. gracilentus genes with a fly best hit: %d", n_orth),
    sprintf("(no FBgn for the hit's UniProt entry: %d)\n", n_no_fbgn))
cat(sprintf("Phenotype rows used: %d (male %d, female %d);",
            nrow(ph), sum(ph$sex == "male"), sum(ph$sex == "female")),
    sprintf("genotypes with symbol/ID count mismatch, dropped: %d\n",
            n_geno_mismatch))
cat(sprintf("Fly genes: male fertility %d, female fertility (not male) %d,",
            length(male_fb), length(female_fb)),
    sprintf("bristle %d (all lines %d) of %d scored in the screen\n",
            length(bristle_fb), length(bristle_all_fb), nrow(screen_g)))
cat(sprintf("Screen CG numbers not found in current annotation IDs: %d\n",
            n_screen_cg_unmapped))
cat(sprintf("Rival exposure: %d fly genes DE in both replicates, %d listed",
            length(rival_fb), length(rival_any_fb)),
    sprintf("at all; 2017 FBgn IDs not found now: %d\n\n", n_rival_unmapped))
cat(sprintf("Set sizes (T. gracilentus genes; window +/- %d bp; sets with",
            window_bp),
    sprintf("< %d genes with SNPs in any setting are not tested):\n",
            min_genes))
print(as.data.frame(set_sizes), row.names = FALSE)
cat("\nOverlap among the four main sets (T. gracilentus genes):\n")
print(as.data.frame(overlap), row.names = FALSE)
cat("\nBase rate:\n")
print(as.data.frame(mutate(base, share = round(share, 3))), row.names = FALSE)
cat("\nThe 6 region genes with a fly match:\n")
print(as.data.frame(region_tab), row.names = FALSE)
sink()
