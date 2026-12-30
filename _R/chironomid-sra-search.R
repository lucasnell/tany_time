#'
#' RNA libraries of chironomids in NCBI's SRA (owner's search term,
#' 2026-12-30: txid7149[organism:exp] AND biomol_rna[prop]). Looking for
#' tissue- or sex-specific libraries to check the relatives of the
#' CONTIG39 ~3.62 Mb genes (g_7010-7012).
#' Writes one row per experiment to `_data/chironomid-sra.csv`, sorted by
#' species, study, and experiment.
#'
library(tidyverse)
library(xml2)
base <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
term <- "txid7149[organism:exp] AND biomol_rna[prop]"
es <- read_xml(paste0(base, "esearch.fcgi?db=sra&usehistory=y&retmax=0&term=",
                      URLencode(term, reserved = TRUE)))
get1 <- \(x, p) xml_text(xml_find_first(x, p))
n <- as.integer(get1(es, "./Count"))
pages <- map(seq(0, n - 1, 200), \(s) {
    Sys.sleep(0.4)
    read_xml(paste0(base, "efetch.fcgi?db=sra&retmode=xml&retmax=200&retstart=", s,
                    "&query_key=", get1(es, "./QueryKey"),
                    "&WebEnv=", get1(es, "./WebEnv")))
})
attr1 <- \(p, tag) get1(p, sprintf(
    ".//SAMPLE_ATTRIBUTE[translate(TAG,'ABCDEFGHIJKLMNOPQRSTUVWXYZ','abcdefghijklmnopqrstuvwxyz')='%s']/VALUE", tag))
x <- map(pages, \(d) {
    p <- xml_find_all(d, "//EXPERIMENT_PACKAGE")
    tibble(species = get1(p, "./SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME"),
           study = xml_attr(xml_find_first(p, "./STUDY"), "accession"),
           experiment = xml_attr(xml_find_first(p, "./EXPERIMENT"), "accession"),
           runs = map_chr(p, \(q) paste(xml_attr(xml_find_all(q, ".//RUN"), "accession"),
                                        collapse = ";")),
           gigabases = map_dbl(p, \(q) sum(as.numeric(
               xml_attr(xml_find_all(q, ".//RUN"), "total_bases")), na.rm = TRUE) / 1e9) |>
               round(2),
           strategy = get1(p, ".//LIBRARY_STRATEGY"),
           layout = xml_name(xml_find_first(p, ".//LIBRARY_LAYOUT/*")),
           tissue = attr1(p, "tissue"),
           stage = coalesce(attr1(p, "dev_stage"), attr1(p, "development stage")),
           sex = attr1(p, "sex"), sample = get1(p, "./SAMPLE/TITLE"),
           experiment_title = get1(p, "./EXPERIMENT/TITLE"),
           study_title = get1(p, "./STUDY/DESCRIPTOR/STUDY_TITLE"))
}) |>
    list_rbind() |>
    mutate(across(where(is.character), str_squish)) |>
    arrange(species, study, experiment)
stopifnot(nrow(x) == n, !anyDuplicated(x$experiment), !anyNA(x$study))
write_csv(x, "_data/chironomid-sra.csv", na = "")
cat(n, "experiments,", n_distinct(x$study), "studies,", n_distinct(x$species), "taxa\n")
