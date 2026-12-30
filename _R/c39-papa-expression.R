#'
#' Expression of A. gambiae AGAP002835 (relative of the CONTIG39 ~3.62 Mb
#' genes) and its orthologs in three other Anopheles, reproductive tissue
#' vs. carcass by sex: raw counts and classes from Papa et al. 2017
#' (Supplemental Tables S1 and S2), and testes vs. male accessory glands
#' from Izquierdo et al. 2019. The owner downloaded the tables; they are in
#' `tany_dir("anopheles-expression")`.
#' Counts are scaled to counts per million (CPM) by column totals.
#' Writes `_data/c39-papa-expression.txt`.
#'
library(tidyverse)
library(readxl)
source("_R/data-dir.R")
options(width = 150)
dir <- tany_dir("anopheles-expression")
s1 <- file.path(dir, "Supplemental_Table_S1.xlsx")
s2 <- file.path(dir, "Supplemental_Table_S2.xlsx")
izq <- file.path(dir, "izq.xlsx")

orth <- read_excel(s2, "7400_Orthologs") |> filter(AgamOrthos == "AGAP002835")
stopifnot(nrow(orth) == 1)
ids <- c("An. gambiae" = orth$AgamOrthos, "An. arabiensis" = orth$AaraOrthos,
         "An. minimus" = orth$AminOrthos, "An. albimanus" = orth$AalbOrthos)
res <- imap(ids, \(id, sp) {
    d <- read_excel(s1, sp, na = c("", "NA"))
    cpm <- d |> select(matches("_(Car|RT)[1-3]$")) |>
        mutate(across(everything(), \(v) v / sum(v) * 1e6))
    i <- which(d$geneID == id)
    stopifnot(length(i) == 1, ncol(cpm) == 12)
    list(row = cpm[i, ] |>
             pivot_longer(everything(), names_to = c("sample", "rep"),
                          names_pattern = "(.*)([1-3])") |>
             summarize(v = paste(sprintf("%.1f", value), collapse = " / "),
                       .by = sample) |>
             pivot_wider(names_from = sample, values_from = v) |>
             mutate(species = sp, gene = id, .before = 1),
         stat = d[i, ] |> select(starts_with("log2FC"), starts_with("padj"),
                                 class = final.class.corr) |>
             mutate(species = sp, .before = 1),
         share = tibble(species = sp, n = nrow(d), expressed =
                            sum(d$final.class.corr != "not_expressed"),
                        class = d$final.class.corr) |>
             summarize(specific = sum(class == "Ma_RT_specific"),
                       strong = sum(class == "Ma_RT_strong"),
                       .by = c(species, n, expressed)))
})
out <- "_data/c39-papa-expression.txt"
sink(out)
cat("AGAP002835 and orthologs: reproductive tissue (RT) vs. carcass (Car)\n")
cat("(`_R/c39-papa-expression.R`; Papa et al. 2017, Tables S1 and S2)\n\n")
cat("CPM, three replicates each:\n")
map(res, "row") |> list_rbind() |> as.data.frame() |> print(row.names = FALSE)
cat("\nPapa et al.'s log2 fold changes, adjusted p, and class:\n")
map(res, "stat") |> list_rbind() |>
    mutate(across(where(is.numeric), \(v) signif(v, 2))) |>
    as.data.frame() |> print(row.names = FALSE)
cat("\nGenes in the two male reproductive classes, for scale:\n")
map(res, "share") |> list_rbind() |> as.data.frame() |> print(row.names = FALSE)
cat("\nIzquierdo et al. 2019 (value and SE as in the table; TPM):\n")
read_excel(izq) |> as.data.frame() |> print(row.names = FALSE)
cat("\nColumn definitions (Papa et al.):\n")
read_excel(s1, "Legend") |> pwalk(\(...) cat(" ", paste(..., sep = ": "), "\n"))
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
