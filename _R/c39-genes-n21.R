#'
#' Which of the CONTIG39 ~3.62 Mb genes carry the adult-abundance signal in
#' the 21-pool scan (owner's question, 2026-12-30)? Per gene and gap: SNPs,
#' largest BF, and |r| of pool frequencies with the lead SNPs of the region
#' (3,623,088 top; 3,621,862 the focal SNP of `_data/c39_362-haplotype.txt`).
#' Linked: |r| >= r99 of `_R/n21-haplotypes.R`. Post hoc, descriptive.
#' Writes `_data/c39-genes-n21.txt`.
#'
library(tidyverse)
source("_R/data-dir.R")
source("_R/n21-top-snps.R")
options(width = 150)
r99 <- as.numeric(str_match(read_file("_data/n21-haplotypes.txt"),
                            "Linked: \\|r\\| >= ([0-9.]+)")[, 2])
stopifnot(!is.na(r99))
d <- load_n21()
i <- which(d$snps$contig == "CONTIG39" & between(d$snps$pos, 3618994, 3624258))
f <- (d$a / d$n)[i, ]
pos <- d$snps$pos[i]
lead <- c(top = 3623088, focal = 3621862)
r <- map(lead, \(p) abs(cor(t(f), f[pos == p, ],
                            use = "pairwise.complete.obs")[, 1]))
x <- tibble(pos, r_top = r$top, r_focal = r$focal) |>
    left_join(read_rds("_data/baypass-bf-n21.rds") |>
                  filter(contig == "CONTIG39", covariate == "logN_lag1_snks") |>
                  select(pos, bf_db), by = "pos") |>
    mutate(where = case_when(pos <= 3619990 ~ "g_7010", pos < 3620541 ~ "gap 7010-7011",
                             pos <= 3621622 ~ "g_7011", pos < 3622010 ~ "gap 7011-7012",
                             pos <= 3623070 ~ "g_7012", pos < 3623499 ~ "gap 7012-7013",
                             TRUE ~ "g_7013"))
stopifnot(!anyNA(x$bf_db))
out <- "_data/c39-genes-n21.txt"
sink(out)
cat("CONTIG39 ~3.62 Mb: adult-abundance signal by gene, 21 pools (`_R/c39-genes-n21.R`)\n")
cat("Linked: |r| >=", r99, "with the lead SNP (1% of random pairs).\n\n")
x |> summarize(snps = n(), max_bf = round(max(bf_db), 1), bf10 = sum(bf_db >= 10),
               bf20 = sum(bf_db >= 20), linked_top = sum(r_top >= r99, na.rm = TRUE),
               max_r_top = round(max(r_top, na.rm = TRUE), 2),
               linked_focal = sum(r_focal >= r99, na.rm = TRUE),
               max_r_focal = round(max(r_focal, na.rm = TRUE), 2), .by = where) |>
    as.data.frame() |> print(row.names = FALSE)
sink()
write_lines(str_remove(read_lines(out), "\\s+$"), out)
