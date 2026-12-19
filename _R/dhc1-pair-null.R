#'
#' Are the Dhc1 SNP's changes between consecutive generations unusual for
#' this data set? `_data/dhc1-magnitude.txt` puts them at 3-5 binomial
#' sampling SEs, which assumes pool frequencies carry only binomial
#' sampling noise. Pools also carry excess noise (unequal DNA from
#' individuals), so the right comparison is with every other SNP.
#' Post hoc, 2026-12-19.
#'
#' For all mp075 SNPs (three thinned subsamples; SNPs with median relative
#' depth < 0.5 dropped, as in the candidate calls) and the five years with
#' an a and a b pool: change b - a in frequency per year, and
#'   - mean_abs: mean |change| over the five years;
#'   - mean_signed: |mean change|, signs kept (same direction every year
#'     makes it large).
#' Percentile of the Dhc1 SNP among SNPs of similar mean frequency
#' (0.45-0.75; the SNP's is 0.58), since frequency change scales with
#' p(1 - p).
#'
#' Writes `_data/dhc1-pair-null.txt`.
#'

library(tidyverse)
source("_R/data-dir.R")

out <- "_data/dhc1-pair-null.txt"
ctg <- "CONTIG39"
snp_pos <- 4267464L
pools <- read_lines("_bash/samples/time-pools.txt")
years <- c("97", "99", "02", "07", "08")
ia <- map_int(years, \(y) which(str_starts(pools, paste0("SN-1-", y, "_"))))
ib <- map_int(years, \(y) which(str_starts(pools, paste0("SN-2-", y, "_"))))

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
res <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    g <- as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE))
    a <- g[, seq(2, ncol(g), 2)]
    f <- a / (a + g[, seq(1, ncol(g), 2)])
    ch <- f[, ib] - f[, ia]
    tibble(sub = k, contig = det$contig, pos = as.integer(det$pos),
           mean_f = rowMeans(f, na.rm = TRUE),
           n_pairs = rowSums(is.finite(ch)),
           mean_abs = rowMeans(abs(ch), na.rm = TRUE),
           mean_signed = abs(rowMeans(ch, na.rm = TRUE)),
           same_sign = pmax(rowSums(ch > 0, na.rm = TRUE),
                            rowSums(ch < 0, na.rm = TRUE)))
}) |>
    list_rbind()
unlink(tmp, recursive = TRUE)

depth <- read_rds("_data/baypass-qvalues.rds") |>
    filter(tag == "mp075", covariate == "logN") |>
    transmute(sub, contig = as.character(contig), pos = as.integer(pos),
              rel_depth)
res <- res |>
    inner_join(depth, by = c("sub", "contig", "pos")) |>
    filter(rel_depth >= 0.5, n_pairs == 5)
focal <- res |> filter(contig == ctg, pos == snp_pos)
stopifnot(nrow(focal) == 1)
bg <- res |> filter(mean_f >= 0.45, mean_f <= 0.75)

pct <- \(v, x) 100 * mean(v < x)
sink(out)
cat("Changes a -> b of the Dhc1 SNP vs. all SNPs (`_R/dhc1-pair-null.R`, ",
    "2026-12-19).\nPost hoc. mp075, relative depth >= 0.5, data in all ",
    "10 pools of the 5 a/b years (", paste0("'", years, collapse = " "),
    ").\nBackground: ", nrow(bg), " SNPs with mean frequency 0.45-0.75 ",
    "(of ", nrow(res), ").\n\n", sep = "")
cat("Dhc1 SNP: mean |change| ", sprintf("%.3f", focal$mean_abs),
    "; |mean change| ", sprintf("%.3f", focal$mean_signed),
    "; same sign in ", focal$same_sign, " of 5 years.\n\n", sep = "")
cat("Background quantiles (50 / 90 / 99 / 99.9%):\n")
for (v in c("mean_abs", "mean_signed")) {
    cat(sprintf("  %-11s %s; Dhc1 SNP at the %.2f percentile\n", v,
                paste(sprintf("%.3f", quantile(bg[[v]],
                                               c(0.5, 0.9, 0.99, 0.999))),
                      collapse = " / "),
                pct(bg[[v]], focal[[v]])))
}
cat("\nBackground SNPs with same sign in all 5 years: ",
    sprintf("%.1f%%", 100 * mean(bg$same_sign == 5)),
    " (1/16 = 6.2% if each year's sign were a coin flip).\n", sep = "")
cat("Background SNPs with mean |change| >= the Dhc1 SNP's: ",
    sum(bg$mean_abs >= focal$mean_abs), "; with |mean change| >= its: ",
    sum(bg$mean_signed >= focal$mean_signed), ".\n", sep = "")
sink()
cat(readLines(out), sep = "\n")
