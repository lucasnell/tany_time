#'
#' How strong would selection on the Dhc1 SNP (CONTIG39:4,267,464) have to
#' be to produce the observed changes between consecutive generations?
#' Post hoc (2026-12-19), to weigh mechanisms: selection on codon usage
#' is usually estimated at |s| ~ 1e-6 to 1e-4 per generation, so changes
#' needing |s| near 1 can't come from it directly.
#'
#' Pairs: the five years with both an `a` and a `b` pool (consecutive
#' generations). Change on the logit scale: under constant haploid
#' selection, logit(p') - logit(p) = log(1 + s) per generation, so the
#' change is the per-generation selection coefficient on that scale.
#' Sampling SE of each pool frequency from binomial sampling of 2 x males
#' chromosomes and of reads (p(1-p)(1/(2 n_males) + 1/depth)); the SE of
#' the change is propagated with the delta method.
#'
#' Also: the logN slope with cohort (a = 0, b = 1) in the model, because
#' in all five pairs the `b` generation was the less abundant.
#'
#' Reads `_data/dhc1-haplotype-pools.csv` (focal SNP frequency per pool),
#' `_data/pool-qc.csv` (males per pool), and read depth from the mp075
#' BayPass inputs. Writes `_data/dhc1-magnitude.txt`.
#'

library(tidyverse)
source("_R/data-dir.R")

out <- "_data/dhc1-magnitude.txt"
ctg <- "CONTIG39"
snp_pos <- 4267464L
pools <- read_lines("_bash/samples/time-pools.txt")

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
depth <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    i <- which(det$contig == ctg & det$pos == snp_pos)
    if (length(i) == 0) return(NULL)
    g <- as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE))[i, ]
    tibble(pool = pools, depth = g[seq(1, length(g), 2)] +
               g[seq(2, length(g), 2)])
}) |>
    list_rbind()
unlink(tmp, recursive = TRUE)

p <- read_csv("_data/dhc1-haplotype-pools.csv", show_col_types = FALSE) |>
    select(pool, year, gen, logN, f = focal_freq) |>
    left_join(depth, by = "pool") |>
    left_join(read_csv("_data/pool-qc.csv", show_col_types = FALSE) |>
                  filter(set == "time") |> distinct(pool, n_haps),
              by = "pool") |>
    mutate(var_f = f * (1 - f) * (1 / n_haps + 1 / depth),
           cohort = as.integer(gen == "b"))
stopifnot(nrow(p) == 17, !anyNA(p$var_f))

logit <- \(x) log(x / (1 - x))
pairs <- p |>
    select(year, gen, f, var_f, logN, n_haps, depth) |>
    pivot_wider(names_from = gen, values_from = c(f, var_f, logN, n_haps,
                                                  depth)) |>
    filter(!is.na(f_a), !is.na(f_b)) |>
    mutate(change = f_b - f_a,
           se_change = sqrt(var_f_a + var_f_b),
           z = change / se_change,
           dlogit = logit(f_b) - logit(f_a),
           #' Delta method: var(logit f) = var(f) / (f(1-f))^2.
           se_dlogit = sqrt(var_f_a / (f_a * (1 - f_a))^2 +
                                var_f_b / (f_b * (1 - f_b))^2),
           s_implied = exp(dlogit) - 1)

m1 <- lm(f ~ logN, p)
m2 <- lm(f ~ logN + cohort, p)

sink(out)
cat("Size of the Dhc1 SNP's changes between consecutive generations",
    "(`_R/dhc1-magnitude.R`, 2026-12-19).\nPost hoc. f = frequency of",
    "allele T (mapped, mp075). SE from binomial sampling of chromosomes",
    "(2 x males)\nand reads. dlogit = logit(f_b) - logit(f_a) = log(1 + s)",
    "for one generation of constant haploid selection.\n\n")
pairs |>
    transmute(year, f_a, f_b, logN_a, logN_b, change, se_change, z,
              dlogit, se_dlogit, s_implied) |>
    mutate(year = as.integer(year),
           across(where(is.double), \(v) signif(v, 3))) |>
    as.data.frame() |>
    print(row.names = FALSE)
cat("\nPooled over the five pairs: mean dlogit ",
    sprintf("%.2f", mean(pairs$dlogit)), " (SE ",
    sprintf("%.2f", sqrt(sum(pairs$se_dlogit^2)) / nrow(pairs)),
    "); implied s for the mean ",
    sprintf("%.2f", exp(mean(pairs$dlogit)) - 1), ".\n", sep = "")
cat("In every pair the b generation had lower logN than a: ",
    all(pairs$logN_b < pairs$logN_a), "\n", sep = "")
cat("\nlogN slope, all 17 pools: without cohort ",
    sprintf("%.3f (SE %.3f)", coef(m1)[2], summary(m1)$coef[2, 2]),
    "; with cohort ",
    sprintf("%.3f (SE %.3f)", coef(m2)[2], summary(m2)$coef[2, 2]),
    "; cohort coefficient ",
    sprintf("%.3f (SE %.3f)", coef(m2)[3], summary(m2)$coef[3, 2]),
    ".\n", sep = "")
sink()
cat(readLines(out), sep = "\n")
