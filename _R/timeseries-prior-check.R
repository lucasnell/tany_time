#'
#' Prior predictive check of the trajectory model (`_R/timeseries-design.md`,
#' sections 2 and 5): do frequencies simulated from the priors span
#' plausible trajectories, without mass piled at 0 or 1?
#'
#' Priors (stage 2): a ~ N(logit of the SNP's mean frequency, 1.5);
#' b ~ N(0, 0.026) per generation; s ~ N(0, 0.05). The SNP's mean frequency
#' is drawn from the pooled reference-allele frequencies of the mp075
#' BayPass SNPs (subsample 1) with minor-allele frequency >= 0.05. Then
#' p_j = inv_logit(a + s C_j + b tg_j) at the 21 trajectory pools'
#' generations (`_bash/samples/trajectory-pools.txt`).
#'
#' Reported: share of p_j below 0.01 / above 0.99 (and 0.05 / 0.95), the
#' distribution of p_j and of each SNP's range over pools, with the same
#' summaries for a prior without the trend and selection terms (a alone)
#' for reference. Writes `_data/timeseries-prior-check.txt` and
#' `_plots/timeseries-prior-check.pdf`.
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")
source("_bash/bin/tsim-functions.R")

set.seed(1915830541)
N_DRAWS <- 20000
A_SD <- 1.5
B_SD <- 0.026  # owner, 2026-12-13 (was 0.05; span now 78 generations)
S_SD <- 0.05

gens <- tsim_generations(read_csv("_data/tany-abundances.csv",
                                  show_col_types = FALSE))
pools <- read_lines("_bash/samples/trajectory-pools.txt")
pinfo <- tsim_pool_info(pools, rep(80, length(pools)), rep(0, length(pools)),
                        gens)

#' Observed mean frequencies (pooled over pools with data):
tmp <- tempfile()
dir.create(tmp)
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      files = "baypass-inputs_mp075/tany.genobaypass.sub1", exdir = tmp)
geno <- as.matrix(data.table::fread(
    file.path(tmp, "baypass-inputs_mp075/tany.genobaypass.sub1"),
    header = FALSE))
ref <- geno[, seq(1, ncol(geno), 2)]
alt <- geno[, seq(2, ncol(geno), 2)]
fbar <- rowSums(ref) / rowSums(ref + alt)
fbar <- fbar[pmin(fbar, 1 - fbar) >= 0.05]

draw <- function(with_terms) {
    a_mean <- qlogis(sample(fbar, N_DRAWS, replace = TRUE))
    a <- rnorm(N_DRAWS, a_mean, A_SD)
    b <- if (with_terms) rnorm(N_DRAWS, 0, B_SD) else rep(0, N_DRAWS)
    s <- if (with_terms) rnorm(N_DRAWS, 0, S_SD) else rep(0, N_DRAWS)
    eta <- outer(a, rep(1, nrow(pinfo))) + outer(s, pinfo$C) +
        outer(b, pinfo$tg)
    plogis(eta)
}
P_full <- draw(TRUE)
P_a <- draw(FALSE)

summ <- function(P, label) {
    rng <- apply(P, 1, \(x) diff(range(x)))
    tibble(prior = label,
           below_0.01 = mean(P < 0.01), above_0.99 = mean(P > 0.99),
           below_0.05 = mean(P < 0.05), above_0.95 = mean(P > 0.95),
           p_q05 = quantile(P, 0.05), p_q50 = median(P),
           p_q95 = quantile(P, 0.95),
           range_median = median(rng), range_q90 = quantile(rng, 0.9),
           snps_fixed_somewhere = mean(apply(P, 1, \(x) any(x < 0.01 |
                                                             x > 0.99))))
}
out <- bind_rows(summ(P_full, "a, b, s (model)"), summ(P_a, "a alone"))

out_file <- "_data/timeseries-prior-check.txt"
sink(out_file)
cat("== Prior predictive check:", N_DRAWS, "SNPs,", nrow(pinfo),
    "pools; observed mean frequencies from", length(fbar), "mp075 SNPs\n")
cat("Priors: a ~ N(logit mean freq,", A_SD, "); b ~ N(0,", B_SD,
    "); s ~ N(0,", S_SD, ")\n")
cat(sprintf("C at the pools: %.1f to %.1f; tg: %.1f to %.1f generations\n\n",
            min(pinfo$C), max(pinfo$C), min(pinfo$tg), max(pinfo$tg)))
out |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    pivot_longer(-prior) |>
    pivot_wider(names_from = prior, values_from = value) |>
    as.data.frame() |>
    print()
cat("\nObserved pooled minor-allele frequencies are >= 0.05 by the filter.\n")
sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)

pdf("_plots/timeseries-prior-check.pdf", width = 8, height = 4)
par(mfrow = c(1, 2))
hist(P_full, breaks = 50, main = "p at pools, prior a, b, s", xlab = "p")
o <- order(pinfo$g)
plot(range(pinfo$g), c(0, 1), type = "n", xlab = "generation",
     ylab = "p", main = "40 prior trajectories")
for (i in 1:40) lines(pinfo$g[o], P_full[i, o], col = adjustcolor(1, 0.4))
invisible(dev.off())
