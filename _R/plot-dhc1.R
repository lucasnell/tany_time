#'
#' Figure for the January 2027 talk (owner, 2026-12-17): the Dhc1 SNP
#' (CONTIG39:4,267,464), the strongest single association with larval
#' abundance (`logN` = logN_larval1): median BF at the ceiling (60 dB) and
#' beyond the POD null in mp050, mp075, and mp100 (2026-11 runs,
#' `TODO.md`); a synonymous SNP (`_data/dhc1-checks.txt`) in the
#' T. gracilentus ortholog of *D. melanogaster* Dhc1 (reciprocal best
#' hit). One locus, not evidence of a genome-wide pattern.
#'
#' Frequencies of the alternate allele per SN pool: mapped (BayPass mp075
#' inputs) and from raw reads anchored either side of the SNP, without
#' mapping (`_data/regions-raw-reads.csv`, `_R/regions-raw-reads.R`).
#' Covariate: log(1 + N), SN trap, the pool's generation
#' (`_data/baypass-covariates.csv`, as in the BayPass runs).
#'
#' Writes `_plots/dhc1-snp.pdf` and `_plots/dhc1-snp.svg`.
#'

library(tidyverse)
library(patchwork)
source("_R/data-dir.R")

ctg <- "CONTIG39"
snp_pos <- 4267464L
pools <- read_lines("_bash/samples/time-pools.txt")

tmp <- tempfile()
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      exdir = tmp)
d <- file.path(tmp, "baypass-inputs_mp075")
mapped <- map(1:3, \(k) {
    det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                      col_names = c("contig", "pos", "ref", "alt"),
                      col_types = "cdcc")
    i <- which(det$contig == ctg & det$pos == snp_pos)
    if (length(i) == 0) return(NULL)
    g <- as.matrix(data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                                     header = FALSE))[i, ]
    tibble(pool = pools, ref = det$ref[i], alt = det$alt[i],
           m_ref = g[seq(1, length(g), 2)], m_alt = g[seq(2, length(g), 2)])
}) |>
    list_rbind()
unlink(tmp, recursive = TRUE)
stopifnot(nrow(mapped) == length(pools))

raw <- read_csv("_data/regions-raw-reads.csv", show_col_types = FALSE) |>
    filter(contig == ctg, pos == snp_pos, pool %in% pools)
stopifnot(all(raw$ref == mapped$ref[1]), all(raw$alt == mapped$alt[1]))

cov <- read_csv("_data/baypass-covariates.csv", show_col_types = FALSE) |>
    select(pool, year, gen, logN)
freqs <- bind_rows(
    mapped |> transmute(pool, source = "Mapped reads",
                        f = m_alt / (m_ref + m_alt), n = m_ref + m_alt),
    raw |> transmute(pool, source = paste0("Raw reads, ", side, " anchor"),
                     f = r_alt / (r_ref + r_alt), n = r_ref + r_alt)) |>
    filter(n > 0) |>
    left_join(cov, by = "pool") |>
    mutate(time = year + if_else(gen == "a", 0.25, 0.75))

r_tab <- freqs |>
    group_by(source) |>
    summarize(r = cor(f, logN), pools = n(), .groups = "drop")
print(r_tab)

cols <- c("Mapped reads" = "#1f2328", "Raw reads, left anchor" = "#1f6fb4",
          "Raw reads, right anchor" = "#c75b12")
shapes <- c("Mapped reads" = 16, "Raw reads, left anchor" = 1,
            "Raw reads, right anchor" = 2)
#' Legend labels carry each source's correlation with the covariate.
labs_r <- setNames(sprintf("%s (r = %.2f)", r_tab$source, r_tab$r),
                   r_tab$source)

pa <- ggplot(freqs, aes(logN, f, color = source, shape = source)) +
    geom_smooth(data = filter(freqs, source == "Mapped reads"),
                method = "lm", formula = y ~ x, se = FALSE,
                color = "grey60", linewidth = 0.5) +
    geom_point(size = 2) +
    scale_color_manual(NULL, values = cols, labels = labs_r) +
    scale_shape_manual(NULL, values = shapes, labels = labs_r) +
    labs(x = "Larval abundance, log(1 + N), SN trap",
         y = paste0("Frequency of allele ", mapped$alt[1])) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", legend.direction = "vertical")

pb <- ggplot(filter(freqs, source == "Mapped reads"), aes(time, f)) +
    geom_point(size = 1.8) +
    scale_x_continuous(limits = c(1990, 2016.5)) +
    labs(x = NULL, y = "Allele frequency\n(mapped)") +
    theme_classic(base_size = 10)
ab <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    filter(year >= 1990, year <= 2016) |>
    mutate(time = year + if_else(gen == "a", 0.25, 0.75))
pc <- ggplot(ab, aes(time, logN)) +
    geom_line(color = "grey60", linewidth = 0.4) +
    geom_point(data = filter(freqs, source == "Mapped reads"),
               aes(time, logN), size = 1.8) +
    scale_x_continuous(limits = c(1990, 2016.5)) +
    labs(x = "Year", y = "log(1 + N)\nSN trap") +
    theme_classic(base_size = 10)

p <- (pa | (pb / pc)) +
    plot_layout(widths = c(1.1, 1)) +
    plot_annotation(
        title = expression("A synonymous SNP in " * italic("Dhc1") *
                               " (dynein heavy chain) tracks larval abundance"),
        caption = paste("CONTIG39:4,267,464; 17 SN pools, 1992-2015.",
                        "BayPass median BF at the ceiling (60 dB) and beyond",
                        "the POD null in all\nthree missing-data settings.",
                        "Raw reads: counted without mapping, from 20-bp",
                        "anchors either side of the SNP.\nA second",
                        "synonymous SNP 72 bp away tracks it across pools",
                        "(r = 0.96)."),
        theme = theme(plot.title = element_text(size = 11),
                      plot.caption = element_text(size = 8, hjust = 0,
                                                  color = "grey35")))
ggsave("_plots/dhc1-snp.pdf", p, width = 8, height = 4.6)
ggsave("_plots/dhc1-snp.svg", p, width = 8, height = 4.6)
