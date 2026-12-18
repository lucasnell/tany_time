#'
#' Figure for the January 2027 talk (owner, 2026-12-18): effective size
#' through the crashes (`_data/ne-bound.csv`, `_R/ne-bound.R`, mp050, the
#' design's data) with abundance, log(1 + N) of the SN + KS traps summed
#' (`_data/tany-abundances-snks.csv`), alongside.
#'
#' Top: abundance by generation; crash generations (SN + KS < 1,000)
#' shaded; generations of the 17 SN pools marked.
#' Bottom: Ne on a log scale.
#'   - Crash generations: one harmonic-mean Ne over all 12 (drawn over
#'     each crash): point estimate and one-sided 97.5% lower bound; and,
#'     for the 4 deepest generations (SN + KS < 100), the lower bound.
#'   - Other generations: lower bound only (drift there is estimated at 0,
#'     so the point estimate is unbounded).
#' The data can't show that drift is concentrated in the crashes (placebo
#' check, `_data/ne-bound.txt`); the bound is what holds even if all drift
#' happened there.
#'
#' Writes `_plots/ne-crash.pdf` and `_plots/ne-crash.svg`.
#'

library(tidyverse)
library(patchwork)

ab <- read_csv("_data/tany-abundances-snks.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(time = year + if_else(gen == "a", 0.25, 0.75)) |>
    filter(year >= 1990, year <= 2016)
ne <- read_csv("_data/ne-bound.csv", show_col_types = FALSE) |>
    filter(tag == "mp050")
prim <- filter(ne, str_detect(crash_def, "primary"))
deep <- filter(ne, crash_def == "SN + KS < 100")
stopifnot(nrow(prim) == 1, nrow(deep) == 1)

pools <- tibble(pool = read_lines("_bash/samples/time-pools.txt")) |>
    mutate(g = as.integer(str_match(pool, "^SN-([12])-")[, 2]),
           yy = as.integer(str_match(pool, "^SN-[12]-([0-9]{2})")[, 2]),
           year = if_else(yy < 70, 2000L + yy, 1900L + yy),
           gen = c("a", "b")[g]) |>
    left_join(ab, by = c("year", "gen"))

#' Runs of consecutive crash generations, as time spans (each generation
#' covers half a year).
spans <- function(lgl) {
    r <- rle(lgl)
    ends <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1
    tibble(start = ab$time[starts[r$values]] - 0.25,
           end = ab$time[ends[r$values]] + 0.25)
}
crash <- spans(ab$N < 1000)
deepest <- spans(ab$N < 100)
#' Crash spans within the pools' range (1992 b to 2015 b), which the
#' estimate covers; normal periods between them.
crash_in <- filter(crash, end > 1992.5, start < 2016)
normal <- tibble(start = c(1992.5, crash_in$end),
                 end = c(crash_in$start, 2016))

shade <- geom_rect(data = crash, aes(xmin = start, xmax = end, ymin = -Inf,
                                     ymax = Inf),
                   inherit.aes = FALSE, fill = "#f3d9c6", alpha = 0.7)
xs <- scale_x_continuous(limits = c(1990, 2017), breaks = seq(1990, 2015, 5))

pa <- ggplot(ab, aes(time, logN)) +
    shade +
    geom_line(color = "grey40", linewidth = 0.5) +
    geom_point(data = pools, aes(time, logN), size = 2, color = "#1f6fb4") +
    xs +
    labs(x = NULL, y = "Abundance\nlog(1 + N), SN + KS") +
    theme_classic(base_size = 11)

ylab <- c(1e3, 3e3, 1e4, 3e4, 1e5)
shade_b <- geom_rect(data = crash, aes(xmin = start, xmax = end, ymin = 2000,
                                       ymax = 2.2e5),
                     inherit.aes = FALSE, fill = "#f3d9c6", alpha = 0.7)
pb <- ggplot() +
    shade_b +
    #' Crash generations: estimate (point) and lower bound (bar end).
    geom_segment(data = crash_in, aes(x = start, xend = end,
                                      y = prim$Ne_crash_est,
                                      yend = prim$Ne_crash_est),
                 color = "#c75b12", linewidth = 1.2) +
    geom_errorbar(data = crash_in, aes(x = (start + end) / 2,
                                       ymin = prim$Ne_crash_lower,
                                       ymax = prim$Ne_crash_est),
                  width = 0.6, color = "#c75b12") +
    #' Deepest generations: lower bound only, with an upward arrow.
    geom_segment(data = filter(deepest, end > 1992.5, start < 2016),
                 aes(x = (start + end) / 2, xend = (start + end) / 2,
                     y = deep$Ne_crash_lower, yend = deep$Ne_crash_lower * 2),
                 color = "#7a2e00",
                 arrow = arrow(length = unit(0.12, "cm"))) +
    geom_point(data = filter(deepest, end > 1992.5, start < 2016),
               aes(x = (start + end) / 2, y = deep$Ne_crash_lower),
               color = "#7a2e00", shape = 95, size = 6) +
    #' Other generations: lower bound only.
    geom_segment(data = normal, aes(x = start, xend = end,
                                    y = prim$Ne_normal_lower,
                                    yend = prim$Ne_normal_lower),
                 color = "#1f6fb4", linewidth = 0.8, linetype = "22") +
    geom_segment(data = normal, aes(x = end - 0.4, xend = end - 0.4,
                                    y = prim$Ne_normal_lower,
                                    yend = prim$Ne_normal_lower * 1.6),
                 color = "#1f6fb4",
                 arrow = arrow(length = unit(0.12, "cm"))) +
    annotate("text", x = 1990.2, y = prim$Ne_normal_lower * 0.85,
             label = sprintf("Other generations: Ne > %s",
                             format(signif(prim$Ne_normal_lower, 2),
                                    big.mark = ",")),
             hjust = 0, vjust = 1, size = 3.2, color = "#1f6fb4") +
    annotate("text", x = 1990.2, y = prim$Ne_crash_est * 1.12,
             label = sprintf("Crash generations: Ne ~ %s (> %s)",
                             format(signif(prim$Ne_crash_est, 2),
                                    big.mark = ","),
                             format(signif(prim$Ne_crash_lower, 2),
                                    big.mark = ",")),
             hjust = 0, vjust = 0, size = 3.2, color = "#c75b12") +
    annotate("text", x = 1990.2, y = deep$Ne_crash_lower * 0.9,
             label = sprintf("4 deepest generations: Ne > %s",
                             format(signif(deep$Ne_crash_lower, 2),
                                    big.mark = ",")),
             hjust = 0, vjust = 1, size = 3.2, color = "#7a2e00") +
    scale_y_log10(breaks = ylab, labels = scales::label_comma(),
                  limits = c(2000, 2.2e5)) +
    xs +
    labs(x = "Year", y = expression("Effective size, " * N[e])) +
    theme_classic(base_size = 11)

p <- (pa / pb) +
    plot_layout(heights = c(1, 1.25)) +
    plot_annotation(
        title = "Effective size stayed above ~9,000 through the crashes",
        caption = paste("Shaded: crash generations (SN + KS < 1,000 midges);",
                        "blue points: generations of the 17 sequenced SN",
                        "pools. Ne from allele-frequency\ndivergence between",
                        "pools (17 pools, 1.02 million SNPs); one estimate",
                        "over all crash generations; lower bounds one-sided",
                        "97.5%,\n1-Mb block bootstrap. The data can't show",
                        "that drift is concentrated in the crashes; the",
                        "bounds hold even if all drift happened there."),
        theme = theme(plot.title = element_text(size = 12),
                      plot.caption = element_text(size = 8, hjust = 0,
                                                  color = "grey35")))
ggsave("_plots/ne-crash.pdf", p, width = 8, height = 6)
ggsave("_plots/ne-crash.svg", p, width = 8, height = 6)
