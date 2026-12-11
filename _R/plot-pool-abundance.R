#'
#' SN trap abundance, log(1 + N), by generation (1977-2015; small gray
#' points), with the
#' generations of the 17 SN time-series pools (filled points) and of the 5
#' non-SN Mývatn pools predicted to pass pool QC (open points; owner,
#' 2026-12-11; prediction from coverage in `TODO.md`).
#'
#' Writes `_plots/pool-abundance.pdf`.
#'

library(tidyverse)

abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE) |>
    mutate(time = year + if_else(gen == "a", 0.25, 0.75))

#' Pool name -> year and generation (`SN-2-07_S31`: generation 2 = b,
#' 2007; years < 70 are 2000s).
pool_gen <- function(pool) {
    x <- str_match(pool, "^([A-Z]+)-([12])-([0-9]{2})")
    yy <- as.integer(x[, 4])
    tibble(pool = str_remove(pool, "_S[0-9]+$"), site = x[, 2],
           year = if_else(yy < 70, 2000L + yy, 1900L + yy),
           gen = if_else(x[, 3] == "1", "a", "b"))
}

sn <- pool_gen(read_lines("_bash/samples/time-pools.txt")) |>
    mutate(set = "SN pools in the analysis (17)")
non_sn <- pool_gen(c("KS-1-77_S47", "H-1-06_S42", "KS-2-09-B_S48",
                     "H-1-11_S9", "KS-1-11_S45")) |>
    mutate(set = "Non-SN pools predicted to pass QC (5)")

pts <- bind_rows(sn, non_sn) |>
    left_join(abund, by = c("year", "gen")) |>
    mutate(set = factor(set, levels = c("SN pools in the analysis (17)",
                                        "Non-SN pools predicted to pass QC (5)")))
stopifnot(nrow(pts) == 22, !anyNA(pts$logN))

#' The two 2011 a pools share a generation: offset them slightly so both
#' show.
pts <- pts |>
    group_by(year, gen) |>
    mutate(time = time + (row_number() - (n() + 1) / 2) * 0.35) |>
    ungroup()

lab <- pts |>
    filter(site != "SN") |>
    group_by(year, gen) |>
    summarize(time = mean(time), logN = first(logN),
              label = paste(pool, collapse = ", "), .groups = "drop")

ink <- "#1f2328"
p <- ggplot(abund, aes(time, logN)) +
    geom_line(color = "grey70", linewidth = 0.4) +
    geom_point(color = "grey60", size = 0.8) +
    geom_point(data = pts, aes(fill = set), shape = 21, size = 2.4,
               color = ink, stroke = 0.7) +
    geom_text(data = lab, aes(label = label), size = 2.6, color = ink,
              vjust = 2.1) +
    scale_fill_manual(NULL, values = c(ink, "white")) +
    scale_x_continuous("Year", breaks = seq(1980, 2015, 5)) +
    scale_y_continuous("log(1 + N), SN trap",
                       expand = expansion(mult = c(0.12, 0.05))) +
    labs(title = expression(italic("T. gracilentus") *
                                " abundance at SN and the generations of sequenced pools"),
         caption = paste("Two generations per year (a: before mid-July, b:",
                         "after). Non-SN pools are from sites KS and H;",
                         "their QC is predicted from coverage, not yet run.")) +
    theme_classic(base_size = 10) +
    theme(legend.position = "top", legend.justification = "left",
          plot.title = element_text(size = 10),
          plot.caption = element_text(size = 7.5, hjust = 0, color = "grey35"),
          axis.line = element_line(color = "grey60", linewidth = 0.3),
          axis.ticks = element_line(color = "grey60", linewidth = 0.3))

ggsave("_plots/pool-abundance.pdf", p, width = 7.5, height = 3.6)
