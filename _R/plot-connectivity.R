#'
#' Figure for the January 2027 talk (owner, 2026-12-17): genetic
#' differentiation (pairwise F_ST) between Mývatn sites and between
#' Mývatn and nearby lakes, from `_data/myvatn-site-fst.csv`
#' (`_R/myvatn-site-fst.R`; Hivert et al. 2018 estimator, block-jackknife
#' 95% intervals, pooled minor-allele frequency >= 0.05).
#'
#' Only the 2019 pools (fresh samples): pairs with archived pools (SN
#' generation 1 vs. 2, H-1-11 vs. KS-1-11) carry each archived pool's own
#' excess noise (`_data/pool-excess.txt`), so they don't measure
#' differentiation on the same footing. MyKS-19-B is shown with 40 males
#' assumed: it behaves as a pool of many males, not its recorded 7
#' (`_data/myks-19-b-check.txt`). Distances: straight-line from the
#' MySN-19 sampling point (`_data/full-sample-info.csv`).
#'
#' Writes `_plots/connectivity-fst.pdf` and `_plots/connectivity-fst.svg`.
#'

library(tidyverse)

info <- read_csv("_data/full-sample-info.csv", show_col_types = FALSE) |>
    select(pool = biotech_id, lake, site, lat, lon)
km <- function(lat1, lon1, lat2, lon2) {
    r <- pi / 180
    a <- sin((lat2 - lat1) * r / 2)^2 +
        cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
    2 * 6371 * asin(sqrt(a))
}

fst <- read_csv("_data/myvatn-site-fst.csv", show_col_types = FALSE) |>
    filter(min_maf == 0.05,
           group %in% c("Mývatn sites, 2019; MyKS-19-B as 40 males",
                        "Other lakes, 2019") |
               (group == "Mývatn sites, 2019" &
                    !str_detect(paste(pool1, pool2), "MyKS"))) |>
    left_join(rename_with(info, \(x) paste0(x, "1")), by = "pool1") |>
    left_join(rename_with(info, \(x) paste0(x, "2")), by = "pool2") |>
    mutate(dist = km(lat1, lon1, lat2, lon2),
           kind = if_else(str_starts(group, "Mývatn"),
                          "Between Mývatn sites", "Mývatn vs. nearby lake"),
           other = if_else(kind == "Between Mývatn sites",
                           paste(str_remove(pool1, "-19.*"), "vs.",
                                 str_remove(pool2, "-19.*")),
                           lake2),
           label = sprintf("%s (%.0f km)", other, dist)) |>
    arrange(kind, fst) |>
    mutate(label = fct_inorder(label))
stopifnot(nrow(fst) == 7)

p <- ggplot(fst, aes(fst, label, color = kind)) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0.25,
                  linewidth = 0.5) +
    geom_point(size = 2.4) +
    scale_color_manual(NULL, values = c("#1f6fb4", "#c75b12")) +
    scale_x_continuous(expression(F[ST] ~ "(95% interval)"),
                       limits = c(0, NA)) +
    labs(y = NULL,
         title = expression(italic("T. gracilentus") *
                                ": Mývatn is one population, tied to nearby lakes"),
         caption = paste("2019 pools, 40 males each; F_ST: Hivert et al.",
                         "2018 pool-seq estimator,\nblock-jackknife 95%",
                         "intervals. MyKS-19-B analysed as 40 males (its",
                         "allele frequencies\nbehave as a pool of many",
                         "males). Distances from the SN sampling point.")) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top", legend.justification = "left",
          plot.title = element_text(size = 11),
          plot.caption = element_text(size = 8, hjust = 0, color = "grey35"))

ggsave("_plots/connectivity-fst.pdf", p, width = 7, height = 3.8)
ggsave("_plots/connectivity-fst.svg", p, width = 7, height = 3.8)
print(select(fst, kind, label, fst, lo95, hi95))
