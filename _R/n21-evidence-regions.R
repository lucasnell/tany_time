#'
#' Regions for the evidence summary page (owner, 2026-12-31): SNPs and
#' indels from the 21-pool scan, grouped, for larval (logN_snks) and adult
#' (logN_lag1_snks) abundance.
#'
#' Rules, set before running any new check:
#'   - Variants: median BF >= 20 dB, relative depth >= 0.5.
#'   - Region: variants of one covariate chained when <= 5 kb apart.
#'     Lead: the highest BF (ties by |z|).
#'   - Kept: regions whose lead has BF >= 30 dB. All are checked, not only
#'     the top 10 per covariate as before: 15 larval SNP regions tie at the
#'     BF ceiling, so a top 10 is arbitrary.
#'   - Major checks, on the lead: (1) not in repeated sequence (rule of
#'     `_R/n21-repeat-screen.R`); (2) raw reads "holds" (rule of
#'     `_R/n21-snp-raw-reads.R`: every usable anchor agrees with mapping and
#'     keeps two-thirds of the association).
#'   - Order of those that pass: first by tier, then by the lead's
#'     correlation with abundance in raw reads (mean |r| over anchors), which
#'     isn't capped as BF is. Tier 1: >= 3 other variants >= 20 dB
#'     linked to the lead (|r| >= 0.70) in the region; tier 2: 1-2; tier 3:
#'     none. Gene function plays no part.
#'
#' Writes `_data/n21-evidence-variants.csv` (all variants in the regions) and
#' `_data/n21-evidence-leads.csv` (one row per region).
#'
library(tidyverse)
source("_R/data-dir.R")
source("_R/n21-top-snps.R")
snp <- read_rds("_data/baypass-bf-n21.rds") |>
    mutate(contig = as.character(contig)) |>
    left_join(read_rds("_data/baypass-snp-depth-n21.rds") |>
                  mutate(contig = as.character(contig)) |>
                  select(sub, contig, pos, rel_depth), by = c("sub", "contig", "pos")) |>
    transmute(covariate, type = "SNP", contig = as.character(contig), pos, len = 0L,
              bf_db, z, m_beta, rel_depth)
stopifnot(!anyNA(snp$rel_depth))
det <- map(c("nonhp", "hp"), \(s) data.table::fread(
    tany_dir("indels", paste0("indels-mp075n21-", s, ".details"))) |>
        as_tibble() |> transmute(type = s, contig, pos, ref, alt, rel_depth)) |> list_rbind()
ind <- read_rds("_data/baypass-bf-indel-n21.rds") |>
    mutate(contig = as.character(contig), type = set) |>
    left_join(det, by = c("type", "contig", "pos", "ref", "alt"),
              suffix = c("", ".d")) |>
    select(covariate, type, contig, pos, len, bf_db, z, any_of("m_beta"), rel_depth)
v <- bind_rows(snp, ind) |> filter(bf_db >= 20, rel_depth >= 0.5) |>
    arrange(covariate, contig, pos) |>
    mutate(region = cumsum(covariate != lag(covariate, default = "") |
                               contig != lag(contig, default = "") |
                               pos - lag(pos, default = 0) > 5000)) |>
    group_by(region) |> filter(max(bf_db) >= 30) |> ungroup()

#' Pool frequencies, for |r| with the lead.
d <- load_n21(); f <- d$a / d$n
key <- paste(d$snps$contig, d$snps$pos)
gi <- map(c(nonhp = "nonhp", hp = "hp"), \(s) {
    p <- tany_dir("indels", paste0("indels-mp075n21-", s))
    g <- as.matrix(data.table::fread(paste0(p, ".genobaypass"), header = FALSE))
    x <- data.table::fread(paste0(p, ".details"))
    e <- seq(2, ncol(g), 2)
    list(key = paste(x$contig, x$pos, x$len), f = g[, e] / (g[, e] + g[, e - 1]))
})
fr <- pmap(v, \(type, contig, pos, len, ...) if (type == "SNP")
    f[match(paste(contig, pos), key), ] else
        gi[[type]]$f[match(paste(contig, pos, len), gi[[type]]$key), ])
stopifnot(!any(map_lgl(fr, \(x) all(is.na(x)))))
v <- v |> mutate(i = row_number()) |> group_by(region) |>
    mutate(lead = i == i[order(-bf_db, -abs(z))][1], li = i[lead]) |> ungroup() |>
    mutate(r_lead = map2_dbl(i, li, \(a, b) safe_cor(fr[[a]], fr[[b]])),
           r_cov = map2_dbl(i, covariate, \(a, cv) safe_cor(fr[[a]], covs[[cv]])),
           r_loo = map2_dbl(i, covariate, \(a, cv) {
               r <- map_dbl(seq_along(pools), \(p) safe_cor(fr[[a]][-p], covs[[cv]][-p]))
               r[which.min(abs(r))]
           }),
           freq = map_dbl(fr, \(x) mean(x, na.rm = TRUE))) |>
    select(-i, -li)
write_csv(v, "_data/n21-evidence-variants.csv")
L <- v |> group_by(region) |>
    mutate(from = min(pos), to = max(pos), n = n(),
           linked = sum(abs(r_lead) >= 0.7 & !lead)) |>
    ungroup() |> filter(lead) |> select(-lead, -r_lead) |>
    arrange(covariate, desc(bf_db), desc(abs(z)))
write_csv(L, "_data/n21-evidence-leads.csv")
print(count(L, covariate, type, bf_db > 59.9))
