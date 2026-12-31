#'
#' Joins the checks of the regions of `_R/n21-evidence-regions.R`, applies
#' its passing and ordering rules, and writes `_data/n21-evidence.csv` (one
#' row per region) and `_data/n21-evidence.txt`.
#'
library(tidyverse)
options(width = 200)
rd <- \(x) read_csv(x, show_col_types = FALSE)
L <- rd("_data/n21-evidence-leads.csv")
v <- rd("_data/n21-evidence-variants.csv")
rep <- rd("_data/n21-evidence-repeats.csv")
#' Raw reads, SNP leads (verdicts by `_R/n21-snp-raw-reads.R`) and indel
#' leads (same rule on `_data/indel-raw-reads-n21-summary.csv`).
sn <- rd("_data/n21-snp-raw-reads-evidence.csv") |>
    separate(id, c("contig", "pos"), sep = ":", convert = TRUE) |>
    transmute(type = "SNP", contig, pos, len = 0, side, usable, agrees, holds,
              other, r_raw_map, r_map_cov, r_raw_cov)
ii <- rd("_data/indel-raw-reads-n21-summary.csv") |>
    mutate(contig = str_extract(id, "^CONTIG\\d+"),
           pos = as.numeric(str_match(id, ":(\\d+)")[, 2])) |>
    transmute(type = set, covariate, contig, pos, len, side, usable = pools_10 >= 10,
              agrees = !is.na(r_raw_map) & r_raw_map >= 0.7,
              holds = !is.na(r_raw_cov) & sign(r_raw_cov) == sign(r_map_cov) &
                  abs(r_raw_cov) >= 2 / 3 * abs(r_map_cov),
              other, r_raw_map, r_map_cov, r_raw_cov)
raw <- bind_rows(
    inner_join(select(L, region, type, contig, pos), select(sn, -len),
               by = c("type", "contig", "pos")),
    inner_join(select(L, region, covariate, type, contig, pos, len), ii,
               by = c("covariate", "type", "contig", "pos", "len")))
stopifnot(all(L$region %in% raw$region))
verd <- raw |> summarize(
    raw = {
        g <- (agrees & holds)[usable %in% TRUE]
        if (!length(g)) "no anchor" else if (all(g)) "holds" else if (any(g)) "partly" else "fails"
    },
    anchors = sum(usable %in% TRUE), r_raw = mean(r_raw_cov[usable %in% TRUE]),
    r_raw_map = mean(r_raw_map[usable %in% TRUE]), other = max(other, na.rm = TRUE),
    .by = region)
#' The earlier check of the top-10 SNPs must give the same verdicts.
old <- rd("_data/n21-snp-raw-reads.csv") |> distinct(id, old = verdict) |>
    inner_join(L |> filter(type == "SNP") |> mutate(id = paste0(contig, ":", pos)), by = "id") |>
    left_join(verd, by = "region")
stopifnot(nrow(old) >= 14); print(count(old, old, raw))
#' 17-pool BF of the same variant (NA: not tested there).
cv17 <- c(logN = "logN_snks", logN_lag1 = "logN_lag1_snks")
b17 <- bind_rows(
    read_rds("_data/baypass-bf.rds") |> filter(tag == "mp075") |>
        transmute(type = "SNP", covariate, contig = as.character(contig), pos, len = 0, bf_db),
    read_rds("_data/baypass-bf-indel.rds") |>
        transmute(type = set, covariate, contig = as.character(contig), pos, len, bf_db)) |>
    filter(covariate %in% names(cv17)) |> mutate(covariate = unname(cv17[covariate])) |>
    summarize(bf_17 = max(bf_db), .by = c(type, covariate, contig, pos, len))
con <- rd("_data/n21-evidence-consequences.csv")
E <- L |> left_join(verd, by = "region") |> left_join(rep, by = c("contig", "pos")) |>
    left_join(b17, by = c("type", "covariate", "contig", "pos", "len")) |>
    left_join(v |> summarize(n_snp = sum(type == "SNP"), n_indel = sum(type != "SNP"),
                             close = sum(!lead & abs(r_lead) >= 0.7 &
                                             abs(pos - pos[lead]) <= 100), .by = region),
              by = "region") |>
    left_join(con |> summarize(cons = paste(unique(paste0(cons, if_else(is.na(aa), "", paste0(" (", aa, ")")))),
                                            collapse = "; "), .by = c(contig, pos, type, len)),
              by = c("contig", "pos", "type", "len")) |>
    mutate(passes = copies == 0 & raw == "holds",
           tier = case_when(linked >= 3 ~ 1, linked >= 1 ~ 2, TRUE ~ 3),
           timing = if_else(covariate == "logN_snks", "larval", "adult"),
           lead_id = paste0(contig, ":", format(pos, big.mark = ",", trim = TRUE),
                            if_else(type == "SNP", "", sprintf(" (%+d bp)", as.integer(len))))) |>
    arrange(!passes, tier, desc(abs(r_raw)))
stopifnot(nrow(E) == nrow(L), !anyNA(E$copies), !anyNA(E$raw))
write_csv(E, "_data/n21-evidence.csv")
sink("_data/n21-evidence.txt")
cat("Regions >= 30 dB, 21 pools, with all checks (`_R/n21-evidence-summary.R`; rules in",
    "`_R/n21-evidence-regions.R`)\n\n")
E |> count(timing, repeated = copies > 0, raw) |> as.data.frame() |> print(row.names = FALSE)
cat("\nRegions that pass, in order:\n")
sh <- \(x) x |> transmute(timing, tier, lead = lead_id, type, bf = round(bf_db, 1), bf17 = round(bf_17, 1),
    n, linked, close, span = to - from, r = round(r_cov, 2), loo = round(r_loo, 2),
    raw_r = round(r_raw, 2), anchors, depth = round(rel_depth, 2), cons) |>
    as.data.frame() |> print(row.names = FALSE)
sh(filter(E, passes))
cat("\nOthers:\n")
filter(E, !passes) |> transmute(timing, lead = lead_id, bf = round(bf_db, 1), linked, copies, raw,
                                r_raw = round(r_raw, 2), r = round(r_cov, 2)) |>
    as.data.frame() |> print(row.names = FALSE)
sink()
write_lines(str_remove(read_lines("_data/n21-evidence.txt"), "\\s+$"), "_data/n21-evidence.txt")
