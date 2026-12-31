#'
#' Report page of the best-supported regions of the 21-pool scan (owner,
#' 2026-12-31): `_data/n21-evidence.csv` (`_R/n21-evidence-summary.R`), genes,
#' and hand-written notes (`_R/n21-evidence-notes.json`: gene functions,
#' extra evidence, hypotheses; update by hand if the list changes), put into
#' `_R/n21-evidence-report.html.in` -> `_plots/n21-evidence-report.html`.
#'
library(tidyverse)
library(jsonlite)
rd <- \(x) read_csv(x, show_col_types = FALSE)
A <- rd("_data/n21-evidence.csv")
E <- filter(A, passes) |> mutate(rank = row_number(), key = paste0(contig, ":", pos))
notes <- read_json("_R/n21-evidence-notes.json")
stopifnot(setequal(names(notes), E$key))
v <- rd("_data/n21-evidence-variants.csv")
con <- rd("_data/n21-evidence-consequences.csv")

fbl <- \(f) { l <- read_lines(f); I(l[!str_starts(l, "#") & l != ""]) }
uni <- read_tsv(fbl("~/_data/flybase/fbgn_NAseq_Uniprot_fb_2026_03.tsv.gz"), col_names = FALSE,
                col_select = 1:6, col_types = cols(.default = "c"), quote = "") |>
    set_names(c("sym", "org", "fbgn", "n1", "n2", "uniprot")) |>
    filter(org == "Dmel", !is.na(uniprot)) |> arrange(fbgn) |>
    distinct(uniprot, .keep_all = TRUE) |> select(uniprot, fbgn, sym)
full <- read_tsv(fbl("~/_data/flybase/fb_synonym_fb_2026_03.tsv.gz"), col_names = FALSE,
                 col_select = 1:4, col_types = cols(.default = "c"), quote = "") |>
    set_names(c("fbgn", "org", "s", "full")) |> filter(org == "Dmel") |>
    distinct(fbgn, .keep_all = TRUE) |> select(fbgn, full)
G <- rd("_data/n21-evidence-genes.csv") |> filter(region %in% E$region) |>
    left_join(uni, by = "uniprot") |> left_join(full, by = "fbgn")
stopifnot(all(is.na(G$uniprot) | !is.na(G$fbgn)), all(is.na(G$ag_uniprot) | nchar(G$agap) == 10))

n0 <- \(x) format(x, big.mark = ",", trim = TRUE)
f2 <- \(x) str_replace(sprintf("%.2f", x), "-", "\u2212")
f1 <- \(x) str_replace(sprintf("%.1f", x), "-", "\u2212")
short <- \(g) str_extract(g, "g_\\d+")
item <- function(i) {
    e <- E[i, ]; nt <- notes[[e$key]]
    vv <- filter(v, region == e$region)
    lk <- filter(vv, !lead, abs(r_lead) >= 0.7)
    g <- filter(G, region == e$region)
    aa <- vv |> filter(lead | abs(r_lead) >= 0.7) |>
        inner_join(filter(con, cons == "amino-acid change"), by = c("contig", "pos", "type", "len"))
    pro <- c(
        sprintf("Median BF %s dB with 21 pools%s.", f1(e$bf_db),
                if (e$bf_db > 59.9) ", the most that BayPass can report here" else ""),
        sprintf("Holds in raw reads: r with abundance is %s there, and %s mapped.",
                f2(e$r_raw), f2(e$r_cov)),
        if (nrow(lk) > 0) sprintf(
            "%d other %s \u2265 20 dB %s linked to the top one (|r| \u2265 0.70)%s.", nrow(lk),
            if (nrow(lk) == 1) "variant" else "variants", if (nrow(lk) == 1) "is" else "are",
            if (nrow(lk) == 1 && lk$type != "SNP") "; it is an indel" else if (any(lk$type != "SNP")) sprintf(", including %d %s", sum(lk$type != "SNP"),
                if (sum(lk$type != "SNP") == 1) "indel" else "indels") else ""),
        if (nrow(aa) > 0 && !length(grep("amino acid", unlist(nt$`for`))))
            sprintf("Changes an amino acid: %s.", paste(unique(paste0(aa$aa, " in ", short(aa$gene))), collapse = "; ")),
        if (!is.na(e$bf_17) && e$bf_17 >= 20)
            sprintf("Also strong with the original 17 pools (%s dB), but those pools are among the 21.", f1(e$bf_17)),
        unlist(nt$`for`))
    anti <- c(
        if (nrow(lk) == 0) "No other variant \u2265 20 dB is linked to it.",
        if (nrow(lk) > 0 && e$close == nrow(lk)) sprintf(
            "%s within 100 bp of the top one, so together they are one signal.",
            if (nrow(lk) == 1) "The linked variant is" else "The linked variants are all"),
        if (is.na(e$bf_17)) "Not tested with the original 17 pools." else if (e$bf_17 < 20)
            sprintf("Weaker with the original 17 pools (%s dB).", f1(e$bf_17)),
        if (abs(e$r_raw) < 0.5) "The association is modest in raw reads (|r| < 0.50).",
        if (abs(e$r_loo) < 0.5) sprintf("Weaker without one pool: mapped r goes from %s to %s.", f2(e$r_cov), f2(e$r_loo)),
        if (e$anchors < 2) "Raw reads could be checked from one side only.",
        if (e$rel_depth < 0.7) sprintf("Low read depth (%s of the genome's median).", f2(e$rel_depth)),
        if (e$type == "hp") "A homopolymer indel, the type most prone to sequencing errors.",
        if (e$key == "CONTIG43:1725172") "Also 24.0 dB for larval abundance, so the timing isn't clear.",
        unlist(nt$against))
    lead_cons <- con |> filter(contig == e$contig, pos == e$pos, type == e$type, len == e$len)
    list(rank = i, id = e$key, timing = e$timing, tier = e$tier, lead = e$lead_id,
         where = if (e$to > e$from) sprintf("%s:%s\u2013%s", e$contig, n0(e$from), n0(e$to)) else e$lead_id,
         single = e$to == e$from, kind = if (e$type == "SNP") "SNP" else "indel",
         n_snp = e$n_snp, n_indel = e$n_indel, linked = nrow(lk),
         bf = round(e$bf_db, 1), bf17 = if (is.na(e$bf_17)) NULL else round(e$bf_17, 1),
         r_raw = round(e$r_raw, 2), r_map = round(e$r_cov, 2),
         cons = paste(unique(lead_cons$cons), collapse = "; "),
         fn = nt$fn, pro = as.list(pro), anti = as.list(anti),
         hyp = nt$hyp,
         genes = pmap(g, \(gene, dist, fbgn, sym, full, pident, rbh, agap, ag_pident, ag_rbh, ...) list(
             g = short(gene), dist = dist, fbgn = if (!is.na(fbgn)) fbgn, sym = if (!is.na(fbgn)) sym,
             full = if (!is.na(full)) full, pid = if (!is.na(fbgn)) round(pident), rbh = isTRUE(rbh),
             agap = if (!is.na(agap)) agap, apid = if (!is.na(agap)) round(ag_pident),
             arbh = isTRUE(ag_rbh))))
}
items <- map(seq_len(nrow(E)), item)
fun <- A |> summarize(all = n(), unrep = sum(copies == 0), pass = sum(passes), .by = timing)
fail <- A |> filter(!passes) |> arrange(desc(bf_db), desc(abs(z))) |>
    transmute(lead = lead_id, timing, bf = round(bf_db, 1),
              why = case_when(copies > 0 ~ sprintf("Repeated sequence (%d other %s)", copies,
                                                   if_else(copies == 1, "copy", "copies")),
                              raw == "partly" ~ "Holds from one side only in raw reads",
                              raw == "fails" ~ "Doesn't hold in raw reads",
                              TRUE ~ "Couldn't be checked in raw reads"))
D <- list(items = items, funnel = fun, fail = fail)
js <- toJSON(D, auto_unbox = TRUE, null = "null", digits = NA) |> str_replace_all("</", "<\\\\/")
tmpl <- read_file("_R/n21-evidence-report.html.in")
stopifnot(str_count(tmpl, fixed("/*DATA*/")) == 1)
write_file(str_replace(tmpl, fixed("/*DATA*/"), \(m) js), "_plots/n21-evidence-report.html")
print(fun); cat(nrow(E), "pass;", nrow(fail), "don't\n")
