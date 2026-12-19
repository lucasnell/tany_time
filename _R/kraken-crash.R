#'
#' Microbes and parasites before midge declines (`_R/kraken-crash-design.md`,
#' approved by the owner 2026-12-18; exploratory, low-powered).
#'
#' Per taxon: Δ = a + b log(1 + N)_t + c x + error, with Δ the change in
#' log(1 + N) (SN + KS) from the pool's generation t to t + 1 and x =
#' log10(1 + reads per million total reads). p for c from 10,000
#' Freedman–Lane permutations, two-sided; Benjamini–Hochberg q separately
#' for the 9 primary groups and for the exploratory genus scan.
#'
#' Reads `tany_dir("kraken")` (`<pool>_silva-report.txt`,
#' `<pool>_kraken-report.txt`), `_data/pool-qc.csv`,
#' `_data/pool-qc-extra.csv`, `_data/tany-abundances-snks.csv`.
#' Writes `_data/kraken-crash.csv`, `_data/kraken-crash.txt`, and figures
#' `_plots/kraken-crash-<taxon>.{pdf,svg}` (not tracked) for taxa near
#' significance (design section 6).
#'
#' Section 8 of the design (approved 2026-12-19): load per midge vs.
#' current abundance, x = a + b log(1 + N)_t, permutation p for b (x
#' permuted across pools), checks with mapping rate or year added
#' (Freedman–Lane) and leaving out each pool. Rows with `test == "load"`
#' in the csv; figures `_plots/kraken-load-<taxon>.{pdf,svg}`.
#'

library(tidyverse)
library(patchwork)
source("_R/data-dir.R")
options(width = 175)
set.seed(20261218)

n_perm <- 10000
min_reads <- 10
min_pools <- 5
out_csv <- "_data/kraken-crash.csv"
out_txt <- "_data/kraken-crash.txt"
kraken_dir <- tany_dir("kraken")

pools <- read_lines("_bash/samples/trajectory-pools.txt")
P <- length(pools)



# =============================================================================*
# ---- reports ----
# =============================================================================*

#' As `_R/kraken-summary.R`: names indented 2 spaces per level.
read_report <- function(fn) {
    read_tsv(fn, col_names = c("percent", "clade_reads", "direct_reads",
                               "rank", "taxid", "name"),
             col_types = "cddcic", trim_ws = FALSE, progress = FALSE) |>
        mutate(depth = (nchar(name) - nchar(str_trim(name, "left"))) %/% 2,
               name = str_trim(name))
}
#' Reads in a group: clade reads of each row whose name is one of the
#' group's names and none of whose ancestors is (so nested names, e.g.
#' Entomophthorales within Entomophthoromycotina, aren't counted twice).
group_reads <- function(rep, names) {
    stack <- character(0)
    total <- 0
    for (i in seq_len(nrow(rep))) {
        stack <- c(stack[seq_len(rep$depth[i])], rep$name[i])
        if (rep$name[i] %in% names &&
                !any(head(stack, -1) %in% names)) {
            total <- total + rep$clade_reads[i]
        }
    }
    total
}
classified_total <- \(rep) sum(rep$clade_reads[rep$rank %in% c("U", "R")])

silva_groups <- list(
    Microsporidia = "Microsporidia",
    Entomophthorales = c("Entomophthorales", "Entomophthoromycotina"),
    Apicomplexa = "Apicomplexa",
    Oomycetes = c("Peronosporomycetes", "Oomycota"),
    Nematoda = "Nematoda",
    Mites = c("Acari", "Acariformes", "Parasitiformes"))
pluspf_taxa <- tribble(
    ~taxon,        ~rank, ~name,
    "Wolbachia",   "G",   "Wolbachia",
    "Spiroplasma", "G",   "Spiroplasma",
    #' Viruses are rank R1 (below root) in these reports, not a domain:
    "Viruses",     "R1",  "Viruses")

reports <- map(pools, \(p) {
    s <- read_report(file.path(kraken_dir, paste0(p, "_silva-report.txt")))
    k <- read_report(file.path(kraken_dir, paste0(p, "_kraken-report.txt")))
    list(silva = s, pluspf = k)
}) |> set_names(pools)

map_rate <- bind_rows(
    read_csv("_data/pool-qc.csv", show_col_types = FALSE) |>
        filter(set == "time") |> select(pool, map_rate),
    read_csv("_data/pool-qc-extra.csv", show_col_types = FALSE) |>
        filter(set == "time") |> select(pool, map_rate)) |>
    distinct(pool, .keep_all = TRUE)
stopifnot(all(pools %in% map_rate$pool))

#' Reads per million total reads, from reads in the taxon and reads
#' classified in the report.
per_m_total <- \(reads, tot, p) {
    1e6 * reads / tot * (1 - map_rate$map_rate[match(p, map_rate$pool)])
}

primary <- imap(silva_groups, \(nm, g) {
    map(pools, \(p) {
        r <- reports[[p]]$silva
        tibble(pool = p, taxon = g, source = "SILVA",
               reads = group_reads(r, nm), total = classified_total(r))
    }) |> list_rbind()
}) |>
    list_rbind() |>
    bind_rows(pmap(pluspf_taxa, \(taxon, rank, name) {
        map(pools, \(p) {
            r <- reports[[p]]$pluspf
            tibble(pool = p, taxon = taxon, source = "PlusPF",
                   reads = sum(r$clade_reads[r$rank == rank & r$name == name]),
                   total = classified_total(r))
        }) |> list_rbind()
    }) |> list_rbind()) |>
    mutate(set = "primary")

genera <- map(pools, \(p) {
    r <- reports[[p]]$pluspf
    r |> filter(rank == "G") |>
        transmute(pool = p, taxon = name, source = "PlusPF",
                  reads = clade_reads, total = classified_total(r))
}) |>
    list_rbind() |>
    complete(nesting(taxon, source), pool = pools,
             fill = list(reads = 0)) |>
    group_by(pool) |>
    mutate(total = max(total, na.rm = TRUE)) |>
    ungroup() |>
    mutate(set = "exploratory")

taxa <- bind_rows(primary, genera) |>
    mutate(pm = per_m_total(reads, total, pool), x = log10(1 + pm))



# =============================================================================*
# ---- pools: generation, abundance, outcome ----
# =============================================================================*

ab <- read_csv("_data/tany-abundances-snks.csv", show_col_types = FALSE) |>
    arrange(year, gen) |>
    mutate(g = row_number())
m <- str_match(pools, "^([A-Z]+)-([12])-([0-9]{2})")
pool_df <- tibble(pool = pools, site = m[, 2],
                  gen = c("a", "b")[as.integer(m[, 3])],
                  year = as.integer(m[, 4])) |>
    mutate(year = if_else(year < 70, 2000L + year, 1900L + year)) |>
    left_join(select(ab, year, gen, g, N, logN), by = c("year", "gen")) |>
    mutate(logN_t1 = ab$logN[match(g + 1L, ab$g)],
           logN_t2 = ab$logN[match(g + 2L, ab$g)],
           N_t1 = ab$N[match(g + 1L, ab$g)],
           delta = logN_t1 - logN,
           crash = as.numeric(N_t1 < 1000),
           delta_min2 = pmin(logN_t1, logN_t2) - logN,
           time = year + if_else(gen == "a", 0.25, 0.75)) |>
    left_join(map_rate, by = "pool")
stopifnot(!anyNA(pool_df$delta), !anyNA(pool_df$delta_min2))



# =============================================================================*
# ---- tests ----
# =============================================================================*

#' Freedman–Lane permutation p for c in y ~ logN_t + x (+ year if asked).
fl_test <- function(y, x, z, perm) {
    Z <- cbind(rep(1, length(y)), z)
    X <- cbind(Z, x)
    red <- lm.fit(Z, y)
    fit_r <- y - red$residuals
    XtXi <- solve(crossprod(X))
    k <- ncol(X)
    c_obs <- (XtXi %*% crossprod(X, y))[k, 1]
    Ystar <- fit_r + matrix(red$residuals[perm], nrow = length(y))
    c_perm <- (XtXi %*% crossprod(X, Ystar))[k, ]
    c(c = unname(c_obs), p = (1 + sum(abs(c_perm) >= abs(c_obs) - 1e-12)) /
          (1 + ncol(Ystar)))
}
#' Permutation index matrix (n x n_perm), shared by all taxa.
perm <- replicate(n_perm, sample.int(P))
partial_spearman <- function(y, x, z) {
    ry <- resid(lm(rank(y) ~ rank(z)))
    rx <- resid(lm(rank(x) ~ rank(z)))
    if (sd(rx) == 0) return(NA_real_)
    cor(ry, rx)
}

d <- taxa |>
    left_join(pool_df, by = "pool")
tested <- d |>
    group_by(set, source, taxon) |>
    summarize(pools_ge = sum(reads >= min_reads),
              median_pm = median(pm), max_pm = max(pm),
              .groups = "drop") |>
    mutate(testable = pools_ge >= min_pools)

res <- d |>
    semi_join(filter(tested, testable), by = c("set", "source", "taxon")) |>
    group_by(set, source, taxon) |>
    group_modify(\(g, k) {
        g <- arrange(g, match(pool, pools))
        main <- fl_test(g$delta, g$x, g$logN, perm)
        nol <- fl_test(g$delta, g$x, NULL, perm)
        yr <- fl_test(g$delta, g$x, cbind(g$logN, g$year), perm)
        loo <- map_dbl(seq_len(P), \(i) {
            coef(lm(delta ~ logN + x, data = g[-i, ]))[["x"]]
        })
        tibble(c = main[["c"]], p = main[["p"]],
               partial_rho = partial_spearman(g$delta, g$x, g$logN),
               c_crash = coef(lm(crash ~ logN + x, data = g))[["x"]],
               p_crash = fl_test(g$crash, g$x, g$logN, perm)[["p"]],
               c_min2 = coef(lm(delta_min2 ~ logN + x, data = g))[["x"]],
               p_min2 = fl_test(g$delta_min2, g$x, g$logN, perm)[["p"]],
               c_nologN = nol[["c"]], p_nologN = nol[["p"]],
               c_with_year = yr[["c"]], p_with_year = yr[["p"]],
               c_loo_min = min(loo), c_loo_max = max(loo),
               rho_year = cor(g$x, g$year, method = "spearman"),
               rho_map = cor(g$x, g$map_rate, method = "spearman"),
               rho_logN = cor(g$x, g$logN, method = "spearman"))
    }) |>
    ungroup() |>
    group_by(set) |>
    mutate(q = p.adjust(p, "BH"), n_tested = n()) |>
    ungroup() |>
    left_join(tested, by = c("set", "source", "taxon")) |>
    arrange(set != "primary", p) |>
    mutate(test = "decline", .before = 1)


#' Load per midge vs. current abundance (design section 8). With no
#' nuisance covariate, Freedman–Lane reduces to permuting x across pools.
load_res <- d |>
    semi_join(filter(tested, testable), by = c("set", "source", "taxon")) |>
    group_by(set, source, taxon) |>
    group_modify(\(g, k) {
        g <- arrange(g, match(pool, pools))
        main <- fl_test(g$x, g$logN, NULL, perm)
        mp <- fl_test(g$x, g$logN, g$map_rate, perm)
        yr <- fl_test(g$x, g$logN, g$year, perm)
        loo <- map_dbl(seq_len(P), \(i) {
            coef(lm(x ~ logN, data = g[-i, ]))[["logN"]]
        })
        tibble(b = main[["c"]], p = main[["p"]],
               rho_logN = cor(g$x, g$logN, method = "spearman"),
               b_with_map = mp[["c"]], p_with_map = mp[["p"]],
               b_with_year = yr[["c"]], p_with_year = yr[["p"]],
               b_loo_min = min(loo), b_loo_max = max(loo),
               rho_year = cor(g$x, g$year, method = "spearman"),
               rho_map = cor(g$x, g$map_rate, method = "spearman"))
    }) |>
    ungroup() |>
    group_by(set) |>
    mutate(q = p.adjust(p, "BH"), n_tested = n()) |>
    ungroup() |>
    left_join(tested, by = c("set", "source", "taxon")) |>
    arrange(set != "primary", p) |>
    mutate(test = "load", .before = 1)

write_csv(bind_rows(res, load_res), out_csv)



# =============================================================================*
# ---- figures for taxa near significance ----
# =============================================================================*

fig_taxa <- bind_rows(
    res |> filter(set == "primary", p <= 0.10),
    res |> filter(set == "exploratory", p <= 0.01) |> slice_min(p, n = 5,
                                                                 with_ties = FALSE))
ab_t <- ab |>
    mutate(time = year + if_else(gen == "a", 0.25, 0.75)) |>
    filter(year >= 1975, year <= 2017)
for (i in seq_len(nrow(fig_taxa))) {
    r <- fig_taxa[i, ]
    g <- d |> filter(set == r$set, source == r$source, taxon == r$taxon)
    fit <- lm(delta ~ logN + x, data = g)
    line <- tibble(x = range(g$x)) |>
        mutate(delta = coef(fit)[[1]] + coef(fit)[["logN"]] * mean(g$logN) +
                   coef(fit)[["x"]] * x)
    pa <- ggplot(g, aes(x, delta)) +
        geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
        geom_line(data = line, color = "grey40") +
        geom_point(aes(fill = logN), shape = 21, size = 2.6) +
        scale_fill_viridis_c("log(1 + N)\nat t", option = "C") +
        labs(x = sprintf("%s: log10(1 + reads per million)", r$taxon),
             y = "Change in log(1 + N), t to t + 1") +
        theme_classic(base_size = 10)
    pb <- ggplot(ab_t, aes(time, logN)) +
        geom_line(color = "grey60", linewidth = 0.4) +
        geom_point(data = g, aes(time, logN, size = x), shape = 21,
                   fill = "#c75b12", alpha = 0.8) +
        scale_size_area(sprintf("%s\nlog10(1 + rpm)", r$taxon),
                        max_size = 5) +
        labs(x = "Year", y = "log(1 + N), SN + KS") +
        theme_classic(base_size = 10)
    p <- (pa | pb) +
        plot_annotation(
            title = sprintf("%s reads and the next generation's change in abundance (exploratory)",
                            r$taxon),
            caption = sprintf(paste("%s set, %d taxa tested. Effect c = %.2f",
                                    "per log10 unit (abundance at t held",
                                    "fixed); permutation p = %.3f, q = %.2f.",
                                    "\n21 pools (17 SN, 4 KS/H); reads from",
                                    "%s; %s at >= %d reads in %d pools.",
                                    "Low power: a hypothesis, not a result."),
                              str_to_sentence(r$set), r$n_tested, r$c, r$p,
                              r$q, r$source, r$taxon, min_reads,
                              r$pools_ge),
            theme = theme(plot.title = element_text(size = 11),
                          plot.caption = element_text(size = 8, hjust = 0,
                                                      color = "grey35")))
    nm <- str_replace_all(tolower(r$taxon), "[^a-z0-9]+", "-")
    ggsave(sprintf("_plots/kraken-crash-%s.pdf", nm), p, width = 9, height = 4)
    ggsave(sprintf("_plots/kraken-crash-%s.svg", nm), p, width = 9, height = 4)
}

load_fig <- bind_rows(
    load_res |> filter(set == "primary", p <= 0.10),
    load_res |> filter(set == "exploratory", p <= 0.01) |>
        slice_min(p, n = 5, with_ties = FALSE))
for (i in seq_len(nrow(load_fig))) {
    r <- load_fig[i, ]
    g <- d |> filter(set == r$set, source == r$source, taxon == r$taxon)
    pa <- ggplot(g, aes(logN, x)) +
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                    color = "grey40", linewidth = 0.5) +
        geom_point(aes(fill = map_rate), shape = 21, size = 2.6) +
        scale_fill_viridis_c("Mapping\nrate", option = "C") +
        labs(x = "log(1 + N) at t, SN + KS",
             y = sprintf("%s: log10(1 + reads per million)", r$taxon)) +
        theme_classic(base_size = 10)
    pb <- ggplot(ab_t, aes(time, logN)) +
        geom_line(color = "grey60", linewidth = 0.4) +
        geom_point(data = g, aes(time, logN, size = x), shape = 21,
                   fill = "#c75b12", alpha = 0.8) +
        scale_size_area(sprintf("%s\nlog10(1 + rpm)", r$taxon),
                        max_size = 5) +
        labs(x = "Year", y = "log(1 + N), SN + KS") +
        theme_classic(base_size = 10)
    p <- (pa | pb) +
        plot_annotation(
            title = sprintf("%s load per midge and midge abundance (exploratory)",
                            r$taxon),
            caption = sprintf(paste("%s set, %d taxa tested. Slope b = %.3f",
                                    "log10 units per unit log(1 + N);",
                                    "permutation p = %.3f, q = %.2f.",
                                    "\n21 pools (17 SN, 4 KS/H), rinsed",
                                    "males; reads from %s; %s at >= %d",
                                    "reads in %d pools. Low power: a",
                                    "hypothesis, not a result."),
                              str_to_sentence(r$set), r$n_tested, r$b, r$p,
                              r$q, r$source, r$taxon, min_reads,
                              r$pools_ge),
            theme = theme(plot.title = element_text(size = 11),
                          plot.caption = element_text(size = 8, hjust = 0,
                                                      color = "grey35")))
    nm <- str_replace_all(tolower(r$taxon), "[^a-z0-9]+", "-")
    ggsave(sprintf("_plots/kraken-load-%s.pdf", nm), p, width = 9, height = 4)
    ggsave(sprintf("_plots/kraken-load-%s.svg", nm), p, width = 9, height = 4)
}



# =============================================================================*
# ---- report ----
# =============================================================================*

fmt <- \(x) mutate(x, across(where(is.double) & !any_of(c("year", "N")),
                              \(v) signif(v, 3)))
sink(out_txt)
cat("Microbes and parasites before midge declines (_R/kraken-crash.R;",
    "design _R/kraken-crash-design.md,\napproved 2026-12-18; exploratory,",
    "low power)\n\n")
cat("Model per taxon: delta = a + b log(1 + N)_t + c x; delta = log(1 + N)",
    "at t + 1 minus at t (SN + KS);\nx = log10(1 + reads per million total",
    "reads). p: two-sided Freedman-Lane permutation,", n_perm,
    "permutations;\nq: Benjamini-Hochberg within set. c < 0: more reads",
    "before a fall. 21 pools.\n")
cat("c_nologN, p_nologN: the same test without log(1 + N)_t (sensitivity,",
    "owner 2026-12-19).\nThe term is in the model because delta depends on",
    "log(1 + N)_t through the cycle\n(12% of its variance over 1977-2023,",
    "5% in these 21 pools), not because x needs\nit: x is a load per",
    "midge, so a taxon that merely tracks midge numbers is flat.\n\n")
cat("Pools: outcome and current abundance\n")
pool_df |>
    select(pool, year, gen, N, logN, delta, crash, delta_min2, map_rate) |>
    fmt() |> mutate(year = as.integer(year), N = as.integer(N)) |>
    as.data.frame() |> print(row.names = FALSE)
cat("\n== Primary groups: reads >= ", min_reads, " in how many pools, and",
    " results\n", sep = "")
tested |> filter(set == "primary") |>
    select(source, taxon, pools_ge, median_pm, max_pm, testable) |>
    fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\n")
res |> filter(set == "primary") |>
    select(source, taxon, c, p, q, partial_rho, p_crash, p_min2,
           c_nologN, p_nologN, c_with_year, p_with_year, c_loo_min,
           c_loo_max, rho_year, rho_map, rho_logN) |>
    fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\n== Exploratory genera (PlusPF, >= ", min_reads, " reads in >= ",
    min_pools, " pools): ", sum(res$set == "exploratory"),
    " tested; the 15 smallest p\n", sep = "")
res |> filter(set == "exploratory") |> slice_head(n = 15) |>
    select(taxon, pools_ge, c, p, q, partial_rho, p_crash, p_min2,
           c_nologN, p_nologN, p_with_year, c_loo_min, c_loo_max,
           rho_year, rho_map, rho_logN) |>
    fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\nFigures (design section 6):",
    if (nrow(fig_taxa) == 0) "none" else paste(fig_taxa$taxon, collapse = ", "),
    "\n")
cat("Exploratory p-values: share of tested genera with p <= 0.05:",
    round(mean(res$p[res$set == "exploratory"] <= 0.05), 3),
    "(0.05 expected with no relation)\n")
cat("\n\n== Load per midge vs. current abundance (design section 8,",
    "approved 2026-12-19)\n")
cat("Model per taxon: x = a + b log(1 + N)_t. Samples are rinsed males, so",
    "x is a load per midge;\nb != 0: load changes with midge density.",
    "p: two-sided, x permuted across pools,", n_perm, "permutations;\n",
    "checks: b with mapping rate or year added (Freedman-Lane), b leaving",
    "out each pool.\n\n")
cat("Primary groups\n")
load_res |> filter(set == "primary") |>
    select(source, taxon, pools_ge, b, p, q, rho_logN, b_with_map,
           p_with_map, b_with_year, p_with_year, b_loo_min, b_loo_max,
           rho_year, rho_map) |>
    fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\nExploratory genera: ", sum(load_res$set == "exploratory"),
    " tested; the 15 smallest p\n", sep = "")
load_res |> filter(set == "exploratory") |> slice_head(n = 15) |>
    select(taxon, pools_ge, b, p, q, rho_logN, b_with_map, p_with_map,
           p_with_year, b_loo_min, b_loo_max, rho_year, rho_map) |>
    fmt() |> as.data.frame() |> print(row.names = FALSE)
cat("\nFigures:",
    if (nrow(load_fig) == 0) "none" else paste(load_fig$taxon, collapse = ", "),
    "\n")
cat("Exploratory p-values: share of tested genera with p <= 0.05:",
    round(mean(load_res$p[load_res$set == "exploratory"] <= 0.05), 3),
    "(0.05 expected with no relation)\n")
sink()
read_lines(out_txt) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_txt)
cat(read_lines(out_txt), sep = "\n")
