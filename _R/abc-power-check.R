#'
#' How deep must crashes be for the ABC to tell crash-driven from constant
#' Ne, and do drift statistics aimed at that contrast help? (Owner,
#' 2026-12-16; items 7 and 8 of the 2026-12-15 discussion, `TODO.md`.)
#' Simulations only: observed statistics aren't read, so nothing here
#' depends on the observed result.
#'
#' Main reference table (`abc-main-*`, 10,000 per model; 235 statistics
#' without SN-1-95, as `_R/abc-analysis.R`).
#'
#' Signal size per simulation: D = Σ_g 1 / (2 Ne_g) over the generations
#' g between the first and last SN pool in use (g = 32, ..., 77, i.e.
#' (31, 77]), the drift expected over the sampled span. Under constant Ne
#' it's 46 / (2 Ne_c). Also the share of D from the 6 generations with
#' the lowest trap counts in the span ("crash share"): 6 / 46 = 0.13
#' under constant Ne.
#'
#' Drift statistics (item 8), from each simulation's 136 pairwise F_ST
#' among the 17 pools (Δ_jk), by least squares as in `_R/ne-model-check.R`:
#'   A: Δ_jk = e_j + e_k + b × (generations apart)
#'   B: Δ_jk = e_j + e_k + c × Σ_u 1 / (N_u + m), u = t_j, ..., t_k − 1,
#'      N_u the SN trap count, m = 1, 10, 100
#'   A + B (m = 10)
#' Statistics: b (A), c (B, each m), log(SSE_A / SSE_B) (each m), b and c
#' of A + B, and the 17 excesses e_j of A (26 in all).
#'
#' Forests (`abcrf`, 1,000 trees, LDA axes of the 235 statistics added, as
#' `abcrf`'s lda = TRUE does; `_R/abc-analysis.R`):
#'   1. M1 vs. M4 (no immigration): the 235 statistics; 235 + 26; the 26
#'      alone. Out-of-bag (OOB) error overall, and P(called M1) by D bin
#'      for M1 and for M4 simulations, so detection can be compared at
#'      matched total drift.
#'   2. Crash-driven (M1, M2, M5) vs. constant (M3, M4), all 50,000: the
#'      235 statistics and 235 + 26.
#'
#' Writes `_data/abc-power-check.txt`.
#'

library(tidyverse)
library(abcrf)

source("_R/data-dir.R")

out_file <- "_data/abc-power-check.txt"
sink(out_file, split = TRUE)
options(width = 120)

N_TREE <- 1000L
N_CORES <- max(parallel::detectCores() - 1L, 1L)
set.seed(1747023611)

say <- function(...) cat(..., "\n", sep = "")
show_df <- function(x) print(as.data.frame(x), row.names = FALSE)

abc_dir <- tany_dir("abc")
in_dir <- file.path(abc_dir, "abc-inputs")
pools_all <- read_tsv(file.path(in_dir, "pools.tsv"), show_col_types = FALSE)
trap <- as.numeric(read_lines(file.path(in_dir, "trap.txt")))
stopifnot(length(trap) == 78)
pools <- pools_all |> filter(pool != "SN-1-95_S59")
J <- nrow(pools)
stopifnot(J == 17)



# =============================================================================*
# ---- reference table ----
# =============================================================================*


ref <- list.files(file.path(abc_dir, "sims"),
                  "^abc-main-M[1-5]-b\\d+\\.tsv\\.gz$", full.names = TRUE) |>
    map(\(f) read_tsv(f, show_col_types = FALSE, progress = FALSE,
                      col_types = cols(model = "c", .default = "d"))) |>
    list_rbind()
stopifnot(nrow(ref) == 50000)
stat_cols <- names(ref) |>
    str_subset("^(pi|thw|tdr|rare|fc|fst)_") |>
    str_subset(fixed("SN-1-95_S59"), negate = TRUE)
stopifnot(length(stat_cols) == 235)
bad <- !apply(is.finite(as.matrix(ref[, stat_cols])), 1, all)
say("== Reference table: ", nrow(ref), " simulations; dropped (non-finite ",
    "statistics): ", sum(bad))
ref <- ref[!bad, ]



# =============================================================================*
# ---- signal size per simulation ----
# =============================================================================*


g_first <- min(pools$gen)
g_last <- max(pools$gen)
span <- (g_first + 1L):g_last            # generations, 0-based
n_span <- length(span)
low6 <- span[order(trap[span + 1L])[1:6]]

ne_mat <- function(x) {
    crash <- !is.na(x$scale)
    out <- matrix(NA_real_, nrow(x), n_span)
    out[crash, ] <- x$floor[crash] +
        outer(x$scale[crash], trap[span + 1L])
    out[!crash, ] <- x$Ne_c[!crash]
    pmax(out, 1)
}
ne <- ne_mat(ref)
inv <- 1 / (2 * ne)
ref$D <- rowSums(inv)
ref$crash_share <- rowSums(inv[, match(low6, span), drop = FALSE]) / ref$D
ref$min_ne <- apply(ne, 1, min)
rm(ne, inv)

say("\nSpan: generations ", g_first + 1L, "-", g_last, " (", n_span,
    "); the 6 with the lowest trap counts: ", paste(low6, collapse = ", "),
    " (trap counts ", paste(trap[low6 + 1L], collapse = ", "), ")")
say("Crash share of D under crash-driven models (quantiles 0.05, 0.5, 0.95): ",
    paste(round(quantile(ref$crash_share[!is.na(ref$scale)],
                         c(0.05, 0.5, 0.95)), 3), collapse = ", "),
    "; constant Ne: ", round(6 / n_span, 3))



# =============================================================================*
# ---- drift statistics from pairwise F_ST ----
# =============================================================================*


pr <- t(combn(J, 2))
fst_cols <- sprintf("fst_%s_%s", pools$pool[pr[, 1]], pools$pool[pr[, 2]])
stopifnot(all(fst_cols %in% names(ref)))
t1 <- pmin(pools$gen[pr[, 1]], pools$gen[pr[, 2]])
t2 <- pmax(pools$gen[pr[, 1]], pools$gen[pr[, 2]])
E <- matrix(0, nrow(pr), J)
E[cbind(seq_len(nrow(pr)), pr[, 1])] <- 1
E[cbind(seq_len(nrow(pr)), pr[, 2])] <- 1
gens <- t2 - t1
inv_sum <- function(m) {
    w <- 1 / (trap + m)
    map2_dbl(t1, t2, \(a, b) sum(w[(a:(b - 1L)) + 1L]))
}
XA <- cbind(E, gens)
XB <- lapply(c(1, 10, 100), \(m) cbind(E, inv_sum(m)))
XAB <- cbind(E, gens, inv_sum(10))
#' Least-squares projections, computed once (y varies by simulation):
proj <- function(X) {
    q <- qr(X)
    stopifnot(q$rank == ncol(X))
    list(coef = solve(crossprod(X), t(X)), X = X)
}
PA <- proj(XA)
PB <- lapply(XB, proj)
PAB <- proj(XAB)

Y <- t(as.matrix(ref[, fst_cols]))    # pairs x simulations
fit <- function(P) {
    b <- P$coef %*% Y
    list(b = b, sse = colSums((Y - P$X %*% b)^2))
}
fA <- fit(PA)
fB <- lapply(PB, fit)
fAB <- fit(PAB)
drift <- tibble(
    d_bA = fA$b[J + 1, ],
    d_c1 = fB[[1]]$b[J + 1, ], d_c10 = fB[[2]]$b[J + 1, ],
    d_c100 = fB[[3]]$b[J + 1, ],
    d_lr1 = log(fA$sse / fB[[1]]$sse), d_lr10 = log(fA$sse / fB[[2]]$sse),
    d_lr100 = log(fA$sse / fB[[3]]$sse),
    d_bAB = fAB$b[J + 1, ], d_cAB = fAB$b[J + 2, ])
excess <- as_tibble(t(fA$b[1:J, ]), .name_repair = "minimal")
names(excess) <- paste0("d_e_", make.names(pools$pool))
drift <- bind_cols(drift, excess)
rm(Y)
stopifnot(ncol(drift) == 26)
drift_cols <- names(drift)
ref <- bind_cols(ref, drift)
say("\nDrift statistics: ", length(drift_cols), " (b, c for m = 1, 10, 100, ",
    "log SSE ratios, b and c of A + B, 17 excesses)")
say("Median log(SSE_A / SSE_B), m = 10, by model (> 0: trap-count drift ",
    "fits better):")
ref |>
    group_by(model) |>
    summarize(median = signif(median(d_lr10), 3),
              q90 = signif(quantile(d_lr10, 0.9), 3)) |>
    show_df()



# =============================================================================*
# ---- forests ----
# =============================================================================*


syn <- function(x) make.names(x)

#' Most drift statistics are linear in the F_ST statistics, so `abcrf`'s
#' own LDA axes (on all columns) would be singular. The LDA axes are
#' computed here from the 235 statistics alone, on the labels the forest
#' is trained on (models, or groups), and added as columns.
forest <- function(x, cols, group = list()) {
    lab <- x$model
    if (length(group) > 0) {
        lab <- paste0("g", map_int(lab, \(m) which(map_lgl(group, \(g) m %in% g))))
    }
    base <- as.matrix(x[, stat_cols])
    ld <- predict(MASS::lda(base, grouping = factor(lab)), base)$x
    colnames(ld) <- paste0("LD_", seq_len(ncol(ld)))
    d <- data.frame(modindex = factor(lab), x[, cols], ld)
    names(d)[2:(length(cols) + 1)] <- syn(cols)
    f <- abcrf(modindex ~ ., data = d, lda = FALSE,
               ntree = N_TREE, paral = TRUE, ncores = N_CORES)
    list(err = f$prior.err, oob = as.character(f$model.rf$predictions),
         conf = f$model.rf$confusion.matrix)
}

d_bins <- c(0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, Inf)
by_bin <- function(x, called_crash, crash_models) {
    x |>
        mutate(called = called_crash,
               truth = if_else(model %in% crash_models, "crash", "constant"),
               D_bin = cut(D, d_bins, right = FALSE, dig.lab = 2)) |>
        group_by(D_bin, truth) |>
        summarize(n = n(), p_called_crash = round(mean(called), 3),
                  .groups = "drop") |>
        pivot_wider(names_from = truth,
                    values_from = c(n, p_called_crash))
}

say("\n== 1. M1 (crash-driven) vs. M4 (constant), no immigration")
x14 <- ref |> filter(model %in% c("M1", "M4"))
sets <- list(`235 statistics` = stat_cols,
             `235 + 26 drift statistics` = c(stat_cols, drift_cols),
             `26 drift statistics alone` = drift_cols)
res14 <- map(sets, \(cols) forest(x14, cols))
for (nm in names(sets)) {
    say("\n-- ", nm, ": OOB prior error ", signif(res14[[nm]]$err, 3))
    print(res14[[nm]]$conf)
    say("P(called M1) by D bin (D = Σ 1 / (2 Ne_g) over the span):")
    show_df(by_bin(x14, res14[[nm]]$oob == "M1", "M1"))
}

say("\nM1 simulations with D >= 1e-3, P(called M1) by crash share of D ",
    "(235 statistics):")
x14 |>
    mutate(called = res14[[1]]$oob == "M1") |>
    filter(model == "M1", D >= 1e-3) |>
    mutate(share_bin = cut(crash_share, c(0, 0.2, 0.4, 0.6, 0.8, 1))) |>
    group_by(share_bin) |>
    summarize(n = n(), p_called_M1 = round(mean(called), 3)) |>
    show_df()

say("\n== 2. Crash-driven (M1, M2, M5) vs. constant (M3, M4), all models")
grp <- list(c("M1", "M2", "M5"), c("M3", "M4"))
res_g <- map(sets[1:2], \(cols) forest(ref, cols, group = grp))
for (nm in names(res_g)) {
    say("\n-- ", nm, ": OOB prior error ", signif(res_g[[nm]]$err, 3))
    print(res_g[[nm]]$conf)
    say("P(called crash-driven) by D bin:")
    show_df(by_bin(ref, res_g[[nm]]$oob == "g1", c("M1", "M2", "M5")))
}

sink()
read_lines(out_file) |>
    str_subset("^Growing trees", negate = TRUE) |>
    str_trim("right") |>
    write_lines(out_file)
