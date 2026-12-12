#'
#' Does adding good pools to the pool-QC rule make SN pools fail?
#' (Owner, 2026-12-11, before the real QC of the non-SN pools, so the rule
#' for them is chosen without seeing their metrics.)
#'
#' `_R/pool-qc.R` judges pools relative to each other (median/MAD
#' standardization, ROBPCA fitted to the central half, threshold calibrated
#' for the number of pools). Pools near the center tighten all three. In
#' `_bash/tests/pool-qc-extra-test.R`, five exact copies of passing SN
#' pools made the refit drop SN-1-13, SN-2-00, and SN-2-97, the three
#' passing pools closest to the threshold. Copies add no spread, so that's
#' the extreme case; this simulates realistic added pools instead.
#'
#' Each replicate adds N_ADD stand-in pools to the 30 SN candidates' saved
#' metrics (`_data/pool-qc.csv`) and reruns the rule (`apply_rule`, taken
#' from `_R/pool-qc.R` unchanged). Stand-ins are drawn from a multivariate
#' normal with the mean and covariance of the 17 passing SN pools'
#' metrics:
#'
#'   - `typical`: that covariance (added pools vary as passing SN pools do);
#'   - `wider`: covariance x 4 (SD x 2; pools from other sites and storage
#'     that vary more, but are centered on the passing pools).
#'
#' Reported: how often each SN pool's inclusion differs from the current
#' rule, the number of changed SN pools per replicate, and the threshold.
#' The private-SNP count of an added pool is drawn like the other metrics
#' (the real ones are counted among the SN candidates plus that pool).
#'
#' Output: `_data/pool-qc-add-sim.txt` (printed; run as
#' `Rscript _R/pool-qc-add-sim.R | sed 's/[[:space:]]*$//' > _data/pool-qc-add-sim.txt`)
#' and `_data/pool-qc-add-sim.csv` (one row per replicate and SN pool).
#'

suppressPackageStartupMessages({
    library(tidyverse)
    library(parallel)
})

N_ADD <- 5
N_REPS <- 20
SIM_SEED <- 891245077
N_CORES <- max(1L, detectCores() - 2L)

#' Rule functions and parameters from `_R/pool-qc.R`, without running its
#' reading or writing: evaluate only its assignments of these names.
keep <- c("metrics", "FP_TARGET", "N_BOOT", "RULE_SEED", "MAX_MISSING",
          "ALPHA", "robust_z", "robpca_scores", "robust_pca_outliers",
          "apply_rule")
for (e in as.list(parse("_R/pool-qc.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) &&
        as.character(e[[2]]) %in% keep) {
        eval(e)
    }
}
stopifnot(all(sapply(keep, exists)))

qc <- read_csv("_data/pool-qc.csv", show_col_types = FALSE)
time_df <- qc |>
    filter(set == "time") |>
    select(pool, all_of(metrics))

#' Check: the rule on the saved metrics gives the saved decisions.
base <- apply_rule(time_df, MAX_MISSING, ALPHA)
saved <- filter(qc, set == "time")
stopifnot(all(base$include[match(saved$pool, base$pool)] ==
                  saved$include_rule))
cat(sprintf("Rule reproduced on saved metrics: %i of %i time pools pass; threshold %.3f\n",
            sum(base$include), nrow(base), base$threshold[!is.na(base$threshold)][1]))

passing <- filter(base, include)
X <- as.matrix(passing[, metrics])
mu <- colMeans(X)
S <- cov(X)

one_rep <- function(scenario, rep) {
    set.seed(SIM_SEED + rep + 1000L * (scenario == "wider"))
    k <- if (scenario == "wider") 4 else 1
    add <- MASS::mvrnorm(N_ADD, mu, k * S) |>
        as_tibble() |>
        mutate(pool = sprintf("ADD-%i", seq_len(N_ADD)),
               prop_missing = pmin(pmax(prop_missing, 0), 1),
               n_private = pmax(round(n_private), 0))
    r <- apply_rule(bind_rows(time_df, add), MAX_MISSING, ALPHA)
    r |>
        filter(!grepl("^ADD-", pool)) |>
        transmute(scenario, rep, pool, include,
                  threshold = r$threshold[!is.na(r$threshold)][1],
                  n_add_pass = sum(r$include[grepl("^ADD-", r$pool)]))
}

grid <- expand_grid(scenario = c("typical", "wider"), rep = seq_len(N_REPS))
t0 <- Sys.time()
sims <- mcmapply(one_rep, grid$scenario, grid$rep, SIMPLIFY = FALSE,
                 mc.cores = N_CORES, mc.set.seed = FALSE) |>
    list_rbind() |>
    left_join(select(base, pool, include_now = include), by = "pool")
cat(sprintf("%i replicates of %i added pools per scenario; %.1f min on %i cores\n\n",
            N_REPS, N_ADD, as.numeric(Sys.time() - t0, units = "mins"),
            N_CORES))
write_csv(sims, "_data/pool-qc-add-sim.csv")

cat("== SN pools whose inclusion changed in any replicate (share of replicates)\n")
sims |>
    group_by(scenario, pool, include_now) |>
    summarize(changed = mean(include != include_now), .groups = "drop") |>
    filter(changed > 0) |>
    left_join(select(base, pool, score, threshold_now = threshold),
              by = "pool") |>
    mutate(score_over_threshold_now = round(score / threshold_now, 2)) |>
    select(scenario, pool, include_now, score_over_threshold_now, changed) |>
    arrange(scenario, desc(changed)) |>
    print(n = Inf)

cat("\n== Per replicate: SN pools changed, added pools passing, threshold\n")
sims |>
    group_by(scenario, rep) |>
    summarize(n_changed = sum(include != include_now),
              n_add_pass = first(n_add_pass),
              threshold = first(threshold), .groups = "drop") |>
    group_by(scenario) |>
    summarize(reps = n(),
              reps_with_change = sum(n_changed > 0),
              mean_changed = mean(n_changed),
              max_changed = max(n_changed),
              mean_add_pass = mean(n_add_pass),
              threshold_min = min(threshold),
              threshold_median = median(threshold),
              threshold_max = max(threshold)) |>
    print(width = Inf)
