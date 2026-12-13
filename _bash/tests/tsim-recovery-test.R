#'
#' Local pilot of the trajectory model's simulation study
#' (`_R/timeseries-design.md`, sections 5 and 7): one small setting, to
#' check that the simulator and both Stan models run, that stage 1
#' recovers e_j and the drift parameter, that stage 2 recovers s, and to
#' time the fits (for sizing the cluster jobs).
#'
#' Setting: 21 trajectory pools; true and fitted drift B at 1x
#' (c = 1.22e-4, `_data/ne-model-check.txt`); SN e_j from
#' `_data/pool-excess.txt`; non-SN e_j drawn from the SN values (test only:
#' the study will use estimates for those pools, design section 7). Depths
#' from mp075 BayPass subsample 1 with stand-ins for the non-SN pools.
#' True a_k from the observed mean frequencies, b_k = 0.
#'
#' Arguments: number of stage-1 SNPs, number of stage-2 SNPs per s value,
#' and an output folder for CmdStan files (outside the repo). Run from the
#' repo root:
#'   Rscript _bash/tests/tsim-recovery-test.R 300 40 <scratch dir> |
#'       sed 's/[[:space:]]*$//' > _data/tsim-recovery-test.txt
#'

suppressPackageStartupMessages({
    library(tidyverse)
    library(cmdstanr)
})
source("_R/data-dir.R")
source("_bash/bin/tsim-functions.R")

args <- commandArgs(trailingOnly = TRUE)
K1 <- as.integer(args[1])
K2 <- as.integer(args[2])
out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(260476341)

C_TRUE <- 1.22e-4
S_VALUES <- c(0, 0.02)

# ---- inputs ----
gens <- tsim_generations(read_csv("_data/tany-abundances.csv",
                                  show_col_types = FALSE))
pools <- read_lines("_bash/samples/trajectory-pools.txt")
sn <- read_lines("_bash/samples/time-pools.txt")
n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
n_hap <- 2L * n_adults$n_adults[match(pools, n_adults$pool)]

ex <- read_lines("_data/pool-excess.txt")
ex <- ex[grepl("^ *[0-9]+ +SN-", ex)]
ex <- read_table(I(ex), col_names = c("i", "pool", "year", "haploid",
                                      "median_depth", "excess", "n_eff",
                                      "omega_diag"),
                 col_types = cols())
stopifnot(setequal(ex$pool, sn))
e_true <- set_names(ex$excess[match(pools, ex$pool)], pools)
non_sn <- setdiff(pools, sn)
e_true[non_sn] <- sample(ex$excess, length(non_sn), replace = TRUE)

pinfo <- tsim_pool_info(pools, n_hap, unname(e_true), gens)

tmp <- tempfile()
dir.create(tmp)
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      files = "baypass-inputs_mp075/tany.genobaypass.sub1", exdir = tmp)
geno <- as.matrix(data.table::fread(
    file.path(tmp, "baypass-inputs_mp075/tany.genobaypass.sub1"),
    header = FALSE))
ref_obs <- geno[, seq(1, ncol(geno), 2)]
depth_sn <- ref_obs + geno[, seq(2, ncol(geno), 2)]
colnames(depth_sn) <- sn
fbar <- rowSums(ref_obs) / rowSums(depth_sn)
fbar <- fbar[pmin(fbar, 1 - fbar) >= 0.05]
standin <- c("H-1-11_S9" = "SN-1-97_S61", "H-1-06_S42" = "SN-1-14_S27",
             "KS-1-77_S47" = "SN-2-15_S34", "KS-1-11_S45" = "SN-2-97_S37")
ratio <- c("H-1-11_S9" = 167 / 163, "H-1-06_S42" = 103 / 101,
           "KS-1-77_S47" = 55 / 61, "KS-1-11_S45" = 45 / 39)

#' Simulate K SNPs at selection s, keeping those with pooled minor-allele
#' frequency >= 0.05 and >= 2 pools with data (oversample, then trim).
sim_set <- function(K, s) {
    n <- ceiling(K * 1.6)
    a <- qlogis(sample(fbar, n, replace = TRUE))
    dp <- tsim_depths(n, depth_sn, pools, standin, ratio)
    x <- tsim_simulate(a, rep(s, n), rep(0, n), pinfo, gens, "B", C_TRUE, dp)
    ok <- which(tsim_maf(x$ref, x$depth) >= 0.05 & rowSums(x$depth > 0) >= 2)
    stopifnot(length(ok) >= K)
    ok <- ok[1:K]
    list(ref = x$ref[ok, ], depth = x$depth[ok, ], a = a[ok],
         kept_share = length(which(tsim_maf(x$ref, x$depth) >= 0.05)) / n)
}

m1 <- cmdstan_model("_bash/bin/tsim-stage1.stan", dir = out_dir, quiet = TRUE)
m2 <- cmdstan_model("_bash/bin/tsim-stage2.stan", dir = out_dir, quiet = TRUE)

# ---- stage 1 ----
d1 <- sim_set(K1, 0)
dat1 <- tsim_stage1_data(d1$ref, d1$depth, pinfo, "B",
                         log_theta_mean = log(C_TRUE))
t0 <- Sys.time()
fit1 <- m1$sample(data = dat1, chains = 4, parallel_chains = 4,
                  iter_warmup = 500, iter_sampling = 500, refresh = 0,
                  init = 0.5,
                  seed = 1, output_dir = out_dir, show_messages = FALSE)
t1 <- as.numeric(Sys.time() - t0, units = "mins")
dg1 <- fit1$diagnostic_summary(quiet = TRUE)
s1 <- fit1$summary(c("e", "theta"))
cat(sprintf("== Stage 1: %d SNPs x %d pools (%d observations); %.1f min (4 chains x 1000 iterations, parallel)\n",
            K1, length(pools), dat1$N, t1))
cat(sprintf("Divergences: %d; max R-hat %.3f; min bulk ESS %.0f\n",
            sum(dg1$num_divergent), max(s1$rhat), min(s1$ess_bulk)))
cat(sprintf("Share of simulated SNPs passing the MAF filter: %.2f\n",
            d1$kept_share))
est <- s1 |>
    mutate(true = c(e_true, C_TRUE),
           pool = c(str_remove(pools, "_S[0-9]+$"), "theta (c)"),
           covered = q5 <= true & true <= q95) |>
    select(pool, true, median, q5, q95, covered)
print(as.data.frame(mutate(est, across(where(is.double), \(x) signif(x, 3)))))
cat(sprintf("Pools with the true e_j in the 90%% interval: %d of %d\n",
            sum(est$covered[1:length(pools)]), length(pools)))
lt <- fit1$summary("log_theta")
cat(sprintf(paste("log theta: posterior SD %.2f vs. prior SD %.2f (prior centered on the",
                  "true value here, so the median says nothing unless the SD shrinks)\n"),
            lt$sd, dat1$log_theta_sd))
e_hat <- s1$median[1:length(pools)]
theta_hat <- s1$median[length(pools) + 1]

# ---- stage 2 ----
res2 <- map(S_VALUES, \(s) {
    d2 <- sim_set(K2, s)
    map(seq_len(K2), \(k) {
        dat <- tsim_stage2_data(k, d2$ref, d2$depth, pinfo, "B", e_hat,
                                theta_hat)
        t0 <- Sys.time()
        f <- m2$sample(data = dat, chains = 4, parallel_chains = 1,
                       iter_warmup = 500, iter_sampling = 500, refresh = 0,
                       init = 0.5,
                       seed = k, output_dir = out_dir, show_messages = FALSE,
                       show_exceptions = FALSE)
        el <- as.numeric(Sys.time() - t0, units = "secs")
        sm <- f$summary("s")
        dg <- f$diagnostic_summary(quiet = TRUE)
        tibble(s_true = s, k = k, mean = sm$mean, sd = sm$sd, q5 = sm$q5,
               q95 = sm$q95, rhat = sm$rhat, ess = sm$ess_bulk,
               divergent = sum(dg$num_divergent), secs = el,
               n_edge = sum(dat$f == 0 | dat$f == 1))
    }) |>
        list_rbind()
}) |>
    list_rbind() |>
    mutate(z = mean / sd, covered = q5 <= s_true & s_true <= q95)

cat(sprintf("\n== Stage 2: %d SNPs per s value; e_j and c fixed at stage-1 medians\n",
            K2))
res2 |>
    group_by(s_true) |>
    summarize(snps = n(), mean_s = mean(mean), bias = mean(mean - s_true),
              sd_of_mean = sd(mean), mean_post_sd = mean(sd),
              z_mean = mean(z), z_sd = sd(z), coverage_90 = mean(covered),
              fits_with_divergences = sum(divergent > 0),
              max_rhat = max(rhat), min_ess = min(ess),
              secs_per_fit = mean(secs)) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    pivot_longer(-s_true) |>
    pivot_wider(names_from = s_true, names_prefix = "s = ") |>
    as.data.frame() |>
    print()

#' Fits with problems vs. pools where the observed frequency is 0 or 1
#' (where p (1 - p) in the covariance can go to 0).
cat("\n== Stage 2 fits by whether any pool's observed frequency is 0 or 1\n")
res2 |>
    mutate(edge = if_else(n_edge > 0, "some pool at 0 or 1",
                          "no pool at 0 or 1")) |>
    group_by(edge) |>
    summarize(fits = n(), rhat_over_1.05 = sum(rhat > 1.05),
              with_divergences = sum(divergent > 0),
              median_post_sd = median(sd), .groups = "drop") |>
    as.data.frame() |>
    print()
