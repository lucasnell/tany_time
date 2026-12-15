#'
#' One job of the trajectory model's simulation study
#' (`_R/timeseries-design.md`, sections 5 and 7; `_bash/05-trajectory/`).
#'
#' Usage:
#'   Rscript tsim-job.R stage1 <true> <fitted> <strength> <rep> <pi0> <inputs dir> <out file>
#'   Rscript tsim-job.R stage2 <true> <fitted> <strength> <rep> <pi0> <set> <start> <n> <inputs dir> <stage-1 file> <out file>
#'
#' true, fitted: drift models A or B; strength: 1 or 10 (true drift x
#' strength; the fitted model's prior stays centered on the 1x value);
#' rep: replicate; pi0: 1 (all s = 0) or 0.99 (mixed data set, rep 1).
#'
#' A stage-1 data set is N_STAGE1 SNPs simulated under the true model
#' (s = 0, or the mixture if pi0 < 1), fitted with the fitted model:
#' e_j, the drift parameter, and per-SNP a_k, b_k (s = 0). Output (rds):
#' the simulated data, true values, posterior summaries, diagnostics.
#'
#' Stage 2 fits SNPs one at a time, with e_j and the drift parameter fixed
#' at the stage-1 posterior medians, for rows start..start + n - 1 of a
#' set:
#'
#'   fitset   the stage-1 SNPs themselves (pi0 = 1: false-positive rate;
#'            pi0 = 0.99: the mixture fit);
#'   cells    N_CELL SNPs at each s > 0 (pi0 = 1 only): bias, coverage,
#'            power;
#'   fnull    N_FNULL SNPs simulated from the stage-1 fit (fitted model,
#'            its drift and e_j, a_k and b_k resampled from the stage-1
#'            medians), s = 0: the null cutoff, as on real data (design
#'            section 3);
#'   score    N_SCORE SNPs from the same mixture as the stage-1 set (rep 1):
#'            scored with the mixture fitted on `fitset`.
#'
#' Each set is simulated whole from its own seed, so chunks of a set
#' agree. Output (rds): one row per SNP with the posterior of s and
#' diagnostics.
#'

suppressPackageStartupMessages({
    library(tidyverse)
    library(cmdstanr)
})
source("bin/tsim-functions.R")

#' Set sizes; TSIM_SCALE (environment, default 1) shrinks them for local
#' tests.
SCALE <- as.numeric(Sys.getenv("TSIM_SCALE", "1"))
N_STAGE1 <- as.integer(ceiling(9000 * SCALE))
N_CELL <- as.integer(ceiling(100 * SCALE))
N_FNULL <- as.integer(ceiling(10000 * SCALE))
N_SCORE <- as.integer(ceiling(20000 * SCALE))
S_CELLS <- c(0.0025, 0.005, 0.01, 0.02)
S_GRID <- c(-1, 1) %x% S_CELLS  # non-null s in mixed data sets

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
true_m <- args[2]
fit_m <- args[3]
strength <- as.numeric(args[4])
rep_i <- as.integer(args[5])
pi0 <- as.numeric(args[6])
stopifnot(mode %in% c("stage1", "stage2"), true_m %in% c("A", "B"),
          fit_m %in% c("A", "B"), strength %in% c(1, 10), rep_i >= 1,
          pi0 %in% c(1, 0.99))

#' Seeds: simulated data depend on the true model, strength, replicate,
#' pi0, and set, but not on the fitted model, so both fitted models see
#' the same data (common random numbers).
seed_of <- function(set) {
    key <- paste(true_m, strength, rep_i, pi0, set, sep = "|")
    as.integer(strtoi(substr(digest_md5(key), 1, 7), 16L))
}
digest_md5 <- function(x) {
    f <- tempfile()
    writeLines(x, f)
    unname(tools::md5sum(f))
}

read_inputs <- function(dir) {
    gens <- tsim_generations(read_csv(file.path(dir, "generations.csv"),
                                      show_col_types = FALSE))
    pdf <- read_csv(file.path(dir, "pools.csv"), show_col_types = FALSE)
    drift <- read_csv(file.path(dir, "drift.csv"), show_col_types = FALSE)
    list(gens = gens, pools = pdf$pool,
         pinfo = tsim_pool_info(pdf$pool, pdf$n_hap, pdf$e, gens),
         standin = with(filter(pdf, !is.na(standin)),
                        set_names(standin, pool)),
         ratio = with(filter(pdf, !is.na(standin)), set_names(ratio, pool)),
         theta_1x = set_names(drift$theta_1x, drift$model),
         depth_sn = read_rds(file.path(dir, "depth_sn.rds")),
         fbar = read_rds(file.path(dir, "fbar.rds")))
}

#' Draw a set of n SNPs passing the filters (pooled minor-allele frequency
#' >= 0.05, >= 2 pools with data). s_fun(m), a_fun(m), b_fun(m) give
#' true values for m candidate SNPs.
draw_set <- function(n, inp, drift, theta, e, s_fun, a_fun, b_fun) {
    pinfo <- inp$pinfo
    pinfo$e <- e
    out <- list()
    got <- 0L
    while (got < n) {
        m <- ceiling((n - got) * 1.3) + 10L
        a <- a_fun(m)
        s <- s_fun(m)
        b <- b_fun(m)
        dp <- tsim_depths(m, inp$depth_sn, inp$pools, inp$standin, inp$ratio)
        x <- tsim_simulate(a, s, b, pinfo, inp$gens, drift, theta, dp)
        ok <- which(tsim_maf(x$ref, x$depth) >= 0.05 &
                        rowSums(x$depth > 0) >= 2)
        ok <- head(ok, n - got)
        out[[length(out) + 1]] <- list(ref = x$ref[ok, , drop = FALSE],
                                       depth = x$depth[ok, , drop = FALSE],
                                       a = a[ok], s = s[ok], b = b[ok])
        got <- got + length(ok)
    }
    list(ref = do.call(rbind, map(out, "ref")),
         depth = do.call(rbind, map(out, "depth")),
         a = unlist(map(out, "a")), s = unlist(map(out, "s")),
         b = unlist(map(out, "b")))
}

a_from_fbar <- function(inp) \(m) qlogis(sample(inp$fbar, m, replace = TRUE))
s_mix <- function(pi0) \(m) ifelse(runif(m) < pi0, 0,
                                    sample(S_GRID, m, replace = TRUE))
zero <- \(m) rep(0, m)

#' Stage-1 data set: simulated under the true model.
stage1_data <- function(inp) {
    set.seed(seed_of("stage1"))
    draw_set(N_STAGE1, inp, true_m, inp$theta_1x[[true_m]] * strength,
             inp$pinfo$e, s_mix(pi0), a_from_fbar(inp), zero)
}



# =============================================================================*
# ---- stage 1 ----
# =============================================================================*

if (mode == "stage1") {
    inp <- read_inputs(args[7])
    out_file <- args[8]
    d <- stage1_data(inp)
    dat <- tsim_stage1_data(d$ref, d$depth, inp$pinfo, fit_m,
                            log_theta_mean = log(inp$theta_1x[[fit_m]]))
    m1 <- cmdstan_model("bin/tsim-stage1.stan", dir = tempdir(),
                        quiet = TRUE)
    t0 <- Sys.time()
    fit <- m1$sample(data = dat, chains = 4, parallel_chains = 4,
                     iter_warmup = 500, iter_sampling = 500, refresh = 0,
                     init = 0.5,
                     seed = seed_of("fit1") %% 1e6, show_messages = FALSE,
                     output_dir = tempdir())
    mins <- as.numeric(Sys.time() - t0, units = "mins")
    shared <- fit$summary(c("e", "theta", "log_theta"))
    ab <- fit$draws(c("a_raw", "b_raw"), format = "draws_matrix")
    a_med <- dat$a_mean + dat$a_sd * apply(ab[, grep("^a_raw", colnames(ab))],
                                           2, median)
    b_med <- dat$b_sd * apply(ab[, grep("^b_raw", colnames(ab))], 2, median)
    dg <- fit$diagnostic_summary(quiet = TRUE)
    all_rhat <- fit$summary(NULL, "rhat")$rhat
    write_rds(list(true_m = true_m, fit_m = fit_m, strength = strength,
                   rep = rep_i, pi0 = pi0, data = d,
                   e_true = inp$pinfo$e,
                   theta_true = inp$theta_1x[[true_m]] * strength,
                   shared = shared,
                   e_hat = shared$median[grep("^e\\[", shared$variable)],
                   theta_hat = shared$median[shared$variable == "theta"],
                   a_med = unname(a_med), b_med = unname(b_med),
                   divergent = sum(dg$num_divergent),
                   max_treedepth = sum(dg$num_max_treedepth),
                   max_rhat = max(all_rhat, na.rm = TRUE),
                   minutes = mins),
              out_file, compress = "gz")
    cat(sprintf("stage 1 done: %d SNPs, %.1f min, %d divergences, max R-hat %.3f\n",
                N_STAGE1, mins, sum(dg$num_divergent),
                max(all_rhat, na.rm = TRUE)))
}



# =============================================================================*
# ---- stage 2 ----
# =============================================================================*

if (mode == "stage2") {
    set_name <- args[7]
    start <- as.integer(args[8])
    n <- as.integer(args[9])
    inp <- read_inputs(args[10])
    s1 <- read_rds(args[11])
    out_file <- args[12]
    stopifnot(s1$true_m == true_m, s1$fit_m == fit_m,
              s1$strength == strength, s1$rep == rep_i, s1$pi0 == pi0)
    d <- switch(
        set_name,
        fitset = s1$data,
        cells = {
            stopifnot(pi0 == 1)
            set.seed(seed_of("cells"))
            draw_set(N_CELL * length(S_CELLS), inp, true_m,
                     inp$theta_1x[[true_m]] * strength, inp$pinfo$e,
                     \(m) rep(S_CELLS, length.out = m), a_from_fbar(inp),
                     zero)
        },
        fnull = {
            stopifnot(pi0 == 1)
            #' Depends on the stage-1 fit, so on the fitted model too.
            set.seed(seed_of(paste0("fnull", fit_m)))
            idx_fun <- \(m) sample.int(length(s1$a_med), m, replace = TRUE)
            pick <- NULL
            draw_set(N_FNULL, inp, fit_m, s1$theta_hat, s1$e_hat, zero,
                     \(m) { pick <<- idx_fun(m); s1$a_med[pick] },
                     \(m) s1$b_med[pick])
        },
        score = {
            stopifnot(rep_i == 1)
            set.seed(seed_of("score"))
            draw_set(N_SCORE, inp, true_m,
                     inp$theta_1x[[true_m]] * strength, inp$pinfo$e,
                     s_mix(pi0), a_from_fbar(inp), zero)
        },
        stop("unknown set ", set_name))
    rows <- start:min(start + n - 1L, nrow(d$ref))
    m2 <- cmdstan_model("bin/tsim-stage2.stan", dir = tempdir(),
                        quiet = TRUE)
    t0 <- Sys.time()
    res <- map(rows, \(k) {
        dat <- tsim_stage2_data(k, d$ref, d$depth, inp$pinfo, fit_m,
                                s1$e_hat, s1$theta_hat)
        od <- file.path(tempdir(), "fit")
        dir.create(od, showWarnings = FALSE)
        f <- m2$sample(data = dat, chains = 4, parallel_chains = 1,
                       iter_warmup = 500, iter_sampling = 500, refresh = 0,
                       init = 0.5,
                       seed = k, output_dir = od, show_messages = FALSE,
                       show_exceptions = FALSE)
        sm <- f$summary("s", "mean", "sd", "median",
                        ~quantile(.x, c(0.05, 0.95)), "rhat", "ess_bulk")
        dg <- f$diagnostic_summary(quiet = TRUE)
        unlink(list.files(od, full.names = TRUE))
        tibble(k = k, s_true = d$s[k], a_true = d$a[k], mean = sm$mean,
               sd = sm$sd, median = sm$median, q5 = sm$`5%`,
               q95 = sm$`95%`, rhat = sm$rhat, ess_bulk = sm$ess_bulk,
               divergent = sum(dg$num_divergent),
               max_treedepth = sum(dg$num_max_treedepth),
               n_pools = dat$J)
    }) |>
        list_rbind()
    mins <- as.numeric(Sys.time() - t0, units = "mins")
    res <- res |>
        mutate(true_m = true_m, fit_m = fit_m, strength = strength,
               rep = rep_i, pi0 = pi0, set = set_name, .before = 1)
    write_rds(list(res = res, minutes = mins), out_file, compress = "gz")
    tf <- list.files(tempdir(), recursive = TRUE, full.names = TRUE)
    cat(sprintf("temporary files left: %d, %.1f MB\n", length(tf),
                sum(file.size(tf)) / 1e6))
    cat(sprintf("stage 2 done: %s rows %d-%d, %.1f min (%.2f s per fit)\n",
                set_name, min(rows), max(rows), mins,
                60 * mins / length(rows)))
}
