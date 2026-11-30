#'
#' Bayes factor (BF) cutoff from pseudo-observed data (PODs;
#' `_R/baypass-pod-inputs.R` → `03-select-time/04-baypass-pod`). POD SNPs
#' have no association with any covariate, so their BFs from the covariate
#' model are a null distribution for the real runs (same Ω, pool sizes,
#' depths, missing data, filters, seeds, and MCMC settings).
#'
#' Reports, per missing-data setting x covariate:
#'   1. whether the POD mimics the data: FMD between the Ω re-estimated
#'      from the POD (core model) and the Ω it was simulated from, against
#'      FMD between real subsamples of a setting
#'      (`_data/baypass-omega-fmd.csv`);
#'   2. null quantiles of BF (dB) from single runs and of the median over
#'      the 10 runs (the statistic used for candidates);
#'   3. the null probability that the median BF reaches each of a grid of
#'      cutoffs, and the expected number of null SNPs passing it among the
#'      SNPs the real analysis tests (expected false positives).
#' Steps 1-4 use no real BF results. Step 5 (`compare_real <- TRUE`)
#' applies the rule fixed by the owner (2026-11-07): empirical p-value of
#' each real SNP's median BF against the POD medians of the same setting
#' and covariate (no pooling), Storey's q-values (`qvalue`), and candidates
#' at q <= 0.05 and q <= 0.10, both reported. With 17 pools, the POD null
#' is first shifted up by each pair's Δ for P(δ) (owner, 2026-11-26), and
#' each real SNP is compared only with POD SNPs of similar read depth
#' (owner, 2026-11-30); see step 5 for both and the sensitivity variants.
#'
#' Step 4: generalized Pareto fit to the POD tail (planned as a
#' sensitivity analysis for p-values below 1 / (n_pod + 1)). In the
#' 18-pool rerun it failed its criteria in 7 of 9 setting x covariate
#' pairs, mainly from the pile-up of POD SNPs at the BF ceiling, so step 5
#' doesn't use it (owner, 2026-11-19); it flags real SNPs beyond the null
#' instead. With 17 pools it fails in 5 of 9 (2026-11-24).
#'
#' Reads `tany_dir("baypass-pod")` (and, for step 5, `_data/baypass-bf.rds`
#' from `_R/baypass-read-bf.R`, `pod-null-stats.rds` from
#' `_R/baypass-pod-stat-compare.R`, `_data/baypass-pdelta-shift.csv` from
#' `_R/baypass-pdelta-tolerance.R`, and `_data/baypass-snp-depth.rds` and
#' `pod-rel-depth.rds` from `_R/baypass-snp-depth.R`). Run step 5 with
#' `Rscript -e 'compare_real <- TRUE; source("_R/baypass-pod-threshold.R")'`.
#' Writes `_data/baypass-pod-threshold.txt`, `_data/baypass-pod-null.csv`
#' (step 3 table), `_data/baypass-pod-gpd.csv` (step 4 fits),
#' `_plots/baypass-pod-gpd-qq.pdf`, and `_data/baypass-qvalues.rds` (step
#' 5: per real SNP, empirical p and q, and `beyond_null`).
#'

library(tidyverse)
library(geigen) # geigen function inside fmd.dist

source("_R/data-dir.R")

if (!exists("compare_real")) compare_real <- FALSE

out_file <- "_data/baypass-pod-threshold.txt"
sink(out_file, split = TRUE)

pod_dir <- tany_dir("baypass-pod")
mp_tags <- c("mp050", "mp075", "mp100")
covariates <- c("hm_logN_6", "logN", "logN_lag1")
n_runs <- 10
bf_ceiling <- 10 * log10((2 * 5000 - 1) * 0.99 / 0.01)
#' SNPs tested in the real analysis (all 3 subsamples; `00-baypass-inputs`
#' output; 17 pools, `_bash/RERUN-CHECKLIST.md` K3):
n_real <- c(mp050 = 1019795, mp075 = 964052, mp100 = 596437)
cutoffs <- c(10, 15, 20, 25, 30, 35, 40, 45, 50, bf_ceiling)

fmd.dist <- function(mat1, mat2) {
    return(sqrt(sum(log(geigen(mat1,mat2)$values)**2)))
}

#' Extract one member of a job's tar to a temporary folder; returns its path.
untar_one <- function(name, member) {
    tmp <- tempfile()
    untar(file.path(pod_dir, paste0(name, ".tar")),
          files = file.path(name, member), exdir = tmp)
    file.path(tmp, name, member)
}
read_omega <- function(fn) {
    read_table(fn, col_names = FALSE, col_types = cols()) |>
        as.matrix() |>
        unname()
}



# =============================================================================*
# ---- 1. does the POD mimic the data? ----
# =============================================================================*


cat("== 1. Omega re-estimated from POD vs. Omega simulated from\n")
#' FMD, plus where any difference lies: ratio of diagonals (pod / sim),
#' correlation of off-diagonal elements, and their means.
tibble(tag = mp_tags) |>
    mutate(x = map(tag, \(t) {
        nm <- sprintf("baypass-pod-%s-core-run1", t)
        om_pod <- read_omega(untar_one(nm, sprintf("tany-pod-%s-core-run1_mat_omega.out", t)))
        om_sim <- read_omega(untar_one(nm, sprintf("tany-init-%s-sub1_mat_omega.out", t)))
        od <- upper.tri(om_pod)
        r <- diag(om_pod) / diag(om_sim)
        tibble(fmd = fmd.dist(om_pod, om_sim),
               trace_ratio = sum(diag(om_pod)) / sum(diag(om_sim)),
               diag_ratio_min = min(r), diag_ratio_max = max(r),
               offdiag_cor = cor(om_pod[od], om_sim[od]),
               offdiag_mean_pod = mean(om_pod[od]),
               offdiag_mean_sim = mean(om_sim[od]))
    })) |>
    unnest(x) |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame() |>
    print()
#' Range of FMD between real subsamples of a setting
#' (`_R/baypass-check-omegas.R`).
fmd_within <- read_csv("_data/baypass-omega-fmd.csv", col_types = cols()) |>
    filter(pair == "within") |>
    pull(fmd) |>
    range()
cat(sprintf(paste0("(Real subsamples within a setting: FMD %.2f-%.2f; ",
                   "Gautier 2015 uses\n FMD < 0.5 as close.)\n"),
            fmd_within[1], fmd_within[2]))



# =============================================================================*
# ---- 2. null BF distribution ----
# =============================================================================*


job_df <- crossing(tag = mp_tags, covariate = covariates, run = 1:n_runs) |>
    mutate(name = sprintf("baypass-pod-%s-%s-run%i", tag, covariate, run),
           found = file.exists(file.path(pod_dir, paste0(name, ".tar"))))
cat(sprintf("\nPOD covariate-model outputs found: %i of %i\n",
            sum(job_df$found), nrow(job_df)))
stopifnot(all(job_df$found))

null_df <- job_df |>
    group_by(tag, covariate) |>
    group_split() |>
    map(\(jd) {
        map(jd$name, \(nm) {
            untar_one(nm, sprintf("%s_summary_betai.out.gz",
                                  str_replace(nm, "^baypass-pod", "tany-pod"))) |>
                read_table(col_types = "iidddd", skip = 1,
                           col_names = c("cov", "mrk", "m_beta", "sd_beta",
                                         "pip", "bf_db"),
                           progress = FALSE) |>
                select(mrk, bf_db)
        }) |>
            list_rbind() |>
            mutate(tag = jd$tag[[1]], covariate = jd$covariate[[1]])
    }) |>
    list_rbind()

med_df <- null_df |>
    group_by(tag, covariate, mrk) |>
    summarize(n_runs = n(), bf_db = median(bf_db), .groups = "drop")
stopifnot(all(med_df$n_runs == n_runs))

probs <- c(0.99, 0.999, 0.9999)
q_tbl <- function(x, statistic) {
    x |>
        group_by(tag, covariate) |>
        summarize(statistic = statistic,
                  snps = n(),
                  q99 = quantile(bf_db, probs[1]),
                  q999 = quantile(bf_db, probs[2]),
                  q9999 = quantile(bf_db, probs[3]),
                  max = max(bf_db),
                  at_ceiling = sum(bf_db >= bf_ceiling - 1e-3),
                  .groups = "drop")
}
cat("\n== 2. Null BF (dB) quantiles\n")
bind_rows(q_tbl(null_df, "single run"), q_tbl(med_df, "median of 10")) |>
    arrange(tag, covariate, statistic) |>
    mutate(across(q99:max, \(x) round(x, 2))) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 3. null exceedance and expected false positives ----
# =============================================================================*


#' p_null = proportion of POD SNPs with median BF >= cutoff (0 if none: an
#' upper bound is then ~3 / n_pod, the 95% bound for zero events);
#' expected_fp = p_null x SNPs tested in the real setting.
exceed_df <- crossing(med_df |> distinct(tag, covariate), cutoff = cutoffs) |>
    mutate(n_pod = map2_int(tag, covariate, \(t, cv) {
        sum(med_df$tag == t & med_df$covariate == cv)
    }),
    n_exceed = pmap_int(list(tag, covariate, cutoff), \(t, cv, ct) {
        sum(med_df$bf_db[med_df$tag == t & med_df$covariate == cv] >= ct - 1e-3)
    }),
    p_null = n_exceed / n_pod,
    expected_fp = p_null * n_real[tag])

write_csv(exceed_df, "_data/baypass-pod-null.csv")

cat("\n== 3. Median BF >= cutoff: null proportion and expected false positives\n")
cat("(SNPs tested: ", paste(names(n_real), n_real, sep = " = ", collapse = ", "),
    ")\n", sep = "")
exceed_df |>
    mutate(cutoff = round(cutoff, 2), p_null = signif(p_null, 3),
           expected_fp = round(expected_fp, 1)) |>
    select(tag, covariate, cutoff, n_exceed, p_null, expected_fp) |>
    as.data.frame() |>
    print()



# =============================================================================*
# ---- 4. tail fit (sensitivity) ----
# =============================================================================*


#' The empirical p can't go below 1 / (n_pod + 1). As a sensitivity
#' analysis (owner, 2026-11-07; not used for candidates), the upper tail of
#' each setting x covariate's POD median BFs is fitted with a generalized
#' Pareto distribution (GPD; peaks over threshold, as for permutation
#' p-values in Knijnenburg et al. 2009, doi:10.1093/bioinformatics/btp211):
#' for exceedances y = x - u over threshold u,
#'   P(Y > y) = (1 + xi y / sigma)^(-1 / xi)   (exp(-y / sigma) if xi = 0),
#' with shape xi and scale sigma by maximum likelihood. For xi < 0 the tail
#' ends at u - sigma / xi (BFs have a ceiling, so xi < 0 is expected).
#' Tail p of a value x > u: (share of POD above u) x P(Y > x - u).
#'
#' Thresholds: POD quantiles 0.99 (primary: 4,000 exceedances at 400,000
#' SNPs), 0.995, and 0.999. The fit "works" (criteria fixed 2026-11-07,
#' before any POD results) if, for each setting x covariate:
#'   (a) the 95% confidence intervals of xi at the 3 thresholds overlap;
#'   (b) at the primary threshold, the POD exceedance counts at the 0.999,
#'       0.9999 quantiles and the maximum's level are inside the 95%
#'       Poisson interval of the counts the fit predicts.
#' If not, the plan is a second 400,000-SNP POD (`TODO.md`).
gpd_nll <- function(par, y) {
    s <- exp(par[1])
    xi <- par[2]
    if (abs(xi) < 1e-8) return(length(y) * log(s) + sum(y) / s)
    z <- 1 + xi * y / s
    if (any(z <= 0)) return(1e10)
    length(y) * log(s) + (1 / xi + 1) * sum(log(z))
}
gpd_fit <- function(y) {
    o <- optim(c(log(mean(y)), 0.1), gpd_nll, y = y, hessian = TRUE)
    se <- tryCatch(sqrt(diag(solve(o$hessian))), error = \(e) c(NA, NA))
    list(sigma = exp(o$par[1]), xi = o$par[2], se_xi = se[2],
         converged = o$convergence == 0)
}
gpd_surv <- function(y, sigma, xi) {
    if (abs(xi) < 1e-8) return(exp(-y / sigma))
    z <- pmax(1 + xi * y / sigma, 0)
    z^(-1 / xi)
}

u_probs <- c(0.99, 0.995, 0.999)
gpd_df <- crossing(med_df |> distinct(tag, covariate), u_prob = u_probs) |>
    mutate(fit = pmap(list(tag, covariate, u_prob), \(t, cv, up) {
        x <- med_df$bf_db[med_df$tag == t & med_df$covariate == cv]
        u <- unname(quantile(x, up))
        f <- gpd_fit(x[x > u] - u)
        tibble(u = u, n_u = sum(x > u), n_pod = length(x), sigma = f$sigma,
               xi = f$xi, se_xi = f$se_xi, converged = f$converged,
               endpoint = ifelse(f$xi < 0, u - f$sigma / f$xi, Inf))
    })) |>
    unnest(fit)

#' (b): observed vs. predicted POD exceedances at the primary threshold.
gof_df <- gpd_df |>
    filter(u_prob == u_probs[1]) |>
    mutate(chk = pmap(list(tag, covariate, u, n_u, sigma, xi), \(t, cv, u, n_u, s, xi) {
        x <- med_df$bf_db[med_df$tag == t & med_df$covariate == cv]
        lv <- c(quantile(x, c(0.999, 0.9999)), max = max(x))
        obs <- map_int(lv, \(l) sum(x >= l))
        pred <- n_u * gpd_surv(lv - u, s, xi)
        tibble(level = names(lv), bf_db = unname(lv), observed = obs,
               predicted = pred,
               lo = qpois(0.025, pred), hi = qpois(0.975, pred),
               inside = obs >= lo & obs <= hi)
    })) |>
    select(tag, covariate, chk) |>
    unnest(chk)

works_df <- gpd_df |>
    group_by(tag, covariate) |>
    summarize(xi_overlap = max(xi - 1.96 * se_xi) <= min(xi + 1.96 * se_xi),
              converged = all(converged), .groups = "drop") |>
    left_join(gof_df |>
                  group_by(tag, covariate) |>
                  summarize(gof_inside = all(inside), .groups = "drop"),
              by = c("tag", "covariate")) |>
    mutate(works = xi_overlap & converged & gof_inside)

write_csv(gpd_df, "_data/baypass-pod-gpd.csv")

cat("\n== 4. GPD tail fit of POD median BFs (sensitivity)\n")
gpd_df |>
    mutate(across(c(u, sigma, xi, se_xi, endpoint), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()
cat("\nObserved vs. predicted POD exceedances (threshold at quantile 0.99):\n")
gof_df |>
    mutate(across(c(bf_db, predicted), \(x) round(x, 2))) |>
    as.data.frame() |>
    print()
cat("\nDoes the fit work? (criteria in the script)\n")
print(as.data.frame(works_df))

#' QQ plots: exceedances over the primary threshold vs. fitted GPD.
gpd_qq <- gpd_df |>
    filter(u_prob == u_probs[1]) |>
    mutate(qq = pmap(list(tag, covariate, u, sigma, xi), \(t, cv, u, s, xi) {
        y <- sort(med_df$bf_db[med_df$tag == t & med_df$covariate == cv])
        y <- y[y > u] - u
        pp <- (seq_along(y) - 0.5) / length(y)
        fitted <- if (abs(xi) < 1e-8) -s * log(1 - pp) else
            s / xi * ((1 - pp)^(-xi) - 1)
        tibble(empirical = y + u, fitted = fitted + u)
    })) |>
    select(tag, covariate, qq) |>
    unnest(qq)
dir.create("_plots", showWarnings = FALSE)
p_qq <- gpd_qq |>
    ggplot(aes(fitted, empirical)) +
    geom_abline(linetype = 2, color = "gray50") +
    geom_point(size = 0.5) +
    facet_grid(covariate ~ tag) +
    labs(x = "GPD quantile (dB)", y = "POD median BF (dB)") +
    theme_bw()
ggsave("_plots/baypass-pod-gpd-qq.pdf", p_qq, width = 7, height = 6)



# =============================================================================*
# ---- 5. q-values for the real SNPs ----
# =============================================================================*


#' Statistic (owner, 2026-11-19): median BF, with ties broken by median z
#' (|M_Beta| / SD_Beta); a POD SNP is at least as extreme as a real SNP if
#' its BF is larger, or equal and its z is at least as large.
#' Empirical p = (1 + POD SNPs at least as extreme) / (POD SNPs + 1), so
#' the smallest possible p is 1 / (n_pod + 1). Storey's q-values with
#' `qvalue` defaults (null proportion pi0 estimated by smoother over
#' lambda), per setting x covariate over all its real SNPs (3 subsamples).
#' `beyond_null`: no POD SNP is at least as extreme, so p is only a bound
#' (owner, 2026-11-19: flag these instead of GPD tail p-values, since the
#' tail fit fails, section 4). POD medians of BF and z come from
#' `_R/baypass-pod-stat-compare.R` (`pod-null-stats.rds`).
if (compare_real) {
    bf_df <- read_rds("_data/baypass-bf.rds")
    stopifnot(all(bf_df$n_runs == n_runs), "z" %in% names(bf_df))
    pod_null <- read_rds(file.path(pod_dir, "pod-null-stats.rds"))
    #' Correction of the null for P(δ) (owner, 2026-11-26): BayPass's BF
    #' scales with odds(P(δ)), and the real P(δ) is above the POD's in
    #' some pairs (`_R/baypass-pdelta-check.R`), so POD BFs are raised by
    #' Δ = 10 log10[odds(real P(δ)) / odds(POD P(δ))] dB (means over runs;
    #' `_R/baypass-pdelta-tolerance.R` → `_data/baypass-pdelta-shift.csv`;
    #' no shift where Δ <= 0). POD SNPs at the ceiling stay there, others
    #' are capped at it. Primary: shift Δ; sensitivity: 2Δ (the mechanism's
    #' slope at the POD's 99.9% quantile was 1.6, SE 0.19) and none.
    shift_df <- read_csv("_data/baypass-pdelta-shift.csv", col_types = cols()) |>
        mutate(delta = pmax(delta, 0))
    #' BFs at the ceiling (real or POD) are set to exactly `bf_ceiling`, so
    #' shifted POD SNPs that reach it tie with real SNPs there and the z
    #' tie-break applies.
    snap_ceiling <- function(bf) ifelse(bf >= bf_ceiling - 1e-3, bf_ceiling, bf)
    shift_null <- function(nbf, d) snap_ceiling(pmin(snap_ceiling(nbf) + d, bf_ceiling))
    #' Depth-stratified null (owner, 2026-11-30): the real top SNPs hold
    #' 2-6x the POD's share of low-depth SNPs (`_R/baypass-depth-check.R`),
    #' so each real SNP is compared only with POD SNPs of similar median
    #' relative depth (depth / pool median; `_R/baypass-snp-depth.R`).
    #' Strata: bins between quantiles 0.01, 0.05, 0.25, 0.5, 0.75, 0.95,
    #' and 0.99 of the POD's relative depth in each setting, narrow in the
    #' tails where the mismatch is and holding >= 4,000 POD SNPs each (so
    #' the smallest p is 1 / 4,001 in the end bins). Real SNPs outside the
    #' POD's range go to the end bins. p = (1 + POD SNPs of the stratum at
    #' least as extreme) / (POD SNPs of the stratum + 1); Storey's q over
    #' all SNPs of the pair. Sensitivity: deciles of POD relative depth.
    #' Variants (primary first): stratified with shift Δ; stratified with
    #' 2Δ and with no shift; deciles with Δ; unstratified with Δ (the
    #' primary before 2026-11-30) and with no shift (the rule of
    #' 2026-11-19).
    strata_probs <- list(strata = c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99),
                         deciles = seq(0.1, 0.9, 0.1),
                         none = numeric(0))
    variants <- tribble(
        ~name,          ~strata,   ~mult,
        "primary",      "strata",  1,
        "strat_x2",     "strata",  2,
        "strat_none",   "strata",  0,
        "deciles",      "deciles", 1,
        "unstrat",      "none",    1,
        "unstrat_none", "none",    0)
    snp_depth <- read_rds("_data/baypass-snp-depth.rds")
    pod_depth <- read_rds(file.path(pod_dir, "pod-rel-depth.rds"))
    bf_df <- bf_df |>
        mutate(contig = as.character(contig)) |>
        left_join(snp_depth |> select(tag, sub, contig, pos, rel_depth),
                  by = c("tag", "sub", "contig", "pos"))
    stopifnot(!anyNA(bf_df$rel_depth))
    #' POD SNPs at least as extreme as each (bf, z): strictly larger BF,
    #' plus equal BF with z at least as large.
    count_ge <- function(bf, z, nbf, nz) {
        sbf <- sort(nbf)
        n <- length(nbf)
        cnt <- n - findInterval(bf, sbf)
        tied <- which(bf %in% nbf)
        if (length(tied) > 0) {
            for (v in unique(bf[tied])) {
                i <- tied[bf[tied] == v]
                zz <- sort(nz[nbf == v])
                cnt[i] <- cnt[i] + length(zz) -
                    findInterval(z[i], zz, left.open = TRUE)
            }
        }
        cnt
    }
    q_df <- bf_df |>
        group_by(tag, covariate) |>
        group_split() |>
        map(\(x) {
            nl <- pod_null |>
                filter(tag == x$tag[[1]], covariate == x$covariate[[1]])
            d <- shift_df$delta[shift_df$tag == x$tag[[1]] &
                                    shift_df$covariate == x$covariate[[1]]]
            stopifnot(length(d) == 1)
            out <- x |>
                select(tag, covariate, sub, mrk, contig, pos, bf_db, z,
                       n_runs_ceiling) |>
                mutate(delta = d)
            pd <- pod_depth$rel_depth[pod_depth$tag == x$tag[[1]]]
            stopifnot(length(pd) == nrow(nl))
            out$stratum <- NA_integer_
            for (v in seq_len(nrow(variants))) {
                k <- variants$name[[v]]
                edges <- unname(quantile(pd, strata_probs[[variants$strata[[v]]]]))
                s_real <- findInterval(x$rel_depth, edges) + 1L
                s_pod <- findInterval(pd, edges) + 1L
                nbf <- shift_null(nl$bf, variants$mult[[v]] * d)
                cnt <- integer(nrow(x))
                n_s <- integer(nrow(x))
                for (j in unique(s_real)) {
                    i <- which(s_real == j)
                    pj <- which(s_pod == j)
                    cnt[i] <- count_ge(snap_ceiling(x$bf_db[i]), x$z[i],
                                       nbf[pj], nl$z[pj])
                    n_s[i] <- length(pj)
                }
                p <- (1 + cnt) / (n_s + 1)
                qv <- qvalue::qvalue(p)
                sfx <- if (k == "primary") "" else paste0("_", k)
                out[[paste0("p_emp", sfx)]] <- p
                out[[paste0("q", sfx)]] <- qv$qvalues
                out[[paste0("pi0", sfx)]] <- qv$pi0
                out[[paste0("beyond_null", sfx)]] <- cnt == 0
                if (k == "primary") {
                    out$stratum <- s_real
                    out$rel_depth <- x$rel_depth
                    out$n_pod_stratum <- n_s
                }
            }
            out
        }) |>
        list_rbind()
    write_rds(q_df, "_data/baypass-qvalues.rds", compress = "gz")

    cat("\n== 5. Candidates by Storey's q-value (empirical p; BF with z",
        "tie-break; POD null shifted by delta dB and stratified by read",
        "depth)\n")
    q_df |>
        group_by(tag, covariate) |>
        summarize(snps = n(),
                  delta = delta[[1]],
                  pi0 = pi0[[1]],
                  min_p = min(p_emp),
                  q05 = sum(q <= 0.05),
                  q10 = sum(q <= 0.10),
                  beyond_null = sum(beyond_null),
                  at_ceiling = sum(bf_db >= bf_ceiling - 1e-3),
                  min_bf_db_q05 = suppressWarnings(min(bf_db[q <= 0.05])),
                  min_bf_db_q10 = suppressWarnings(min(bf_db[q <= 0.10])),
                  .groups = "drop") |>
        mutate(across(c(delta, pi0, min_bf_db_q05, min_bf_db_q10),
                      \(x) round(x, 3)),
               min_p = signif(min_p, 3)) |>
        as.data.frame() |>
        print()
    cat("\nSensitivity (variants in the step-5 notes): SNPs at q <= 0.10,",
        "beyond the null, smallest q, and pi0\n")
    sens <- map(variants$name, \(k) {
        sfx <- if (k == "primary") "" else paste0("_", k)
        q_df |>
            group_by(tag, covariate) |>
            summarize(variant = k,
                      q10 = sum(.data[[paste0("q", sfx)]] <= 0.10),
                      beyond = sum(.data[[paste0("beyond_null", sfx)]]),
                      min_q = min(.data[[paste0("q", sfx)]]),
                      pi0 = .data[[paste0("pi0", sfx)]][[1]],
                      .groups = "drop")
    }) |>
        list_rbind() |>
        mutate(across(c(min_q, pi0), \(x) signif(x, 3)))
    sens |>
        pivot_wider(names_from = variant, values_from = c(q10, beyond, min_q, pi0)) |>
        select(tag, covariate, starts_with("q10"), starts_with("beyond"),
               starts_with("min_q")) |>
        as.data.frame() |>
        print()
    cat("\nPrimary (stratified, shift delta), by depth stratum: real SNPs,",
        "POD SNPs, and observed / expected share of p <= 0.001 (1 = null)\n")
    q_df |>
        group_by(tag, covariate, stratum) |>
        summarize(depth_from = round(min(rel_depth), 2),
                  depth_to = round(max(rel_depth), 2),
                  real = n(), pod = n_pod_stratum[[1]],
                  oe_p001 = round(mean(p_emp <= 0.001) / 0.001, 2),
                  beyond = sum(beyond_null), .groups = "drop") |>
        as.data.frame() |>
        print()
    #' Share of real SNPs with p at or below a level vs. the level itself
    #' (what a null would give): above 1 means more small p-values than
    #' the null.
    cat("\nObserved / expected share of p-values <= level:\n")
    q_df |>
        group_by(tag, covariate) |>
        summarize(p_1e1 = mean(p_emp <= 0.1) / 0.1,
                  p_1e2 = mean(p_emp <= 0.01) / 0.01,
                  p_1e3 = mean(p_emp <= 0.001) / 0.001,
                  p_1e4 = mean(p_emp <= 1e-4) / 1e-4,
                  .groups = "drop") |>
        mutate(across(where(is.double), \(x) round(x, 2))) |>
        as.data.frame() |>
        print()
    cat("\nReal SNPs beyond the null (no POD SNP at least as extreme):\n")
    q_df |>
        filter(beyond_null) |>
        arrange(tag, covariate, desc(bf_db), desc(z)) |>
        select(tag, covariate, contig, pos, bf_db, z, n_runs_ceiling, p_emp, q) |>
        mutate(across(c(z, q), \(x) signif(x, 3))) |>
        as.data.frame() |>
        print()
}

sink()
#' Printed tables pad lines with spaces; strip them.
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
