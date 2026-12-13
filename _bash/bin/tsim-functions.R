#'
#' Functions for the trajectory model's simulation recovery study
#' (`_R/timeseries-design.md`, sections 1-2, 5, and 7). Used by the
#' cluster jobs (this folder is transferred with every job) and by local
#' scripts (`source("_bash/bin/tsim-functions.R")`). Needs the tidyverse.
#'
#' Notation (design section 1): generation g = 1 (1977 a), 2, ...; pool j
#' sampled at g_j from n_hap_j haplotypes, with excess noise e_j; SNP k
#' with logit p_k(g) = a_k + s_k C_g + b_k (g - gbar); drift accumulated
#' from the first sampled generation g0 to g is D(g) = theta * Dbase(g):
#'
#'   A (constant Ne):        Dbase(g) = g - g0, theta = b = 1 / (2 Ne);
#'   B (Ne_u = (N_u + 1) / (2 c)): Dbase(g) = sum_{u = g0}^{g - 1} 1 / (N_u + 1),
#'                                 theta = c.
#'



# =============================================================================*
# ---- covariate and pools ----
# =============================================================================*

#' Generations from the abundance file (`_data/tany-abundances.csv`:
#' year, gen (a/b), N, logN = log(1 + N)): g, x = logN centered on its
#' mean over all generations, C = cumulative sum of x through g (larval
#' timing).
tsim_generations <- function(abund) {
    abund |>
        arrange(year, gen) |>
        mutate(g = row_number(), x = logN - mean(logN), C = cumsum(x))
}

#' Generation of each pool from its name (`SN-2-07_S31` = 2007 b).
tsim_pool_gen <- function(pools, gens) {
    m <- stringr::str_match(pools, "^[A-Za-z]+-([12])-([0-9]{2})")
    yy <- as.integer(m[, 3])
    yr <- dplyr::if_else(yy < 70, 2000L + yy, 1900L + yy)
    gn <- dplyr::if_else(m[, 2] == "1", "a", "b")
    out <- gens$g[match(paste(yr, gn), paste(gens$year, gens$gen))]
    stopifnot(!anyNA(out))
    out
}

#' Per-pool quantities for simulating and fitting: generation, centered
#' generation, C at that generation, and the drift basis under A and B.
tsim_pool_info <- function(pools, n_hap, e, gens) {
    g <- tsim_pool_gen(pools, gens)
    g0 <- min(g)
    inv_n <- 1 / (gens$N + 1)
    tibble(pool = pools, g = g, tg = g - mean(g),
           C = gens$C[g], n_hap = n_hap, e = e,
           Dbase_A = g - g0,
           Dbase_B = map_dbl(g, \(gg) if (gg == g0) 0 else
               sum(inv_n[g0:(gg - 1)])))
}



# =============================================================================*
# ---- simulation ----
# =============================================================================*

#' Simulate read counts for K SNPs.
#'
#' Truth: a forward process from g0 to the last sampled generation. Each
#' generation, selection moves logit p by s x_g + b (so that without drift
#' logit p(g) = a + s C_g + b (g - gbar)), then drift draws the next
#' frequency: Binomial(2 Ne, p) / (2 Ne) with 1 / (2 Ne) the drift added
#' that generation (A: theta; B: theta / (N_u + 1)); normal approximation
#' when 2 Ne > 1e9. Pools: pool frequency ~ Beta with mean p and variance
#' p (1 - p) (1 / n_hap + e) (pool sampling plus excess noise); reads ~
#' Binomial(depth, pool frequency). This differs from the fitted
#' multivariate normal on purpose.
#'
#' @param a, s, b    vectors of length K (true values).
#' @param pinfo      from `tsim_pool_info`.
#' @param gens       from `tsim_generations`.
#' @param drift      "A" or "B"; `theta` its parameter (true value).
#' @param depth      K x J matrix of depths (0 = missing pool).
#' @return list(ref = K x J reference-read counts, depth, p_true = K x J
#'   true frequencies at the pools' generations).
tsim_simulate <- function(a, s, b, pinfo, gens, drift, theta, depth) {
    K <- length(a)
    J <- nrow(pinfo)
    stopifnot(length(s) == K, length(b) == K, all(dim(depth) == c(K, J)))
    g0 <- min(pinfo$g)
    g1 <- max(pinfo$g)
    gbar <- mean(pinfo$g)
    clamp <- \(p) pmin(pmax(p, 1e-9), 1 - 1e-9)
    p <- plogis(a + s * gens$C[g0] + b * (g0 - gbar))
    P <- matrix(NA_real_, K, J)
    P[, pinfo$g == g0] <- p
    if (g1 > g0) {
        for (u in g0:(g1 - 1)) {
            # drift during generation u (B: Ne_u from N_u), then the
            # selection step into u + 1:
            incr <- if (drift == "A") theta else theta / (gens$N[u] + 1)
            two_ne <- 1 / incr
            if (two_ne <= 1e9) {
                p <- rbinom(K, round(two_ne), p) / round(two_ne)
            } else {
                p <- clamp(p + rnorm(K, 0, sqrt(p * (1 - p) * incr)))
            }
            p <- clamp(plogis(qlogis(clamp(p)) + s * gens$x[u + 1] + b))
            P[, pinfo$g == u + 1] <- p
        }
    }
    stopifnot(!anyNA(P))
    ref <- matrix(0L, K, J)
    for (j in seq_len(J)) {
        v <- 1 / pinfo$n_hap[j] + pinfo$e[j]
        phi <- 1 / v - 1
        pi_j <- rbeta(K, P[, j] * phi, (1 - P[, j]) * phi)
        ref[, j] <- rbinom(K, depth[, j], pi_j)
    }
    list(ref = ref, depth = depth, p_true = P)
}

#' Depths for K simulated SNPs (design section 7, item 7): whole rows
#' sampled (with replacement) from the SN pools' observed depths
#' (`depth_sn`, SNPs x SN pools, column names = pools; 0 = missing); each
#' non-SN pool takes its stand-in SN pool's depth on the same row, times
#' the ratio of their genome-wide coverage medians (`standin`, `ratio`:
#' named by non-SN pool), rounded.
tsim_depths <- function(K, depth_sn, pools, standin, ratio) {
    rows <- sample.int(nrow(depth_sn), K, replace = TRUE)
    out <- matrix(0L, K, length(pools), dimnames = list(NULL, pools))
    for (p in pools) {
        if (p %in% colnames(depth_sn)) {
            out[, p] <- depth_sn[rows, p]
        } else {
            stopifnot(p %in% names(standin), p %in% names(ratio))
            out[, p] <- as.integer(round(depth_sn[rows, standin[[p]]] *
                                             ratio[[p]]))
        }
    }
    out
}

#' Pooled minor-allele read frequency (over pools with data).
tsim_maf <- function(ref, depth) {
    f <- rowSums(ref) / rowSums(depth)
    pmin(f, 1 - f)
}



# =============================================================================*
# ---- data for Stan ----
# =============================================================================*

#' Stage 1 (design section 2): e_j, theta, and per-SNP a_k, b_k with s = 0.
#' Ragged layout: each SNP's observed pools (depth > 0) in turn.
tsim_stage1_data <- function(ref, depth, pinfo, drift, a_sd = 1.5,
                             b_sd = 0.026, log_theta_mean, log_theta_sd = 3,
                             log_e_mean = log(0.01), log_e_sd = 1.5) {
    obs <- depth > 0
    K <- nrow(ref)
    J <- ncol(ref)
    f <- ref / pmax(depth, 1)
    len <- rowSums(obs)
    stopifnot(all(len >= 2))
    tobs <- t(obs)  # column-major over SNPs
    jj <- row(tobs)[tobs]
    list(K = K, J = J, N = sum(len), len = as.integer(len),
         start = as.integer(cumsum(len) - len + 1),
         jj = as.integer(jj), f = t(f)[tobs], d = t(depth)[tobs],
         n_hap = pinfo$n_hap, tg = pinfo$tg,
         Dbase = if (drift == "A") pinfo$Dbase_A else pinfo$Dbase_B,
         a_mean = qlogis(pmin(pmax(rowSums(ref) / rowSums(depth), 0.01),
                              0.99)),
         a_sd = a_sd, b_sd = b_sd, log_theta_mean = log_theta_mean,
         log_theta_sd = log_theta_sd, log_e_mean = log_e_mean,
         log_e_sd = log_e_sd)
}

#' Stage 2 (one SNP): a, b, s with e_j and theta fixed. `k` indexes a row
#' of `ref` and `depth`; pools without data are dropped.
tsim_stage2_data <- function(k, ref, depth, pinfo, drift, e, theta,
                             a_sd = 1.5, b_sd = 0.026, s_sd = 0.05) {
    o <- depth[k, ] > 0
    list(J = sum(o), f = ref[k, o] / depth[k, o], d = depth[k, o],
         n_hap = pinfo$n_hap[o], e = e[o], C = pinfo$C[o],
         tg = pinfo$tg[o],
         Dbase = (if (drift == "A") pinfo$Dbase_A else pinfo$Dbase_B)[o],
         theta = theta,
         a_mean = qlogis(min(max(sum(ref[k, o]) / sum(depth[k, o]), 0.01),
                             0.99)),
         a_sd = a_sd, b_sd = b_sd, s_sd = s_sd)
}
