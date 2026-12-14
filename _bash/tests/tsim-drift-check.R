#'
#' Does the simulator's drift match the drift the fitted model assumes?
#' (`_bash/bin/tsim-functions.R`.) The model's covariance of true
#' frequencies between pools i and j is p (1 - p) theta min(Dbase_i,
#' Dbase_j). This simulates many SNPs with s = 0, b = 0, no pool or read
#' noise (true frequencies only), starting at frequency 0.5, and compares
#' the empirical covariance matrix of the true frequencies at the 21
#' pools' generations with that formula, for drift A and B at 1x and 10x.
#'
#' Run from the repo root:
#'   Rscript _bash/tests/tsim-drift-check.R | sed 's/[[:space:]]*$//' > _data/tsim-drift-check.txt
#'

suppressPackageStartupMessages(library(tidyverse))
source("_bash/bin/tsim-functions.R")
set.seed(472189113)

gens <- tsim_generations(read_csv("_data/tany-abundances.csv",
                                  show_col_types = FALSE))
pools <- read_lines("_bash/samples/trajectory-pools.txt")
pinfo <- tsim_pool_info(pools, rep(80, length(pools)), rep(0, length(pools)),
                        gens)
K <- 2e5
theta_1x <- c(A = 1.17e-5, B = 1.22e-4)

res <- expand_grid(model = c("A", "B"), strength = c(1, 10)) |>
    pmap(\(model, strength) {
        theta <- theta_1x[[model]] * strength
        # start at 0.5 at g0: a such that logit p(g0) = 0 with s = b = 0
        x <- tsim_simulate(rep(0, K), rep(0, K), rep(0, K), pinfo, gens,
                           model, theta,
                           matrix(1L, K, length(pools)))
        P <- x$p_true
        emp <- cov(P)
        Db <- if (model == "A") pinfo$Dbase_A else pinfo$Dbase_B
        expd <- 0.25 * theta * outer(Db, Db, pmin)
        o <- order(pinfo$g)
        last <- o[length(o)]
        tibble(model, strength,
               var_last_emp = emp[last, last],
               var_last_expected = expd[last, last],
               ratio_var_last = emp[last, last] / expd[last, last],
               ratio_all_median = median((emp / expd)[expd > 0]),
               cor_emp_exp = cor(emp[expd > 0], expd[expd > 0]))
    }) |>
    list_rbind()

cat("== Simulated vs. model drift covariance of true frequencies,", K,
    "SNPs starting at 0.5\n")
cat("(ratio 1 = the simulator adds the drift the model assumes; the model's",
    "p(1 - p) is evaluated at 0.5 here, so ratios slightly below 1 are",
    "expected as frequencies spread)\n\n")
res |>
    mutate(across(where(is.double), \(x) signif(x, 3))) |>
    as.data.frame() |>
    print()
