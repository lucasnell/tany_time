#'
#' Inputs for the trajectory model's simulation study on the cluster
#' (`_R/timeseries-design.md`, sections 5 and 7). Builds
#' `tany_dir("tsim", "tsim-inputs.tar.gz")`, holding a folder
#' `tsim-inputs/` with:
#'
#'   - `generations.csv`: year, gen, N, logN from
#'     `_data/tany-abundances.csv` (jobs rebuild x and C with
#'     `tsim_generations`);
#'   - `pools.csv`: the 21 trajectory pools
#'     (`_bash/samples/trajectory-pools.txt`) with haplotypes (2 x adults),
#'     true excess noise e (SN pools: `_data/pool-excess.txt`; non-SN:
#'     `_data/timeseries-pool-excess.csv`, fit A; design section 7, item
#'     7), and, for the non-SN pools, the stand-in SN pool and coverage
#'     ratio for depths (`_data/bed-summs.rds` medians);
#'   - `drift.csv`: the drift parameters at 1x from
#'     `_data/ne-model-check.txt` (A: b = 1.17e-5; B: c = 1.22e-4), used as
#'     true values (x 1 or 10) and as the centers of the drift prior
#'     (design section 7, 2026-12-13);
#'   - `depth_sn.rds`: depths of the 17 SN pools (columns) at the mp075
#'     BayPass SNPs of subsample 1 with median relative depth >= 0.5 (as
#'     for the real SNPs since 2026-12-01; pool medians from these SNPs);
#'   - `fbar.rds`: those SNPs' pooled reference-allele frequencies with
#'     minor-allele frequency >= 0.05 (true a_k = logit of a draw).
#'
#' Also writes `_data/timeseries-sim-inputs.txt` (a summary).
#'

suppressPackageStartupMessages(library(tidyverse))
source("_R/data-dir.R")

out_dir <- tany_dir("tsim")
dir.create(out_dir, showWarnings = FALSE)
stage <- file.path(tempfile(), "tsim-inputs")
dir.create(stage, recursive = TRUE)

pools <- read_lines("_bash/samples/trajectory-pools.txt")
sn <- read_lines("_bash/samples/time-pools.txt")
stopifnot(length(pools) == 21, all(sn %in% pools))

# ---- generations ----
abund <- read_csv("_data/tany-abundances.csv", show_col_types = FALSE)
write_csv(abund, file.path(stage, "generations.csv"))

# ---- pools ----
n_adults <- read_csv("_bash/samples/all-pools-n-adults.txt",
                     col_names = c("pool", "n_adults"), col_types = "ci")
old <- read_lines("_data/pool-excess.txt")
old <- old[grepl("^ *[0-9]+ +SN-", old)]
old <- read_table(I(old), col_names = c("i", "pool", "year", "haploid",
                                        "median_depth", "excess", "n_eff",
                                        "omega_diag"),
                  col_types = cols())
new <- read_csv("_data/timeseries-pool-excess.csv", show_col_types = FALSE)
cov_med <- readRDS("_data/bed-summs.rds") |>
    select(pool = sample, median)
standin <- c("H-1-11_S9" = "SN-1-97_S61", "H-1-06_S42" = "SN-1-14_S27",
             "KS-1-77_S47" = "SN-2-15_S34", "KS-1-11_S45" = "SN-2-97_S37")
pool_df <- tibble(pool = pools,
                  n_hap = 2L * n_adults$n_adults[match(pools,
                                                       n_adults$pool)]) |>
    mutate(e = if_else(pool %in% sn,
                       old$excess[match(pool, old$pool)],
                       new$e_A[match(pool, new$pool)]),
           e_source = if_else(pool %in% sn, "pool-excess.txt",
                              "timeseries-pool-excess.csv"),
           standin = unname(standin[pool]),
           ratio = cov_med$median[match(pool, cov_med$pool)] /
               cov_med$median[match(standin, cov_med$pool)])
stopifnot(!anyNA(pool_df$n_hap), !anyNA(pool_df$e),
          all(!is.na(pool_df$ratio) == !pool_df$pool %in% sn))
write_csv(pool_df, file.path(stage, "pools.csv"), na = "")

# ---- drift ----
drift <- tibble(model = c("A", "B"), theta_1x = c(1.17e-5, 1.22e-4))
write_csv(drift, file.path(stage, "drift.csv"))

# ---- depths and mean frequencies ----
tmp <- tempfile()
dir.create(tmp)
untar(tany_dir("baypass-inputs", "baypass-inputs_mp075_3.tar.gz"),
      files = "baypass-inputs_mp075/tany.genobaypass.sub1", exdir = tmp)
geno <- as.matrix(data.table::fread(
    file.path(tmp, "baypass-inputs_mp075/tany.genobaypass.sub1"),
    header = FALSE))
ref <- geno[, seq(1, ncol(geno), 2)]
dep <- ref + geno[, seq(2, ncol(geno), 2)]
storage.mode(dep) <- "integer"
colnames(dep) <- sn
pool_med <- apply(dep, 2, \(x) median(x[x > 0]))
rel <- apply(sweep(dep, 2, pool_med, "/"), 1, \(r) median(r[r > 0]))
keep <- rel >= 0.5
depth_sn <- dep[keep, ]
fbar <- rowSums(ref[keep, ]) / rowSums(dep[keep, ])
fbar <- fbar[pmin(fbar, 1 - fbar) >= 0.05]
write_rds(depth_sn, file.path(stage, "depth_sn.rds"), compress = "gz")
write_rds(fbar, file.path(stage, "fbar.rds"), compress = "gz")

# ---- archive ----
tar_file <- file.path(out_dir, "tsim-inputs.tar.gz")
old_wd <- setwd(dirname(stage))
tar(tar_file, "tsim-inputs", compression = "gzip", tar = "tar")
setwd(old_wd)

out_file <- "_data/timeseries-sim-inputs.txt"
sink(out_file)
cat("== Simulation inputs:", tar_file, "\n")
cat(sprintf("Depth rows: %d of %d mp075 subsample-1 SNPs (median relative depth >= 0.5)\n",
            nrow(depth_sn), nrow(dep)))
cat(sprintf("Mean frequencies (minor >= 0.05): %d\n", length(fbar)))
cat(sprintf("Missing pools per depth row: mean %.2f, max %d\n",
            mean(rowSums(depth_sn == 0)), max(rowSums(depth_sn == 0))))
cat("\nPools:\n")
pool_df |>
    mutate(pool = str_remove(pool, "_S[0-9]+$"),
           standin = str_remove(standin, "_S[0-9]+$"),
           e = signif(e, 3), ratio = round(ratio, 3)) |>
    as.data.frame() |>
    print()
cat("\nDrift at 1x:\n")
print(as.data.frame(drift))
cat("\nMD5 of the archive:", tools::md5sum(tar_file), "\n")
sink()
read_lines(out_file) |>
    str_remove("[[:space:]]+$") |>
    write_lines(out_file)
