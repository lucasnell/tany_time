#'
#' QC of the non-SN Mývatn pools (`_bash/samples/time-pools-extra.txt`;
#' owner, 2026-12-11) by the same rule as the SN pools, refitted to the 30
#' SN candidates plus these pools. The refit decides only these pools; SN
#' pools keep their current decisions (owner, 2026-12-11), because adding
#' pools can drop borderline SN pools for reasons unrelated to them
#' (`_R/pool-qc-add-sim.R`). The refit's SN decisions are reported as
#' `include_refit`, not used.
#'
#' Needs `pool-qc.tar` and `pool-qc-extra.tar`
#' (`_bash/02-allele-freqs/03-pool-qc-extra`) extracted in the local data
#' folder (`tany_dir("pool-qc")`, `tany_dir("pool-qc-extra")`).
#'
#' Outputs: `_data/pool-qc-extra.csv`, `_plots/pool-qc-time-extra.pdf`,
#' and printed comparisons (save with
#' `Rscript _R/pool-qc-extra.R > _data/pool-qc-extra.txt`).
#' Doesn't write any pool list.
#'

POOL_QC_EXTRA <- TRUE
source("_R/pool-qc.R")
