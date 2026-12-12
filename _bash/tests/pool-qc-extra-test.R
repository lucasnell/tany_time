#'
#' Local check of the `POOL_QC_EXTRA` mode of `_R/pool-qc.R` (and of its
#' default mode after the change), on stand-in inputs rebuilt from
#' `_data/pool-qc.csv`, without the data drives.
#'
#' 1. Default mode on the rebuilt `pool-qc.tar` contents must reproduce
#'    `_bash/samples/time-pools.txt` and `space-pools.txt`.
#' 2. Extra mode, with the five pools of `time-pools-extra.txt` given the
#'    metrics of five included SN pools (so they should pass), must write
#'    `_data/pool-qc-extra.csv` with 35 time pools, keep the SN pools'
#'    current decisions (the refit's in `include_refit`), write no pool
#'    lists, and print the SN comparison.
#'
#' Runs in a scratch folder (first argument) holding copies of the inputs,
#' so nothing in the repo is written. Run from the repo root:
#' `Rscript _bash/tests/pool-qc-extra-test.R <scratch dir> |
#'     sed 's/[[:space:]]*$//' > _data/pool-qc-extra-test.txt`
#' (the sed strips the trailing spaces of printed tibbles).
#'

suppressPackageStartupMessages(library(tidyverse))

repo <- getwd()
root <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(root), !dir.exists(root))
dir.create(root, recursive = TRUE)
for (d in c("_R", "_data", "_plots", "_bash/samples", "data/pool-qc",
            "data/pool-qc-extra")) {
    dir.create(file.path(root, d), recursive = TRUE)
}
invisible(file.copy(file.path(repo, "_R/pool-qc.R"), file.path(root, "_R")))
invisible(file.copy(file.path(repo, "_data/full-sample-info.csv"),
                    file.path(root, "_data")))
for (f in c("time-pools-candidates.txt", "space-pools-candidates.txt",
            "time-pools-extra.txt", "time-pools.txt")) {
    invisible(file.copy(file.path(repo, "_bash/samples", f),
                        file.path(root, "_bash/samples")))
}
writeLines(sprintf('tany_dir <- function(...) file.path("%s/data", ...)',
                   root),
           file.path(root, "_R/data-dir.R"))

# Stand-in `pool-qc.tar` contents from the saved metrics:
qc <- read_csv(file.path(repo, "_data/pool-qc.csv"), show_col_types = FALSE)
n_sites <- 1e8
sync_tab <- function(d) {
    d |>
        transmute(pool, n_sites = as.integer(n_sites),
                  n_missing = as.integer(round(prop_missing * n_sites)),
                  prop_missing, n_snps = as.integer(n_snps),
                  n_private = as.integer(n_private))
}
files_tab <- function(d) {
    select(d, pool, fastp_gc, fastp_dup, picard_dup, map_rate, usable_rate,
           target_rate, nontarget_rate, mitolike_rate)
}
for (s in c("time", "space")) {
    qc |>
        filter(set == s, !is.na(prop_missing)) |>
        sync_tab() |>
        write_tsv(file.path(root, sprintf("data/pool-qc/pool-qc-sync_%s.tsv",
                                          s)), na = "NA")
}
qc |>
    files_tab() |>
    write_tsv(file.path(root, "data/pool-qc/pool-qc-files.tsv"), na = "NA")

# Stand-in `pool-qc-extra.tar` contents: five included SN pools' metrics.
extra <- read_lines(file.path(repo, "_bash/samples/time-pools-extra.txt"))
donors <- qc |>
    filter(set == "time", include) |>
    slice_head(n = length(extra)) |>
    mutate(pool = extra)
sync_tab(donors) |>
    write_tsv(file.path(root, "data/pool-qc-extra/pool-qc-sync_time.tsv"))
files_tab(donors) |>
    write_tsv(file.path(root, "data/pool-qc-extra/pool-qc-files.tsv"))

run_mode <- function(extra_mode) {
    env <- new.env()
    if (extra_mode) assign("POOL_QC_EXTRA", TRUE, envir = env)
    old <- setwd(root)
    on.exit(setwd(old))
    capture.output(sys.source("_R/pool-qc.R", envir = env))
}

cat("== 1. Default mode\n")
invisible(run_mode(FALSE))
for (s in c("time", "space")) {
    got <- read_lines(file.path(root, sprintf("_bash/samples/%s-pools.txt", s)))
    want <- read_lines(file.path(repo, sprintf("_bash/samples/%s-pools.txt", s)))
    cat(sprintf("%s pools: %i written, %i in the repo list, identical: %s\n",
                s, length(got), length(want), identical(sort(got), sort(want))))
}

cat("\n== 2. Extra mode\n")
# Extra mode reads the current time list (for the SN comparison) and must
# write neither list: restore the repo's time list, remove the space list,
# and check both afterward.
tl <- file.path(root, "_bash/samples/time-pools.txt")
sl <- file.path(root, "_bash/samples/space-pools.txt")
invisible(file.copy(file.path(repo, "_bash/samples/time-pools.txt"), tl,
                    overwrite = TRUE))
invisible(file.remove(sl))
md5_before <- tools::md5sum(tl)
Sys.sleep(1)
mtime_before <- file.mtime(tl)
out <- run_mode(TRUE)
cat(sprintf("Time list unchanged: %s\n",
            unname(tools::md5sum(tl) == md5_before) &&
                file.mtime(tl) == mtime_before))
cat(sprintf("Space list written: %s\n", file.exists(sl)))
ex <- read_csv(file.path(root, "_data/pool-qc-extra.csv"),
               show_col_types = FALSE)
cat(sprintf("Time pools in pool-qc-extra.csv: %i\n", sum(ex$set == "time")))
sn_now <- read_lines(file.path(repo, "_bash/samples/time-pools.txt"))
sn_kept <- ex |> filter(set == "time", include, !pool %in% extra) |>
    getElement("pool")
cat(sprintf("SN decisions kept (include = current list): %s\n",
            setequal(sn_kept, sn_now)))
cat(sprintf("include_refit column present: %s\n",
            "include_refit" %in% names(ex)))
cat(sprintf("Extra pools with all metrics: %i of %i\n",
            sum(ex$pool %in% extra & !ex$missing_metric), length(extra)))
cat(sprintf("Plot written: %s\n",
            file.exists(file.path(root, "_plots/pool-qc-time-extra.pdf"))))
cat("\nPrinted comparison:\n")
i <- grep("^== SN pools", out)
writeLines(out[i:length(out)])
