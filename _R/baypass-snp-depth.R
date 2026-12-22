#'
#' Read depth of every BayPass SNP, real and POD, for the low-depth filter
#' in step 5 of `_R/baypass-pod-threshold.R` (owner, 2026-12-01). The real
#' top SNPs hold 2-6x the POD's share of low-depth SNPs
#' (`_data/baypass-depth-check.txt`), and low-depth frequencies can be
#' distorted by mapping (CONTIG18, `TODO.md`).
#'
#' Relative depth of a SNP: median over pools with reads of depth / the
#' pool's median depth. Pool medians come from the real SNPs of each
#' setting (mean over the 3 subsamples) and are used for the POD SNPs too,
#' since POD SNPs copy the depths of real SNPs (`_R/baypass-pod-inputs.R`).
#'
#' Reads `tany_dir("baypass-inputs")` and
#' `tany_dir("baypass-pod", "baypass-pod-inputs.tar.gz")`. Writes
#' `_data/baypass-snp-depth.rds` (real: tag, sub, contig, pos, rel_depth,
#' missing = pools without reads) and `tany_dir("baypass-pod",
#' "pod-rel-depth.rds")` (POD: tag, rel_depth, missing; rows in POD SNP
#' order, as in `pod-null-stats.rds`).
#'

library(tidyverse)

source("_R/data-dir.R")

#' With `depth_set <- "n21"` set before sourcing: the 21-pool SNPs (tag
#' `mp075n21`; no POD) → `_data/baypass-snp-depth-n21.rds` (same columns).
if (!exists("depth_set")) depth_set <- "rerun"
stopifnot(depth_set %in% c("rerun", "n21"))
tags <- if (depth_set == "rerun") c("mp050", "mp075", "mp100") else "mp075n21"

depth_of <- function(g) {
    ref <- g[, seq(1, ncol(g), 2)]
    dep <- ref + g[, seq(2, ncol(g), 2)]
    dep[dep == 0] <- NA
    dep
}
rel_of <- function(dep, med) {
    list(rel_depth = apply(sweep(dep, 2, med, "/"), 1, median, na.rm = TRUE),
         missing = rowSums(is.na(dep)))
}

if (depth_set == "rerun") {
    ptmp <- tempfile()
    untar(tany_dir("baypass-pod", "baypass-pod-inputs.tar.gz"), exdir = ptmp)
}

real <- list()
pod <- list()
for (tag in tags) {
    td <- tempfile()
    untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s_3.tar.gz", tag)),
          exdir = td)
    d <- file.path(td, paste0("baypass-inputs_", tag))
    subs <- map(1:3, \(k) {
        det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                          col_names = c("contig", "pos", "ref", "alt"),
                          col_types = "cdcc")
        dep <- depth_of(as.matrix(data.table::fread(
            file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE)))
        list(det = det, dep = dep,
             med = apply(dep, 2, median, na.rm = TRUE))
    })
    unlink(td, recursive = TRUE)
    med <- colMeans(do.call(rbind, map(subs, "med")))
    real[[tag]] <- map(1:3, \(k) {
        x <- rel_of(subs[[k]]$dep, med)
        subs[[k]]$det |>
            select(contig, pos) |>
            mutate(tag = tag, sub = k, rel_depth = x$rel_depth,
                   missing = x$missing, .before = 1)
    }) |>
        list_rbind()
    rm(subs)
    cat(tag, ": real SNPs", nrow(real[[tag]]), "; median relative depth",
        round(median(real[[tag]]$rel_depth), 3), "\n")
    if (depth_set == "n21") next
    gp <- depth_of(as.matrix(data.table::fread(
        file.path(ptmp, paste0("baypass-pod_", tag), "tany-pod.genobaypass"),
        header = FALSE)))
    x <- rel_of(gp, med)
    pod[[tag]] <- tibble(tag = tag, rel_depth = x$rel_depth, missing = x$missing)
    cat(tag, ": POD SNPs", nrow(pod[[tag]]), "; median relative depth POD",
        round(median(pod[[tag]]$rel_depth), 3), "\n")
}

if (depth_set == "n21") {
    write_rds(list_rbind(real), "_data/baypass-snp-depth-n21.rds",
              compress = "gz")
} else {
    unlink(ptmp, recursive = TRUE)
    write_rds(list_rbind(real), "_data/baypass-snp-depth.rds", compress = "gz")
    write_rds(list_rbind(pod), tany_dir("baypass-pod", "pod-rel-depth.rds"),
              compress = "gz")
}
