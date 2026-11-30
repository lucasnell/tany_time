#'
#' Are the strongest real SNPs unusually low-depth, and is the POD null the
#' same? (2026-11-30; prompted by `_R/beyond-null-regions.R`: 9 of the 26
#' regions beyond the null have median relative depth <= 0.29, below all
#' but 0.4% of mp050 SNPs.)
#'
#' POD SNPs each take the read depths of a random real SNP
#' (`_R/baypass-pod-inputs.R`), so the POD has low-depth SNPs at the real
#' rate. If low-depth SNPs reach extreme BFs in the real data far more often
#' than in the POD, the null doesn't hold for them (something in the real
#' low-depth SNPs, such as poorly mapped divergent alleles or paralogs,
#' isn't in the model).
#'
#' Per setting (mp050, mp075) and covariate: share of SNPs with median
#' relative depth (depth / pool median, pools with reads) < 0.3 and < 0.67,
#' among all SNPs and among the top 0.01% and 0.1% by median BF (ties by
#' z), for the real data and the POD. Uses BFs only as ranks.
#'
#' Reads `tany_dir("baypass-inputs")`, `tany_dir("baypass-pod")`
#' (`baypass-pod-inputs.tar.gz`, `pod-null-stats.rds`), and
#' `_data/baypass-qvalues.rds`. Writes `_data/baypass-depth-check.txt`.
#'

library(tidyverse)

source("_R/data-dir.R")

out_file <- "_data/baypass-depth-check.txt"
sink(out_file, split = TRUE)

tags <- c("mp050", "mp075")
covariates <- c("hm_logN_6", "logN", "logN_lag1")

#' Median relative depth per SNP from a genobaypass matrix, given pool
#' medians (from the real SNPs of the setting).
rel_depth_of <- function(g, med = NULL) {
    ref <- g[, seq(1, ncol(g), 2)]
    dep <- ref + g[, seq(2, ncol(g), 2)]
    dep[dep == 0] <- NA
    if (is.null(med)) med <- apply(dep, 2, median, na.rm = TRUE)
    list(med = med,
         rd = apply(sweep(dep, 2, med, "/"), 1, median, na.rm = TRUE))
}

q_df <- read_rds("_data/baypass-qvalues.rds")
pod_null <- read_rds(tany_dir("baypass-pod", "pod-null-stats.rds"))

tmp <- tempfile()
untar(tany_dir("baypass-pod", "baypass-pod-inputs.tar.gz"), exdir = tmp)

res <- list()
for (tag in tags) {
    td <- tempfile()
    untar(tany_dir("baypass-inputs", sprintf("baypass-inputs_%s_3.tar.gz", tag)),
          exdir = td)
    d <- file.path(td, paste0("baypass-inputs_", tag))
    real_rd <- map(1:3, \(k) {
        det <- read_table(file.path(d, paste0("tany.snpdet.sub", k)),
                          col_names = c("contig", "pos", "ref", "alt"),
                          col_types = "cdcc")
        g <- as.matrix(data.table::fread(file.path(d, paste0("tany.genobaypass.sub", k)),
                                         header = FALSE))
        x <- rel_depth_of(g)
        list(med = x$med,
             df = det |> select(contig, pos) |> mutate(sub = k, rel_depth = x$rd))
    })
    unlink(td, recursive = TRUE)
    med <- colMeans(do.call(rbind, map(real_rd, "med")))
    real_rd <- list_rbind(map(real_rd, "df"))
    gp <- as.matrix(data.table::fread(file.path(tmp, paste0("baypass-pod_", tag),
                                                "tany-pod.genobaypass"),
                                      header = FALSE))
    pod_rd <- rel_depth_of(gp, med)$rd
    for (cv in covariates) {
        real <- q_df |>
            filter(tag == !!tag, covariate == cv) |>
            mutate(contig = as.character(contig)) |>
            select(contig, pos, sub, bf_db, z) |>
            left_join(real_rd, by = c("contig", "pos", "sub"))
        stopifnot(!anyNA(real$rel_depth))
        pod <- pod_null |>
            filter(tag == !!tag, covariate == cv) |>
            transmute(bf_db = bf, z, rel_depth = pod_rd)
        stopifnot(nrow(pod) == length(pod_rd))
        summ <- function(x, src) {
            x <- x |> arrange(desc(bf_db), desc(z))
            n <- nrow(x)
            map(c(all = 1, top0.1 = 1e-3, top0.01 = 1e-4), \(f) {
                y <- x |> slice_head(n = ceiling(f * n))
                tibble(snps = nrow(y), lt0.3 = mean(y$rel_depth < 0.3),
                       lt0.67 = mean(y$rel_depth < 0.67))
            }) |>
                list_rbind(names_to = "set") |>
                mutate(source = src)
        }
        res[[paste(tag, cv)]] <- bind_rows(summ(real, "real"), summ(pod, "POD")) |>
            mutate(tag = tag, covariate = cv, .before = 1)
    }
}
unlink(tmp, recursive = TRUE)
res <- list_rbind(res)

cat("== Share of SNPs with median relative depth < 0.3 and < 0.67: all SNPs,",
    "top 0.1% and top 0.01% by median BF (ties by z)\n")
res |>
    pivot_wider(names_from = source, values_from = c(snps, lt0.3, lt0.67)) |>
    select(tag, covariate, set, snps_real, snps_POD, lt0.3_real, lt0.3_POD,
           lt0.67_real, lt0.67_POD) |>
    mutate(across(starts_with("lt"), \(x) round(x, 4))) |>
    as.data.frame() |>
    print()

sink()
read_lines(out_file) |>
    str_trim("right") |>
    write_lines(out_file)
