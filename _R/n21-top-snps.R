#'
#' SNPs for the raw-read (`_R/n21-snp-raw-reads.R`) and linkage
#' (`_R/n21-haplotypes.R`) checks of the 21-pool scan (owner, 2026-12-30):
#' the highest-BF SNP of each top-10 region per covariate that passed the
#' repeat screen (`_data/n21-repeat-screen-regions.csv`), plus the Dhc1
#' SNP, checked before with 17 pools. Gives `targets`, `pools`,
#' `load_n21()` (the 21-pool BayPass inputs), and `covs`.
#'
pools <- read_lines("_bash/samples/trajectory-pools.txt")
cov_nm <- c(logN_snks = "larval", logN_lag1_snks = "adult")
targets <- read_csv("_data/n21-repeat-screen-regions.csv",
                    show_col_types = FALSE) |>
    filter(type == "SNP", !flagged) |>
    transmute(covariate, rank = as.character(rank), contig,
              pos = as.integer(top_pos)) |>
    add_row(covariate = "logN_snks", rank = "Dhc1", contig = "CONTIG39",
            pos = 4267464L) |>
    mutate(id = paste0(contig, ":", pos), timing = unname(cov_nm[covariate]))
stopifnot(nrow(targets) == 17, !anyDuplicated(targets$id))
#' With `N21_EVIDENCE=1`: instead, the SNP leads of all regions >= 30 dB
#' (`_R/n21-evidence-regions.R`), for the evidence summary page.
evidence_run <- Sys.getenv("N21_EVIDENCE") == "1"
if (evidence_run) {
    targets <- read_csv("_data/n21-evidence-leads.csv", show_col_types = FALSE) |>
        filter(type == "SNP") |>
        mutate(rank = as.character(row_number()), .by = covariate) |>
        transmute(covariate, rank, contig, pos = as.integer(pos),
                  id = paste0(contig, ":", pos), timing = unname(cov_nm[covariate]))
    stopifnot(!anyDuplicated(targets$id))
}
covs <- read_csv("_data/baypass-covariates-n21.csv", show_col_types = FALSE)
covs <- covs[match(pools, covs$pool), ]
stopifnot(identical(covs$pool, pools))

#' All SNPs, sorted by contig and position: `snps` (contig, pos, ref, alt,
#' sub) and matrices of alt reads (`a`) and depth (`n`), pools in columns.
load_n21 <- function() {
    tmp <- tempfile()
    untar(tany_dir("baypass-inputs", "baypass-inputs_mp075n21_3.tar.gz"),
          exdir = tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    d <- file.path(tmp, "baypass-inputs_mp075n21")
    det <- map(1:3, \(k) data.table::fread(
        file.path(d, paste0("tany.snpdet.sub", k)), header = FALSE,
        col.names = c("contig", "pos", "ref", "alt")) |>
            as_tibble() |> mutate(pos = as.integer(pos), sub = k)) |>
        list_rbind()
    g <- map(1:3, \(k) as.matrix(data.table::fread(
        file.path(d, paste0("tany.genobaypass.sub", k)), header = FALSE)))
    g <- do.call(rbind, g)
    o <- order(det$contig, det$pos)
    g <- g[o, ]
    a <- g[, seq(2, ncol(g), 2)]
    list(snps = det[o, ], a = a, n = a + g[, seq(1, ncol(g), 2)])
}
safe_cor <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 4 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
    cor(x[ok], y[ok])
}
