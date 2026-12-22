#'
#' Settings of the single-locus follow-ups (`_R/dhc1-haplotype.R`,
#' `_R/dhc1-unmasked.R`, `_R/dhc1-insertion.R`). Set `locus_name` before
#' sourcing a script to run it on another locus; the default is the Dhc1
#' SNP. Gives `L`: focal SNP, the covariate it was picked for (its
#' column in `_data/baypass-covariates.csv`), the output prefix, and the
#' read windows of the insertion check (`_R/dhc1-insertion-reads.sh`
#' takes the same windows).
#'
#'   dhc1     the Dhc1 SNP, CONTIG39:4,267,464 (larval abundance)
#'   c39_362  CONTIG39 ~3.62 Mb, top with adult abundance with 17 and 21
#'            pools (owner, 2026-12-22). Focal SNP: the region's highest
#'            17-pool mp075 `logN_lag1` BF (3,621,862: 60.0 dB, z 5.14),
#'            the rule fixed before running these checks. Its high-BF SNPs
#'            span 3,621,438-3,623,168, so read window W1 covers that
#'            +/- ~600 bp. Insertion check on the 21 pools (owner,
#'            2026-12-22), the focal SNP's frequency from the 21-pool
#'            BayPass inputs (`mp075n21`).
#'

if (!exists("locus_name")) locus_name <- "dhc1"
L <- switch(locus_name,
    dhc1 = list(name = "dhc1", ctg = "CONTIG39", pos = 4267464L,
                cov = "logN", label = "the Dhc1 SNP",
                ins_pools = "_bash/samples/time-pools.txt", ins_tag = NA,
                wins = list(W1 = c(4265900L, 4269100L),
                            W2 = c(4272500L, 4273700L))),
    c39_362 = list(name = "c39_362", ctg = "CONTIG39", pos = 3621862L,
                   cov = "logN_lag1", label = "CONTIG39 ~3.62 Mb",
                   ins_pools = "_bash/samples/trajectory-pools.txt",
                   ins_tag = "mp075n21",
                   wins = list(W1 = c(3620800L, 3623800L))),
    stop("unknown locus_name: ", locus_name))
#' Output paths: `_data/<name>-<what>.<ext>`; data folders
#' `tany_dir("<name>-unmasked")` and `tany_dir("<name>-reads")`.
L$out <- \(what, ext = "txt") sprintf("_data/%s-%s.%s", L$name, what, ext)
