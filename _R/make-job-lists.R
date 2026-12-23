
#'
#' Write the files that HTCondor `.sub` files in `_bash/` queue jobs from.
#' Run from the repo root. Re-run if samples or QC decisions change.
#'
#' Outputs:
#'   _bash/samples/all-pools.txt            all sequenced pools (one per line)
#'   _bash/samples/all-pools-n-adults.txt   pool,n_adults (comma separated)
#'   _bash/samples/time-pools-candidates.txt   all time-series (SN) pools
#'   _bash/samples/space-pools-candidates.txt  all spatial (2019) pools
#'   _bash/samples/time-pools-extra.txt     non-SN Mývatn pools for QC
#'                                          (`03-pool-qc-extra`)
#'   _bash/samples/trajectory-pools.txt     pools for the trajectory model
#'   _bash/samples/n21-extra-pools.txt      its 4 non-SN pools (SNP coverage
#'                                          ceilings for the 21-pool indels)
#'   _bash/samples/time-pools-cov30.txt     time pools with median coverage
#'                                          >= 30 (the 2025 set; sensitivity)
#'   _bash/samples/space-pools-cov30.txt    spatial pools, same criterion
#'
#' The pools actually used (`time-pools.txt`, `space-pools.txt`) are written
#' by `_R/pool-qc.R` from QC metrics (`02-allele-freqs/03-pool-qc`).
#'   _bash/03-select-time/baypass_inputs_info.txt  tag,min_prop_pools,pool_set
#'   _bash/03-select-time/baypass_inputs_n21_info.txt  the same, 21-pool set
#'   _bash/03-select-time/baypass_init_info.txt    tag,subsample
#'   _bash/03-select-time/baypass_init_n21_info.txt  the same, 21-pool set
#'   _bash/03-select-time/baypass_beta_n21_info.txt  as baypass_beta_info, 21-pool set
#'   _bash/03-select-time/baypass_beta_info.txt    ising_beta,run,seed,tag,subsample,covariate
#'   _bash/03-select-time/baypass_beta_env_info.txt  same columns; covariate timing by mechanism
#'   _bash/03-select-time/baypass_beta_indel_info.txt  same plus data (indel set)
#'   _bash/03-select-time/baypass_beta_indel_n21_info.txt  the same, 21-pool set
#'   _bash/03-select-time/baypass_pod_info.txt     run,seed,tag,covariate,covariate_file
#'   _bash/03-select-time/baypass_pod_test_info.txt tag,variant,seed
#'   _bash/03-select-time/baypass_pod_spike_info.txt run,seed
#'   _bash/04-diversity/abc_info.txt               variant,model,batch,seed0,n_sims
#'   _bash/04-diversity/abc_split.txt              variant,model,batch (<batch>s<part>),seed0,n_sims
#'   _bash/samples/indel-pools.txt                 pools for indel calling (17 SN + 18 spatial)
#'   _bash/02-allele-freqs/freebayes_regions.txt   chunk,contig,start,end (1-based, inclusive)
#'   _bash/05-trajectory/tsim_stage1_info.txt      true,fitted,strength,rep,pi0
#'   _bash/05-trajectory/tsim_stage2_info.txt      true,fitted,strength,rep,pi0,set,start,n,chunk
#'

library(tidyverse)


samp_df <- read_csv("_data/full-sample-info.csv", col_types = "cDccidd") |>
    arrange(biotech_id)

write_lines(samp_df$biotech_id, "_bash/samples/all-pools.txt")

samp_df |>
    mutate(x = paste(biotech_id, n_adults, sep = ",")) |>
    getElement("x") |>
    write_lines("_bash/samples/all-pools-n-adults.txt")


#'
#' Candidate pools: all time-series pools from site SN (generation 1 or 2)
#' and all spatial pools (collected in 2019). Time-series pools from other
#' Mývatn sites (KS, H) are excluded (owner, 2026-11-10): the covariate is
#' the SN trap count, and their years differ from SN's (see `TODO.md`).
#'
samp_df |>
    filter(str_detect(biotech_id, "^SN-[12]-")) |>
    getElement("biotech_id") |>
    write_lines("_bash/samples/time-pools-candidates.txt")
samp_df |>
    filter(format(date, "%Y") == "2019") |>
    getElement("biotech_id") |>
    write_lines("_bash/samples/space-pools-candidates.txt")

#'
#' Non-SN Mývatn time-series pools to QC (owner, 2026-12-11), for the
#' trajectory model (`_R/timeseries-design.md`): the five predicted to pass
#' from median coverage (`_data/bed-summs.rds`: 45-167; every SN pool with
#' median coverage >= 36 passed, every one <= 24 failed). QC'd against the
#' SN candidates (`03-pool-qc-extra`, `_R/pool-qc-extra.R`).
#'
extra_pools <- c("H-1-11_S9", "H-1-06_S42", "KS-2-09-B_S48", "KS-1-77_S47",
                 "KS-1-11_S45")
stopifnot(all(extra_pools %in% samp_df$biotech_id))
write_lines(extra_pools, "_bash/samples/time-pools-extra.txt")

#'
#' Pools for the trajectory model (`_R/timeseries-design.md`): the SN
#' pools in use plus the non-SN pools kept after their QC and checks
#' (owner: KS-2-09-B excluded from all analyses, 2026-12-12; KS-1-77 kept,
#' 2026-12-13).
#'
read_lines("_bash/samples/time-pools.txt") |>
    c(setdiff(extra_pools, "KS-2-09-B_S48")) |>
    write_lines("_bash/samples/trajectory-pools.txt")
#' Its 4 non-SN pools alone: `06-snp-maxcov` for the 21-pool indels
#' (`_bash/RERUN-CHECKLIST.md`, N7; the 17 SN pools ran 2026-12-10).
setdiff(extra_pools, "KS-2-09-B_S48") |>
    write_lines("_bash/samples/n21-extra-pools.txt")


#'
#' Pools with median coverage >= 30, copied from the output listed in
#' `_R/sample-qc.R` (section "Final samples to use"). This was the 2025
#' inclusion rule; kept for sensitivity analyses.
#'
time_pools <- c("SN-1-02_S55", "SN-1-07_S23", "SN-1-08_S24", "SN-1-09_S25",
                "SN-1-10_S26", "SN-1-13_S56", "SN-1-14_S27", "SN-1-97_S61",
                "SN-1-99_S28", "SN-2-00_S29", "SN-2-02_S30", "SN-2-07_S31",
                "SN-2-08_S32", "SN-2-15_S34", "SN-2-92_S35", "SN-2-97_S37",
                "SN-2-99_S38")
space_pools <- c("Ash-19_S5", "Blik-19_S6", "Blo-19_S7", "Ellid-19_S8",
                 "Hrisatjorn_S11", "Lei-19_S13", "Lys-19_S14", "Mik-19_S15",
                 "MikW-19_S16", "MyBR-19_S17", "MyKS-19-B_S18", "MySN-19_S19",
                 "Ola-19_S20", "Pernuvatn_S21", "Skj-19_S22", "Sva-19_S39",
                 "Tjornin_S40", "Vik-19_S41")
stopifnot(all(c(time_pools, space_pools) %in% samp_df$biotech_id))

write_lines(time_pools, "_bash/samples/time-pools-cov30.txt")
write_lines(space_pools, "_bash/samples/space-pools-cov30.txt")


#'
#' BayPass is run for a grid of missing-data settings: minimum proportion
#' of pools with data at a SNP (decided 2026-10-13; all are reported, 0.75 is
#' the main analysis). Tags are used in all BayPass file names.
#'
mp_df <- tibble(min_prop_pools = c(0.5, 0.75, 1),
                tag = sprintf("mp%03i", round(100 * min_prop_pools)))
MAIN_TAG <- "mp075"
stopifnot(MAIN_TAG %in% mp_df$tag)
mp_df |>
    mutate(min_prop_pools = format(min_prop_pools, nsmall = 2)) |>
    mutate(pool_set = "time") |>
    select(tag, min_prop_pools, pool_set) |>
    write_csv("_bash/03-select-time/baypass_inputs_info.txt",
              col_names = FALSE)

#' BayPass runs on the 3 thinned subsamples of each setting, each with its
#' own Omega (owner, 2026-11-04): a full-set run took ~71 h for mp050
#' (1.02 million SNPs), at CHTC's 72-h limit; subsamples have ~176k-341k
#' SNPs. Results are combined across subsamples locally.
#' Omega runs: subsamples 1-3 for every setting.
crossing(tag = mp_df$tag, subsample = 1:3) |>
    write_csv("_bash/03-select-time/baypass_init_info.txt", col_names = FALSE)

#' Covariate runs: Ising beta of 0 only (beta = 1 dropped by the owner,
#' 2026-11-04: it assumes associated SNPs cluster through LD, and LD extent
#' in T. gracilentus is unknown), 10 runs each, for every setting and
#' subsample. Seeds are still drawn for beta 0 and 1, so beta-0 seeds match
#' the 2025 runs.
#' Seeds reproduce those of the 2025 runs (originally written via
#' `clipr::write_clip`) and are the same across settings, so settings can
#' be compared run by run (the subsamples hold different SNPs, so sharing
#' seeds across them doesn't correlate their results).
set.seed(1323829402)
x <- expand.grid(beta = 0:1, run = 1:10)
x[["seed"]] <- sample.int(2^31-1, nrow(x))
#' Covariates (`_R/baypass-covariates.R`; owner, 2026-11-04): hm_logN_6 is
#' primary, logN and logN_lag1 are sensitivity analyses. Seeds are shared
#' across covariates.
crossing(as_tibble(x), tag = mp_df$tag, subsample = 1:3,
         covariate = c("hm_logN_6", "logN", "logN_lag1")) |>
    filter(beta == 0) |>
    arrange(tag, subsample, covariate, run, beta) |>
    write_csv("_bash/03-select-time/baypass_beta_info.txt", col_names = FALSE)

#' Covariate timing by mechanism (`_R/env-design.md`; owner, 2026-12-04):
#' the new covariates of `_R/baypass-covariates.R`, mp075 only for now
#' (other settings are a to-do), 3 subsamples, 10 runs with the beta-0
#' seeds above. `logN` and `logN_lag1` (larval and adult abundance at
#' w = 1) are already in `baypass_beta_info.txt`.
crossing(as_tibble(x), tag = "mp075", subsample = 1:3,
         covariate = c("logN_adult6", "logN_larval6", "wtemp_1", "wtemp_6",
                       "d13C_1", "d13C_6", "cohort")) |>
    filter(beta == 0) |>
    arrange(tag, subsample, covariate, run, beta) |>
    write_csv("_bash/03-select-time/baypass_beta_env_info.txt",
              col_names = FALSE)

#' 21-pool runs (owner, 2026-12-16): the 17 SN pools plus the 4 non-SN
#' pools that passed QC (`_bash/samples/trajectory-pools.txt`), with
#' abundance from SN + KS summed per generation (`_R/abundance-snks.R`):
#' tag `mp075n21` (mp075 rule: data in >= 75% of the 21 pools), its own
#' inputs (`00-baypass-inputs`, pool set `time21`) and Ω (3 subsamples),
#' then the two single-generation abundance covariates
#' (`_R/baypass-covariates-n21.R`: `logN_snks`, larval, generation t;
#' `logN_lag1_snks`, adult, t - 1, without KS-1-77, whose t - 1 precedes
#' the counts), 10 runs with the beta-0 seeds above. SNP runs first; the
#' indel runs follow once all SNP runs are done (owner).
tibble(tag = "mp075n21", min_prop_pools = "0.75", pool_set = "time21") |>
    write_csv("_bash/03-select-time/baypass_inputs_n21_info.txt",
              col_names = FALSE)
crossing(tag = "mp075n21", subsample = 1:3) |>
    write_csv("_bash/03-select-time/baypass_init_n21_info.txt",
              col_names = FALSE)
crossing(as_tibble(x), tag = "mp075n21", subsample = 1:3,
         covariate = c("logN_snks", "logN_lag1_snks")) |>
    filter(beta == 0) |>
    arrange(tag, subsample, covariate, run, beta) |>
    write_csv("_bash/03-select-time/baypass_beta_n21_info.txt",
              col_names = FALSE)

#' Indel sets (`_R/indel-combine.R`; `_R/indel-design.md`, decisions 3, 7,
#' 8; owner, 2026-12-09): mp075, Ω of SNP subsample 1, the single-
#' generation covariates, 10 runs with the beta-0 seeds above; queued by
#' `03-baypass-beta-indel.sub`.
crossing(as_tibble(x), tag = "mp075", subsample = 1L,
         covariate = c("logN_lag1", "logN", "wtemp_1", "d13C_1", "cohort"),
         data = c("indel-nonhp", "indel-hp")) |>
    filter(beta == 0) |>
    arrange(data, covariate, run) |>
    select(beta, run, seed, tag, subsample, covariate, data) |>
    write_csv("_bash/03-select-time/baypass_beta_indel_info.txt",
              col_names = FALSE)
#' The same for the 21-pool indel sets (`indel-inputs_mp075n21.tar.gz`;
#' `_bash/RERUN-CHECKLIST.md`, N9): Ω of `mp075n21` subsample 1, the two
#' abundance covariates of the 21-pool SNP runs; 40 jobs.
crossing(as_tibble(x), tag = "mp075n21", subsample = 1L,
         covariate = c("logN_snks", "logN_lag1_snks"),
         data = c("indel-nonhp", "indel-hp")) |>
    filter(beta == 0) |>
    arrange(data, covariate, run) |>
    select(beta, run, seed, tag, subsample, covariate, data) |>
    write_csv("_bash/03-select-time/baypass_beta_indel_n21_info.txt",
              col_names = FALSE)

#' POD runs (`04-baypass-pod`, BF cutoff calibration; 2026-11-07): for each
#' setting, the covariate model on that setting's POD for every covariate,
#' 10 runs with the beta-0 seeds of the real runs (so the median over runs
#' is calibrated with the same seeds), plus one core-model run (seed of
#' `01-baypass-init` subsample 1) to check the Omega re-estimated from the
#' POD. Last column: the covariate file transferred (`hm_logN_6`, unused,
#' for core-model jobs).
bind_rows(
    crossing(as_tibble(x) |> filter(beta == 0) |> select(run, seed),
             tag = mp_df$tag,
             covariate = c("hm_logN_6", "logN", "logN_lag1")),
    tibble(run = 1L, seed = 1141272491L, tag = mp_df$tag, covariate = "core")) |>
    mutate(cov_file = ifelse(covariate == "core", "hm_logN_6", covariate)) |>
    arrange(tag, covariate, run) |>
    select(run, seed, tag, covariate, cov_file) |>
    write_csv("_bash/03-select-time/baypass_pod_info.txt", col_names = FALSE)

#' POD Omega correction test (`05-baypass-pod-test`; `_R/baypass-pod-correct.R`,
#' 2026-11-17): core model on 100,000-SNP test PODs per setting, from the
#' source Omega and from the bias-corrected Omega, with the seed of the
#' POD core-model runs.
crossing(tag = mp_df$tag, variant = c("base", "corrected")) |>
    mutate(seed = 1141272491L) |>
    write_csv("_bash/03-select-time/baypass_pod_test_info.txt",
              col_names = FALSE)

#' Power test of candidate statistics (`06-baypass-pod-spike`;
#' `_R/baypass-pod-spike.R`, 2026-11-18): the covariate model on a spiked
#' mp075 POD, 10 runs with the beta-0 seeds of the real runs.
as_tibble(x) |>
    filter(beta == 0) |>
    select(run, seed) |>
    write_csv("_bash/03-select-time/baypass_pod_spike_info.txt",
              col_names = FALSE)

#' ABC simulations (`04-diversity/01-abc-sims`; design `_R/abc-design.md`):
#' 10,000 per model for the reference table and 1,000 per model held out
#' for parameter recovery (owner, 2026-11-16; the design allows 10,000),
#' in batches of 25 simulations (a 100-simulation M5 batch took 56.6 h,
#' near CHTC's 72-h limit). Simulation i of a batch uses seed seed0 + i,
#' with seed0 = 1e8 x model + 1e7 x variant + 25 x (batch - 1) + 1, so
#' seeds are unique; plus one job for the observed statistics. Rerun with
#' the template-sampling step (design change 13, 2026-11-19): the first
#' run's outputs were moved aside, and every batch now has 25 simulations
#' (main batches 1-400). Batches 1-4 of each model are the pilot.
#' The main run finished 2026-11-23. Sensitivity variants get the same
#' 10,000 simulations per model (400 batches), so their model-choice
#' forests are comparable with the main run's, and no held-out sets.
#' `abc_info.txt` holds only the batches to submit next (`abc_submit`);
#' every list is also written as `abc_info_<name>.txt`, for the record.
abc_variants <- c(main = 0L, holdout = 1L, power = 2L, widen = 3L,
                  older = 4L, mu = 5L)
abc_lists <- list(
    main = bind_rows(
        tibble(variant = "main", model = "observed", batch = 0L),
        crossing(variant = "main", model = paste0("M", 1:5), batch = 1:400),
        crossing(variant = "holdout", model = paste0("M", 1:5),
                 batch = 1:40)),
    #' Sensitivity item 5 first (owner, 2026-11-23): the main run's
    #' support for immigration rests on an excess of rare alleles
    #' (`_data/abc-misfit.txt`), which a pre-1977 expansion could also give.
    older = crossing(variant = "older", model = paste0("M", 1:5),
                     batch = 1:400))
abc_submit <- "older"
abc_rows <- function(x) x |>
    mutate(n_sims = ifelse(model == "observed", 0L, 25L),
           m = suppressWarnings(as.integer(str_remove(model, "^M"))),
           seed0 = ifelse(model == "observed", 0L,
                          1e8 * m + 1e7 * abc_variants[variant] +
                              25L * (batch - 1L) + 1L),
           seed0 = as.integer(seed0)) |>
    select(variant, model, batch, seed0, n_sims)
iwalk(abc_lists, \(x, nm) {
    write_csv(abc_rows(x), sprintf("_bash/04-diversity/abc_info_%s.txt", nm),
              col_names = FALSE)
})
write_csv(abc_rows(abc_lists[[abc_submit]]), "_bash/04-diversity/abc_info.txt",
          col_names = FALSE)

#' Batches split into parts, each part a job of `n_part` simulations with
#' the batch's own seeds (part k: seed0 + n_part (k - 1)), so they give the
#' simulations the batch would have; `abc-combine-split.sh` then joins the
#' parts into the batch's output. `abc_split.txt` lists every part
#' (`check-step.sh` reads it); `abc_split_submit.txt` only those of the
#' rounds in `abc_split_submit_rounds`. `older` batches run 3-8x slower
#' than `main` (single simulations up to 36.6 h in batches that finished,
#' 2026-11-30).
#' Round 1 (2026-11-30): `older` M1 batches held at CHTC's 72-h limit
#' (cluster 12655753), one simulation per job, since these batches hold the
#' slowest draws. Dropping them instead would bias the reference table
#' against slow parameter draws.
#' Round 2 (2026-11-30; owner): all 400 `older` M5 batches, before any
#' started (M5 was the slowest model in `main`: batches up to 56.6 h), 5
#' simulations per job.
#' Round 3 (2026-12-02): `older` batches held at 72 h (cluster 12655753):
#' M1 366, M2 375, M3 53 and 216; one simulation per job.
#' Round 4 (2026-12-02): `older` M3 357, held at 72 h.
#' Round 5 (2026-12-03): `older` M4 22, 40, 42, 90, 199, 260, 271, held at
#' 72 h.
#' Round 6: `older` M4 147, held at 72 h.
#' Round 7 (2026-12-04): `older` M2 12 and M4 20, 281, 395, held at 72 h;
#' one simulation per job.
abc_split <- bind_rows(
    tibble(round = 1L, variant = "older", model = "M1", n_part = 1L,
           batch = c(31L, 45L, 46L, 86L, 113L, 163L, 166L, 195L, 222L, 264L)),
    tibble(round = 2L, variant = "older", model = "M5", n_part = 5L,
           batch = 1:400),
    tibble(round = 3L, variant = "older", n_part = 1L,
           model = c("M1", "M2", "M3", "M3"),
           batch = c(366L, 375L, 53L, 216L)),
    tibble(round = 4L, variant = "older", model = "M3", n_part = 1L,
           batch = 357L),
    tibble(round = 5L, variant = "older", model = "M4", n_part = 1L,
           batch = c(22L, 40L, 42L, 90L, 199L, 260L, 271L)),
    tibble(round = 6L, variant = "older", model = "M4", n_part = 1L,
           batch = 147L),
    tibble(round = 7L, variant = "older", n_part = 1L,
           model = c("M2", "M4", "M4", "M4"),
           batch = c(12L, 20L, 281L, 395L)))
abc_split_submit_rounds <- 7L
abc_split_rows <- abc_split |>
    left_join(abc_rows(bind_rows(abc_lists)), by = c("variant", "model", "batch")) |>
    mutate(part = map2(n_sims, n_part, \(n, k) seq_len(n %/% k))) |>
    unnest(part) |>
    mutate(seed0 = seed0 + n_part * (part - 1L), n_sims = n_part,
           batch = paste0(batch, "s", part)) |>
    arrange(round, variant, model, as.integer(str_remove(batch, "s.*")), part)
stopifnot(!anyNA(abc_split_rows$seed0),
          all(25L %% abc_split$n_part == 0L))
abc_split_rows |>
    select(variant, model, batch, seed0, n_sims) |>
    write_csv("_bash/04-diversity/abc_split.txt", col_names = FALSE)
abc_split_rows |>
    filter(round %in% abc_split_submit_rounds) |>
    select(variant, model, batch, seed0, n_sims) |>
    write_csv("_bash/04-diversity/abc_split_submit.txt", col_names = FALSE)

#' Indel calling (structural-variant option 2; design `_R/indel-design.md`,
#' owner 2026-12-02): the pools used for SNPs, time then space, and the
#' nuclear T. gracilentus contigs in chunks of up to 2 Mb (whole contigs
#' if shorter), one `02-allele-freqs/05-freebayes` job each.
c(read_lines("_bash/samples/time-pools.txt"),
  read_lines("_bash/samples/space-pools.txt")) |>
    write_lines("_bash/samples/indel-pools.txt")
chunk_mb <- 2e6
contig_len <- seqinr::read.fasta("~/_data/midgenomes/assemblies/Tgraci_assembly.fasta.gz",
                                 seqtype = "DNA", as.string = TRUE) |>
    map_int(\(x) nchar(x[[1]]))
#' CONTIG34 is the mitochondrial contig, left out of the hologenome
#' (`00-references/02-hologenome`), so the BAMs have no reads on it.
tibble(contig = names(contig_len), len = contig_len) |>
    filter(contig != "CONTIG34") |>
    mutate(start = map(len, \(l) seq(1, l, by = chunk_mb))) |>
    unnest(start) |>
    mutate(end = pmin(start + chunk_mb - 1, len),
           chunk = sprintf("%s_%03d", contig, (start - 1) %/% chunk_mb + 1)) |>
    select(chunk, contig, start, end) |>
    mutate(across(c(start, end), \(x) format(x, scientific = FALSE, trim = TRUE))) |>
    write_csv("_bash/02-allele-freqs/freebayes_regions.txt", col_names = FALSE)



#'
#' Trajectory model simulation study (`_bash/05-trajectory/`;
#' `_R/timeseries-design.md`, sections 5 and 7). Stage-1 data sets: every
#' true x fitted drift model (A, B) and strength (1, 10), 5 replicates
#' with pi0 = 1, plus replicate 1 with pi0 = 0.99 (the mixed data set).
#' Stage 2, per data set, chunks of up to 5,000 SNPs of each set
#' (`_bash/bin/tsim-job.R`): fitset (9,000), and with pi0 = 1 cells (400)
#' and fnull (10,000); score (20,000) for replicate 1.
#'
tsim_s1 <- expand_grid(true = c("A", "B"), fitted = c("A", "B"),
                       strength = c(1, 10), rep = 1:5, pi0 = 1) |>
    bind_rows(expand_grid(true = c("A", "B"), fitted = c("A", "B"),
                          strength = c(1, 10), rep = 1L, pi0 = 0.99))
write_csv(tsim_s1, "_bash/05-trajectory/tsim_stage1_info.txt",
          col_names = FALSE)
tsim_chunk <- 5000L
tsim_sets <- function(rep, pi0) {
    bind_rows(tibble(set = "fitset", size = 9000L),
              if (pi0 == 1) tibble(set = c("cells", "fnull"),
                                   size = c(400L, 10000L)),
              if (rep == 1) tibble(set = "score", size = 20000L))
}
tsim_s1 |>
    mutate(sets = map2(rep, pi0, tsim_sets)) |>
    unnest(sets) |>
    mutate(start = map(size, \(n) seq(1L, n, by = tsim_chunk))) |>
    unnest(start) |>
    mutate(n = pmin(tsim_chunk, size - start + 1L),
           chunk = (start - 1L) %/% tsim_chunk + 1L) |>
    select(true, fitted, strength, rep, pi0, set, start, n, chunk) |>
    write_csv("_bash/05-trajectory/tsim_stage2_info.txt", col_names = FALSE)
