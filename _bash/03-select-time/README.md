# `03-select-time/`: BayPass

Tests for SNPs whose allele frequencies covary with *T. gracilentus*
abundance across the 18 time-series pools (`../samples/time-pools.txt`). Runs in `baypass-env`
(BayPass 3.1 in the v2.2.0 container; existing results used 2.31).

Everything runs for a grid of missing-data settings: the minimum proportion
of pools with data at a SNP (`MIN_PROP_POOLS` = 0.5, 0.75, 1.0; tags
`mp050`, `mp075`, `mp100`). All are reported; `mp075` is the main analysis
(decided 2026-10-13). Missingness tracks pool coverage, so it isn't random
with respect to abundance, and published thresholds vary widely.

| Step | Does | Jobs | Output (`/staging/l/lnell/dna/baypass/`) |
|---|---|---|---|
| `00-baypass-inputs` | Read `count_masked_time.sync.gz` with poolfstat (`popsync2pooldata`, default filters), with masked pools as 0 counts (BayPass treats these as missing data, manual v3.1 §2.2.1); keep SNPs with data in ≥ `MIN_PROP_POOLS` of pools and mean reference-allele read proportion (over pools with data) in (0.1, 0.9); write genotype, pool-size, SNP-detail, and logN covariate files, for all SNPs and as 3 thinned subsamples | one per setting (3; `baypass_inputs_info.txt`) | `baypass-inputs_<tag>.tar.gz`, `baypass-inputs_<tag>_3.tar.gz` |
| `01-baypass-init` | Core model to estimate Ω (population covariance matrix) on each of the 3 thinned subsamples (`sub1`–`sub3`) of each setting | 9 (`baypass_init_info.txt`) | `init/baypass-init-<tag>-sub<k>.tar.gz` |
| `02-check-omegas` | FMD distances (Förstner and Moonen 2003) between the subsamples' Ω within each setting; reports PASS if all pairs are < 0.5 (Gautier 2015), else WARN. Diagnostic only | 1 | `init/omega-check.tsv` |
| `03-baypass-beta` | Covariate model (`-auxmodel`) on each subsample with that subsample's Ω, one covariate per job (`covariates/`: `hm_logN_6` primary, `logN` and `logN_lag1` sensitivity), with Ising β = 0 (β = 1 dropped 2026-11-04: LD extent unknown), runs 1–10; keeps the subsample's `snpdet` file for combining. Second list (2026-12, `_R/env-design.md`): covariates timed by mechanism, mp075 only, submitted with `condor_submit InfoFile=baypass_beta_env_info.txt 03-baypass-beta.sub`; pools a covariate lacks (`covariates/<name>.pools`) are dropped from the inputs and Ω by `bin/baypass-drop-pools.sh` | 270 (`baypass_beta_info.txt`); 210 (`baypass_beta_env_info.txt`) | `beta/baypass-<tag>-sub<k>-beta<β>-run<r>.tar` |
| `03-baypass-beta-indel` | The same covariate model (`03-baypass-beta.sh`, 7th argument `indel-nonhp` or `indel-hp`) on the indel sets of `_R/indel-combine.R` (mp075), one set each, Ω of SNP subsample 1; single-generation covariates (`logN_lag1`, `logN`, `wtemp_1`, `d13C_1`, `cohort`), runs 1–10. Needs `indel-inputs_mp075.tar.gz` uploaded to `/staging/l/lnell/dna/baypass/` | 100 (`baypass_beta_indel_info.txt`) | `beta/baypass-mp075-<set>-<covariate>-beta0-run<r>.tar` |
| 21-pool runs (2026-12-16) | `00-baypass-inputs` with pool set `time21` (third column), `01-baypass-init`, `02-check-omegas` (`Tags=`), and `03-baypass-beta` for tag `mp075n21`: 17 SN + 4 non-SN pools, SN + KS abundance, covariates `logN_snks` and `logN_lag1_snks` (`_R/baypass-covariates-n21.R`). Submit with `InfoFile=baypass_{inputs,init,beta}_n21_info.txt`; order in `../RERUN-CHECKLIST.md`, section N | 1 + 3 + 1 + 60 | as above, tag `mp075n21` |
| `04-baypass-pod` | BF cutoff calibration: the same covariate model on pseudo-observed data (PODs: simulated with no covariate association from each setting's subsample-1 Ω, real π, pool sizes, and depths; `_R/baypass-pod-inputs.R`), every covariate, runs 1–10 with the real runs' seeds; plus one core-model run per setting to check the Ω re-estimated from the POD. Needs `baypass-pod-inputs.tar.gz` uploaded to `/staging/l/lnell/dna/baypass/` | 93 (`baypass_pod_info.txt`) | `pod/baypass-pod-<tag>-<covariate>-run<r>.tar` |
| `05-baypass-pod-test` | Test of a bias correction for the POD Ω (`_R/baypass-pod-correct.R`): core model on 100,000-SNP test PODs per setting, simulated from the source Ω (`base`) or from Ω rescaled by BayPass's per-pool shortfall (`corrected`). Needs `baypass-pod-test-inputs.tar.gz` uploaded to `/staging/l/lnell/dna/baypass/` | 6 (`baypass_pod_test_info.txt`) | `pod/baypass-podtest-<tag>-<variant>.tar` |
| `06-baypass-pod-spike` | Power test of candidate statistics (`_R/baypass-pod-spike.R`): the covariate model on a 100,000-SNP mp075 POD with 1,000 spiked-in associations with `hm_logN_6`, 10 runs with the real runs' seeds. Needs `baypass-pod-spike-inputs.tar.gz` uploaded to `/staging/l/lnell/dna/baypass/` | 10 (`baypass_pod_spike_info.txt`) | `pod/baypass-podspike-run<r>.tar` |

Subsamples (owner, 2026-11-04): `00-baypass-inputs` deals SNPs in genome
order to 3 subsamples in turn (poolfstat thinning), so they don't overlap
and together hold every SNP. A full-set core-model run took ~71 h for
`mp050` (1.02 million SNPs), at CHTC's 72-h limit. Results are combined
across subsamples locally. Neighboring SNPs in a subsample are ~270 bp
apart (`mp050`), so subsamples still carry LD.

## Inputs

- `00-baypass-inputs` needs `/staging/l/lnell/tany-sample-info.tar.gz`,
  containing `_data/full-sample-info.csv` and `_data/tany-abundances.csv`
  (see comments at the top of the script for how to make and upload it), and
  `snape/count_masked_time.tar` from `02-allele-freqs/04-combine-syncs`.
- Job lists `baypass_inputs_info.txt` (`tag,min_prop_pools`),
  `baypass_init_info.txt` (`tag,subsample`), and `baypass_beta_info.txt`
  (`ising_beta,run,seed,tag,subsample,covariate`) are written by
  `_R/make-job-lists.R`. Covariate files (`covariates/<name>.txt`, one
  value per pool in `../samples/time-pools.txt` order) are written by
  `_R/baypass-covariates.R` (owner's choices, 2026-11-04):
  - `hm_logN_6` (primary): log harmonic mean of (N + 1) over the 6
    generations before the pool (effective size over the recent past,
    including crashes);
  - `logN`: log(1 + N) in the pool's generation (the 2025 covariate);
  - `logN_lag1`: log(1 + N) one generation earlier.

  Covariates timed by mechanism (`_R/env-design.md`, owner 2026-12-04;
  arithmetic means over w generations, w = 1 or 6; larval windows end at
  the pool's generation t, adult windows at t−1): `logN_adult6`
  (t−6..t−1), `logN_larval6` (t−5..t), `wtemp_1` and `wtemp_6` (water-
  temperature anomaly), `d13C_1` and `d13C_6` (δ13C anomaly; `d13C_1`
  lacks SN-1-02_S55, so its runs use 16 pools), and `cohort` (b = 1).
  `logN` and `logN_lag1` are the w = 1 abundance covariates. Each
  covariate also has `covariates/<name>.pools` (1 = pool used).

  Each runs in its own job, because the AUX model with several covariates
  in one file fits a multiple regression (manual v3.1, §6.2). Seeds reproduce the 2025 runs and are shared
  across settings and subsamples.
- Seeds for `01-baypass-init` are fixed in the script.

## Before re-running (see `TODO.md`)

- Both BayPass scripts set `-nval` (`NVAL=5000`; 3.1's default is 250).
  Expect roughly 25–50 h per job with 8 CPUs (2.31 runs with ≤ 35,000
  iterations took 9–12 h; 5,000 samples under 3.1 defaults is ~102,000
  iterations). That's 6 Ω jobs plus 60 covariate jobs. CHTC's default run
  limit is 72 h. Measured 2026-11-04: ~2.5 s per iteration on 1.02 million
  SNPs (~71 h), hence the subsamples. Check the first covariate job's
  progress before submitting the rest.
  BayPass 3.1 scales covariates by default (2.31 runs used raw logN).
- Existing Ω came from 2.31 with 8 threads, affected by a bug fixed in 2.4.
- Local analysis of outputs: `_R/baypass-check-omegas.R`,
  `_R/baypass-analysis.R`, `_R/baypass-check-candidates.R`. These read the
  2025 output names (no setting tag) and need updating for the grid.
