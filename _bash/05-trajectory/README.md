# `05-trajectory/`: simulation study of the trajectory model

Simulation recovery study of the allele-frequency trajectory model
(`../../_R/timeseries-design.md`, sections 1-3, 5, and 7), run before
any real data. Data are simulated forward in time (binomial drift, Ne
constant or following the trap counts; pool and read sampling with each
pool's excess noise) and fitted in two stages with CmdStan (`stan-env`,
container v2.8.0): stage 1 estimates each pool's excess noise e_j and
the drift parameter on 9,000 SNPs with s = 0; stage 2 fits each SNP's
a, b, and s with those fixed. Code: `../bin/tsim-job.R`,
`../bin/tsim-functions.R`, `../bin/tsim-stage1.stan`,
`../bin/tsim-stage2.stan`.

| Step | Does | Jobs | Output (`/staging/l/lnell/dna/tsim/`) |
|---|---|---|---|
| `01-stage1` | Simulate one data set of 9,000 SNPs under the true drift model (s = 0, or the mixed set with pi0 = 0.99) and fit stage 1 with the fitted model | 48 (`tsim_stage1_info.txt`): true A/B x fitted A/B x strength 1/10, 5 replicates with pi0 = 1, plus replicate 1 with pi0 = 0.99 | `stage1/tsim-s1-<true><fitted>-x<strength>-r<rep>-p<pi0>.rds` |
| `02-stage2` | Per-SNP stage-2 fits for one chunk (up to 5,000 SNPs) of one set: `fitset` (the stage-1 SNPs), `cells` (100 per s = 0.0025-0.02), `fnull` (10,000 simulated from the stage-1 fit: the null cutoff), `score` (20,000 from the stage-1 set's mixture, replicate 1) | 280 (`tsim_stage2_info.txt`), 1,168,000 fits | `stage2/tsim-s2-<tag>-<set>-c<chunk>.rds` |

Both job lists come from `_R/make-job-lists.R`. Stage 2 needs the
matching stage-1 output. Jobs whose output is already on staging do
nothing. Then, locally, `_R/timeseries-sim-summary.R` (bias, coverage,
cutoffs, false-positive rates, power, the mixture).

## Inputs

`tsim-inputs.tar.gz` from `_R/timeseries-sim-inputs.R` (local; in
`tany_dir("tsim")`), uploaded to `/staging/l/lnell/dna/tsim/`: trap
counts, the 21 trajectory pools with haplotypes, true e_j (SN:
`_data/pool-excess.txt`; non-SN: `_data/timeseries-pool-excess.csv`) and
depth stand-ins, drift parameters at 1x, SN depths at mp075 SNPs, and
their mean frequencies. Summary: `_data/timeseries-sim-inputs.txt`.

## Parameters

- Priors: a ~ N(logit mean frequency, 1.5); b ~ N(0, 0.026); s ~ N(0,
  0.05); log e_j ~ N(log 0.01, 1.5); log theta ~ N(log of the 1x drift
  parameter of the fitted model, 3) (design section 7).
- 4 chains x (500 warmup + 500 sampling); inits uniform(-0.5, 0.5) on
  the non-centered parameters (`init = 0.5`).
- Seeds: simulated data depend on true model, strength, replicate, pi0,
  and set, not on the fitted model, so A and B fits see the same data.
- Local checks: `../tests/tsim-recovery-test.R`
  (`_data/tsim-recovery-test.txt`). `TSIM_SCALE` (environment) shrinks
  every set for local tests of `../bin/tsim-job.R`.

## Before submitting

Run one `01-stage1` job first (it compiles the Stan model inside the
read-only container) and check its time, memory, and fit.
