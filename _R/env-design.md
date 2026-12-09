# Design: covariate timing and environmental covariates in BayPass

Status: decisions made by the owner, 2026-12-04, before any of these
covariates was run against allele frequencies. Covariate files and job
lists written the same day (section 8); the cluster runs are not yet
submitted. Changes after this go at the end, with dates and reasons.

Prompt: Botsch et al. 2024 (*Glob. Change Biol.* 30:e17014; Zotero
`EJ6JMT2E`): adult wing length of *T. gracilentus* at Mývatn depends on
cohort, water temperature, abundance, and δ13C (a food-quality proxy) in
the same generation, with a time trend. That is a phenotypic result; it
shows these agents affect a fitness-related trait, not that they select
on genotypes.

## 1. Decisions (owner, 2026-12-04)

- Each covariate window follows its mechanism, fixed before any results:
  windows for selection on larvae end at the sampled generation t;
  windows for selection on adults (mating) end at t−1.
- Abundance over a window is the arithmetic mean of log(1 + N), not the
  harmonic mean of `hm_logN_6`. Reason: with additive selection linear
  in x (s_τ = b x_τ), logit allele frequency changes by about b Σ x_τ
  over the window, an arithmetic sum. The harmonic mean describes drift
  (variance of change), which Ω absorbs, not direction, which β tests.
  Over t−6..t−1 the two correlate 0.97 for the 17 pools
  (`_data/abundance-averaging-check.txt`).
- Hard windows of w = 1 and w = 6 generations for every model, reported
  side by side (no primary w; read from "just w=1 and w=6" and "no" to
  different w by model).
- Both abundance models (adult and larval timing).
- Water temperature and δ13C as their own scans; cohort as its own scan.
- No joint model.
- No time trend.
- mp075 only for now; mp050 and mp100 are a to-do.
- No new PODs before the January 2027 talk; median Bayes factors (dB)
  only (section 6).

## 2. What the design can and can't show

- Genotypes are fixed at conception. Viability selection on larvae of
  generation t changes the frequencies of the adults sampled at t.
  Selection on adults at t (mating) shows up from t+1 onward.
- The sampled males are caught at emergence, so selection on mating
  success at t is not visible at t (`_R/sexsel-design.md`, section 1).
- Allele frequency levels, not changes, are compared across 17 pools
  spread over 24 years. A level reflects selection accumulated over an
  unknown span, so the window is a modelling choice, not an observation.
- The adult abundance window also measures larval crowding indexed by egg
  input (the parents' N); only crowding indexed by the emergence count
  includes N at t. At w = 6 the two abundance covariates correlate 0.93
  (`_data/baypass-covariates.csv`), so their results can't separate the
  mechanisms; at w = 1 they correlate 0.22.
- BayPass BFs carry no direction.

## 3. Covariates

`_R/baypass-covariates.R` → `_bash/03-select-time/covariates/`.

| Covariate | Mechanism | Per-generation value | Window |
|---|---|---|---|
| `logN_lag1` (existing) | Adult density (mating; larval crowding via parents' N) | log(1 + N) | t−1 |
| `logN_adult6` | same | log(1 + N) | t−6..t−1 |
| `logN` (existing) | Larval crowding indexed by emergence | log(1 + N) | t |
| `logN_larval6` | same | log(1 + N) | t−5..t |
| `wtemp_1`, `wtemp_6` | Water temperature during larval growth | `wtempanomz` (z within cohort) | t; t−5..t |
| `d13C_1`, `d13C_6` | Food quality during larval growth | δ13C minus cohort mean | t; t−5..t, observed generations only |
| `cohort` | Seasonally fluctuating selection | 1 = `b`, 0 = `a` | t |

`hm_logN_6` and its runs and PODs stay as they are.

Temperature uses within-cohort anomalies because raw temperature differs
by 2.9 °C between cohorts (r 0.74 with cohort over the 17 pools), and for
odd w the cohort mix of the window would leak into the covariate
(`_data/env-covariate-check.txt`).

Series properties, 1977–2015 (`_data/env-window-check.txt`): log(1 + N)
autocorrelation 0.76, 0.52, 0.19 at lags 1–3 and −0.39 at lag 6 (a cycle
of about 12 generations), so windows longer than ~6 flatten toward a
constant; the temperature anomaly has no autocorrelation (|r| ≤ 0.14);
δ13C 0.40 at lag 1, ~0 after.

Why w = 1 and 6: w = 1 is the convention of temporal-selection studies
(the environment over the interval in which frequencies changed:
Pfenninger & Foucault 2022, *Integr. Comp. Biol.*; Machado et al. 2021,
*eLife*), and assumes strong selection with short memory. w = 6 is the
recovery time after crashes used for `hm_logN_6`, the longest window
before the abundance cycle averages out, and captures any crash in the
previous three years.

Weighted windows: in ecology, weights over past weather are usually
fitted to the data (van de Pol & Cockburn 2011, *Am. Nat.* 177:698;
the `climwin` R package, van de Pol et al. 2016, *Methods Ecol. Evol.*,
Weibull or GEV weights chosen by AICc). Fitting the window per SNP, or
choosing it from genome-wide results, would choose the covariate by its
outcome. An exponential weight is the shape expected if frequencies
partly track the agent each generation, but its half-life is as unknown
as w, so hard windows are used.

## 4. Missing δ13C

13 of 78 generations lack δ13C, and they are mostly crashes (median
log(1 + N) 3.6 vs. 8.8; `_data/env-window-check.txt`): Botsch et al.
couldn't collect enough midges. Imputing from the δ13C series alone
would put average food quality into crash generations, when food was
probably depleted; imputing from abundance would build in the
association under test. So `d13C_6` averages the observed generations
in t−5..t (2–6 per pool; `_data/baypass-covariates.csv`), and `d13C_1`
drops SN-1-02_S55, the one pool without δ13C at t (owner, 2026-12-04).
No new Ω is needed: the Ω of the remaining pools is the submatrix of the
17-pool Ω (marginal of a multivariate normal).
`bin/baypass-drop-pools.sh` removes the pool from the counts, pool
sizes, and Ω in the job (`_bash/tests/baypass-drop-pools-test.sh`).

## 5. Not included

- Joint model (abundance + temperature): at the windows considered the
  covariates are nearly uncorrelated (e.g. r −0.03 between
  `logN_adult6`-like and 2-generation temperature windows;
  `_data/env-covariate-check.txt`), and BayPass fixes each SNP's residual
  covariance at Ω, so an uncorrelated second covariate neither removes
  confounding nor reduces residual variance. δ13C would also be partly
  downstream of abundance (midge peaks precede drops in δ13C; McCormick
  et al. 2022, cited by Botsch et al.).
- Time trend: year is confounded with sample age and probable DNA
  degradation (older archive samples stored worse).
- Air temperature during the adult (swarming) period: not in the Dryad
  data.

## 6. Runs and evidence

- Same settings as `03-baypass-beta` (AUX model, Ising β = 0, Ω of each
  thinned subsample, 10 seeds as in the 2026-11 runs, 5,000 samples,
  covariates scaled by BayPass); mp075, 3 subsamples: 30 jobs per
  covariate, 210 for the 7 new ones (`baypass_beta_env_info.txt`).
- No PODs, so no SNP is called beyond the null and no q-values are
  computed for these covariates. Results: median BF (dB) over runs,
  subsamples stacked, after the depth filter (median relative read depth
  ≥ 0.5), shown as genome-wide distributions and top regions.
  Uncalibrated BFs are displayed but don't make candidates, don't rank
  genes for BLAST or gene-set tests, and aren't compared across
  covariates as evidence of one mechanism over another. Reason: in the
  existing PODs, the 99.99th percentile of null median BFs is 22–29 dB
  depending on covariate (`_data/baypass-pod-threshold.txt`), so among
  ~1 million SNPs more than 100 null SNPs pass Jeffreys' "decisive"
  20 dB, and the null differs by covariate. Those percentiles may be
  shown beside the new BFs as context, labelled as from other covariates.
- A comparison that doesn't need a null: the BFs of the 16 regions
  beyond the null in the existing runs (`_data/beyond-null-regions.csv`)
  under each new covariate.

## 7. Knock-on effects

- `hm_logN_6` is POD-calibrated; the new abundance covariates are not.
  Until PODs are run for them, beyond-null calls remain those of the
  2026-11 covariates.
- The sexual-selection gene-set test (`_R/sexsel-design.md`) used
  `hm_logN_6`; whether to rerun it with `logN_adult6` is the owner's
  call after these runs.

## 8. Changes

- 2026-12-08 (owner): `hm_logN_6` is no longer used. In reports the
  2026-11 covariates `logN` and `logN_lag1` are named `logN_larval1`
  and `logN_adult1`; BayPass files keep their names. Most of the 16
  beyond-null regions were called with `hm_logN_6`'s POD; they're still
  shown as a fixed set of regions.
- 2026-12-09 (owner): only the single-generation covariates (w = 1:
  `logN_adult1`, `logN_larval1`, `wtemp_1`, `d13C_1`, and `cohort`) are
  followed up, for SNPs and indels. Six-generation windows are probably
  too long unless the generations are weighted; their runs stay on
  record.

## 9. Files

- `_R/baypass-covariates.R`: covariate (`.txt`) and pool-mask (`.pools`)
  files for all ten covariates; `_data/baypass-covariates.csv`. The three
  existing `.txt` files are unchanged.
- `_R/make-job-lists.R` → `_bash/03-select-time/baypass_beta_env_info.txt`.
- `_bash/03-select-time/03-baypass-beta.{sh,sub}`: new covariate names,
  `.pools` transfer and pool dropping; job list chosen with
  `condor_submit InfoFile=baypass_beta_env_info.txt 03-baypass-beta.sub`.
- `_bash/check-step.sh`: `BETA_INFO=baypass_beta_env_info.txt`.
- BF-only summaries (2026-12-08): `_R/baypass-read-bf.R` with
  `bf_set <- "env"` → `_data/baypass-bf-env.rds`; `_R/baypass-env-summary.R`
  → `_data/baypass-env-summary.txt`, `baypass-env-top-regions.csv`,
  `baypass-env-beyond-null.csv` (a separate script rather than
  `_R/baypass-analysis.R`, which calls candidates from q-values).
