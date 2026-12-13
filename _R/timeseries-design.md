# Design: allele-frequency trajectories under covariate-driven selection

Status: owner's answers of 2026-12-11 folded in (section 6); Ne
section revised the same day after the owner's concern. Nothing here has
been fitted to allele frequencies. The simulation recovery study
(section 5) runs on the cluster before any real data. Changes after this
go at the end, with dates and reasons.

Prompt (owner, 2026-12-11): a Bayesian model in Stan in which Ne follows
census size and each SNP has a constant selection coefficient per unit
of a covariate, so allele frequencies follow the covariate through time.
Checks behind the choices below: `_data/cumulative-covariate-check.txt`
(`_R/cumulative-covariate-check.R`) and `_data/pool-excess.txt`.

## 1. Model

Notation: generation g = 1 (1977 a), 2, ...; pool j sampled at
generation g_j from 2n_j haplotypes (n_j males); SNP k; x_g the covariate
in generation g, centered on its mean over all generations with data;
p_k(g) the SNP's allele frequency in the adults of generation g.

1. Selection: logit p_k(g) = logit p_k(g − 1) + s_k x_g + drift.
   (Weak additive selection; s_k is per generation per unit of x.)
2. Summed over generations: logit p_k(g) = a_k + s_k C_g + b_k (g − ḡ),
   with C_g = x_1 + ... + x_g. a_k is the SNP's logit frequency at the
   series midpoint ḡ; b_k (g − ḡ) is a per-SNP linear trend.
3. The trend term is required. Uncentered, C_g correlates 0.994 with
   generation; centered, still −0.73 at the 17 SN pools. Without b_k,
   s_k would absorb constant directional selection and any time trend
   from archive damage (pool excess rises with sample year, ρ 0.65).
   Equivalent reading: b_k frees the covariate value at which the allele
   is neutral, so the centering choice doesn't matter.
4. Drift: Ne in generation u is proportional to the trap count,
   Ne_u = (N_u + 1) / (2c), with c estimated (primary model, "B"; the
   owner's framing is crashes, 2026-12-11). Drift accumulated from the
   series start to generation g is D_g = c Σ_{u<g} 1 / (N_u + 1), and
   frequencies at generations g_i ≤ g_j covary by p(1 − p) D_{g_i} on the
   frequency scale. The +1 matches log(1 + N); it is not chosen from fit.
   Sensitivity: constant Ne ("A", D_g = (g − g_0) / (2 Ne)).
   Evidence (`_data/ne-model-check.txt`, 17 SN pools): B fits pairwise
   divergence slightly better than A (AIC lower by 1.6-1.9 for floors
   m = 1-100; with both terms, A's coefficient goes to 0), but pairs
   aren't independent, so this is weak. Under B with m = 1, Ne is ~4,100
   when the trap is empty (2004 b) and ~1.5e7 at the median count. Drift
   in total stays far below one pool's excess noise (A: ~5e-4 over
   1992-2015 vs. 0.0025-0.094), but under B it is concentrated in crash
   generations, exactly where C_g changes slope fastest, so misplacing it
   could mimic selection; section 5 tests this.
5. Pool and read sampling: reads ~ Binomial(depth, π_jk); π_jk around
   p_k(g_j) with variance p(1 − p)[1/(2n_j) + e_j]. e_j is pool j's
   excess noise (archive damage, unequal DNA contributions), estimated
   genome-wide; it matches the BayPass Ω diagonal (ρ 0.998) and absorbs
   a wrong pool size (as MyKS-19-B's).

## 2. Fitting

- Stage 1 (genome-wide, Stan): e_j for every pool and c (or Ne under
  A), on a thinned subsample (~20,000 SNPs), with s_k = 0 (the null
  model).
- Stage 2 (per SNP, Stan): a_k, b_k, s_k with e_j and c fixed at their
  stage-1 posterior medians. Priors (owner deferred to these,
  2026-12-11): a_k ~ N(logit of the mean frequency, 1.5); b_k ~ N(0,
  0.05) per generation (1 SD = ±2 logit over 39 generations); s_k ~ N(0,
  0.05) (1 SD of detrended C_g, 13.1, times 0.05 = 0.65 logit). Weakly
  informative; checked by prior predictive simulation in section 5.
- Software: CmdStan 2.40.0 with cmdstanr 0.9.0 (`stan-env`, container
  v2.8.0).
- SNPs: the mp075 BayPass sets (3 thinned subsamples), minor-allele
  frequency >= 0.05 pooled over pools, median relative read depth >= 0.5
  (as for BayPass since 2026-12-01).

## 3. Null and calls

- Statistic: posterior mean of s_k / posterior SD (z_s).
- Null: data simulated from the stage-1 fit with s = 0 (each SNP's
  fitted a_k and b_k, observed depths), at least 10 times as many null
  SNPs as tested SNPs, so empirical p-values aren't limited by the null's
  size as the PODs were.
- Report z_s and whether a SNP is beyond the null; q-values only if the
  null is large enough for them (the owner's 2026-12-03 rule for BFs).

## 4. Covariates and pools

- Abundance: log(1 + N) from the SN trap, extended through 2026 when the
  new data arrive. Einarsson et al. 2026 has annual KS counts
  (`_data/Einarsson_Myvatn_midge_time_series.xlsx`, untracked), but they
  aren't used until the owner says so (site H not yet matched to HA or
  HE, 2026-12-11); they are annual, not per generation.
- Timing: larval (C through g) and mating (C through g − 1) correlate
  0.995 at the 17 SN pools and 0.985 with the 5 non-SN pools, so they
  can't be told apart; one model, larval timing.
- Water temperature (complete for 1977-2015, gaps filled from air
  temperature in the source data): its own scan.
- δ13C: excluded (owner, 2026-12-11). Missing in 13 of 78 generations,
  mostly crashes; any imputation enters C_g directly, and the gaps can't
  be filled by more sampling, since δ13C needs a set amount of midge
  biomass.
- Pools: the 17 SN pools; with and without the 5 non-SN pools (after
  their QC, contamination, and pool-size checks); 2016-2026 pools when
  sequenced.

## 5. Before real data: simulation recovery study (cluster)

Runs on CHTC (owner, 2026-12-11), in the container's `stan-env`. Data
simulated from the model with the real sampling generations, depths,
pool sizes, and e_j (SN pools: from `_data/pool-excess.txt`; non-SN
pools: drawn from the SN pools' e_j, since theirs aren't estimated yet).
Settings:

- s = 0, 0.0025, 0.005, 0.01, 0.02 (C_g detrended has SD 13.1, so
  s = 0.01 moves logit frequency by ~0.13 per SD of C_g);
- 17 vs. 22 pools;
- drift: true model A or B, fitted with A or B (2 × 2), at the drift
  levels estimated in `_data/ne-model-check.txt`; plus true drift 10x
  stronger, to see where a misplaced drift starts to mimic selection.

Prior predictive check first: frequencies simulated from the priors
should span plausible trajectories (no mass piled at 0 or 1).

Outputs: bias and coverage of s, power at the null-based cutoff, and
false-positive rate at s = 0, by setting. The model is used on real
data only if the false-positive rate is near nominal when the fitted
drift model differs from the true one; the power results say which s
are detectable.

## 6. Owner's answers (2026-12-11)

1. Unweighted cumulative sum: yes, "exactly what I wanted to achieve
   but couldn't with the window method".
2. Priors: deferred to the proposed ones (section 2).
3. δ13C: excluded (section 4).
4. Concern: the work is pitched around massive changes in abundance, so
   a fixed Ne seemed wrong. Response: Ne now tracks trap abundance
   (section 1, item 4), constant Ne as sensitivity, and section 5 tests
   whether either drift model, when wrong, produces false positives.

## 7. Revisions

2026-12-11, after the brief for the simulation study (owner):

1. Stage 2 stays Bayesian (per-SNP Stan fits, full MCMC), not maximum
   likelihood: slower, but its diagnostics (divergences, R-hat, posterior
   shape, e.g. skew for low-frequency SNPs) help test the method.
2. BayPass Ω is not used as the among-pool covariance. Reasons: it
   absorbs genome-wide trends and polygenic responses (b_k would count
   the trend twice), it gives no drift estimate, and it exists only for
   the 17 SN pools.
3. Partial pooling across SNPs: the owner leans toward a spike-and-slab
   mixture on s (π0 of SNPs with s = 0, the rest from a slab), but is
   concerned about fitting it. Proposed, not yet decided: a two-step
   version, in which stage 2 uses a wide prior on s, and a mixture
   (`ashr`, a grid of normals as the slab) is fitted to the per-SNP
   posterior means and SDs, giving each SNP a local false discovery
   rate. Known limits: π0 and the slab width are weakly identified when
   effects are small relative to their SDs; misfit of the drift or
   noise model reads as selection unless z from the simulated null is
   calibrated to SD 1 first (in bins of frequency and depth); posteriors
   for s must be close to normal. If adopted, the simulation study
   simulates a mixture (e.g., π0 = 0.99, and π0 = 1) instead of blocks of
   SNPs at fixed s.
4. Stage 1 fits each SNP's a_k and b_k along with e_j and the drift
   parameter (s = 0). Without b_k, per-SNP trends would be absorbed into
   e_j and drift, and stage 2 would count them twice.

2026-12-11, simulation study (owner accepted the proposals; item 3
above adopted):

5. Only the 21-pool set (17 SN + H-1-11, H-1-06, KS-1-77, KS-1-11) is
   simulated, so 40 settings (2026-12-12: KS-2-09-B excluded from all
   analyses; 2026-12-13: KS-1-77 kept, owner):
   s (5 values) × true drift (A, B) × fitted drift (A, B) × drift
   strength (1x, 10x).
6. Cutoffs come from a null simulated from the stage-1 fit under the
   fitted drift model (50,000 SNPs per combination of true drift, fitted
   drift, and strength); false-positive rates from s = 0 SNPs simulated
   under the true model, in 5 replicate datasets, each with its own
   stage-1 fit (to see how much error in the stage-1 estimates moves the
   false-positive rate; if it moves a lot, stage 2 on real data carries
   stage-1 uncertainty forward instead of fixing medians). Each
   replicate's stage 1 uses as many SNPs as the real one.
7. Non-SN depths: whole SNP rows sampled from the mp075 inputs; each
   non-SN pool takes a stand-in SN pool's depth on the same row, scaled
   by the ratio of genome-wide coverage medians (`_data/bed-summs.rds`):
   H-1-11 ← SN-1-97, H-1-06 ← SN-1-14, KS-1-77 ← SN-2-15,
   KS-1-11 ← SN-2-97. Non-SN e_j: estimates for those pools themselves
   (owner, 2026-12-13; was: drawn from the 17 SN values, which would
   understate KS-1-77's), e.g. from pairwise divergence as in
   `_R/pool-excess.R`, extended to the 21 pools; method to be fixed
   when the inputs are built. This estimates noise only, with no
   covariate, so it doesn't use the real data's association with
   abundance.
8. True a_k from the observed mean frequencies of mp075 SNPs (minor-
   allele frequency >= 0.05); true b_k = 0, with a sensitivity run with
   b_k from its prior. Drift strength 10x multiplies b (A) or c (B).
   Two-sided tests on z_s; s > 0 cells use positive s.
9. Recovery of the drift parameter is reported along with s.
10. Real-data stage 1: SNPs at least 10 kb apart (owner, 2026-12-11),
    about 9,000 over the 92-Mb assembly, fewer after filters. Excess
    correlation of frequency deviations between SNPs is about 0 beyond
    10 kb (`_data/pool-relatedness.txt`); the existing subsamples space
    SNPs ~270 bp apart. The mixture (item 3) is fitted on the same
    thinned set, then applied to all tested SNPs. Stage 1 is also fitted
    on 3 non-overlapping thinned sets as a stability check.
11. Mixed datasets test the mixture (item 3) separately from the fixed-s
    cells (where all SNPs share one true s, for bias, coverage, and
    power): most SNPs s = 0, the rest with s drawn equally from
    ±0.0025, ±0.005, ±0.01, ±0.02 (the grid, owner, 2026-12-11; a
    shape `ashr` can only approximate). As on real data, the mixture is
    fitted on ~9,000 SNPs, then applied to a larger set drawn from the
    same mixture (e.g., 20,000; owner, 2026-12-11), which is scored for
    calibration of the local false discovery rates and recovery of π0.
    π0 = 1 and 0.99 (owner, 2026-12-11; π0 = 1 checks that no selection is found
    when there is none, also under the wrong drift model).

2026-12-13, pools (owner): KS-2-09-B excluded from all analyses (allele
frequencies far from every SN pool, `_data/nonsn-pool-checks.txt`).
KS-1-77 kept with its own e_j: it is noisier than any SN pool in use, and
lacks rare variants like the noisiest SN pools, i.e. a few individuals'
DNA dominates (`_data/pool-spectrum-check.txt`); e_j absorbs that
(section 1, item 5).

2026-12-13, trend prior (owner): b_k ~ N(0, 0.026) per generation (was
0.05). With KS-1-77 (1977 a) the series spans 78 generations, and tg
reaches -54 at KS-1-77, so 0.05 allowed ±2.7 logit there; 0.026 keeps
the original intent of about ±2 logit over the series. Prior predictive
check: `_data/timeseries-prior-check.txt`.

2026-12-13, drift prior (owner): log theta ~ N(log of the real-data
estimate, 3), i.e. centered on b = 1.17e-5 when fitting A and on
c = 1.22e-4 when fitting B (`_data/ne-model-check.txt`), in the
simulations and on real data. The drift parameter is barely identified
(local pilot with 1,000 stage-1 SNPs: posterior SD of log c 2.0 vs.
prior 3.0; `_data/tsim-recovery-test-k1000.txt`), so the prior largely
sets it; the 10x settings test a truth an order of magnitude from the
prior's center. Stage-2 parameters are non-centered (a = a_mean + 1.5
a_raw, b = 0.026 b_raw, s = 0.05 s_raw); priors unchanged.
